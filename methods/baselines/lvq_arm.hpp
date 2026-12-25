// LVQ (Aguerrebere et al., PVLDB 2023), implemented here with AVX-512 because the current library of its authors is not
// available as source.  Same IVF (centroids, assignment, RaBitQ-Library's flat router, top-k buffer) as every other arm.
//   Per vector, the residual to its centroid is scalar-quantized with B bits between its own minimum and maximum
//   (2^B - 1 uniform steps), B = 4 (packed nibbles) or 8 (bytes).
//   |q - x|^2 ~ |q - c|^2 - 2 <q - c, r^> + |r^|^2,  <q - c, r^> = lo * sum(q - c) + delta * <q - c, code>
#pragma once

#include <immintrin.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"
#include "rabitqlib/index/detail/buffer.hpp"
#include "rabitqlib/index/ivf/initializer.hpp"
#include "rabitqlib/utils/memory.hpp"

namespace bench {

template <typename T>
using ArenaVec = std::vector<T, rabitqlib::memory::AlignedAllocator<T, 64, true>>;

// cluster offsets of a contiguous, cluster-major arena (vectors of cluster c at [off[c], off[c+1]))
inline std::vector<size_t> cluster_offsets(const Dataset& ds, std::vector<uint32_t>& order) {
    std::vector<size_t> off(ds.nlist + 1, 0);
    for (size_t i = 0; i < ds.n; ++i) ++off[ds.labels[i] + 1];
    for (size_t c = 0; c < ds.nlist; ++c) off[c + 1] += off[c];
    std::vector<size_t> pos(off.begin(), off.end() - 1);
    order.assign(ds.n, 0);
    for (size_t i = 0; i < ds.n; ++i) order[pos[ds.labels[i]]++] = static_cast<uint32_t>(i);
    return off;
}

class LvqIvf {
    size_t d_, dp_, nlist_, n_, bits_, cb_;   // dimension, padded to 32, clusters, vectors, bits, code bytes per vector
    std::vector<size_t> off_;
    ArenaVec<uint8_t> codes_;
    ArenaVec<float> lo_, dl_, n2_;
    ArenaVec<uint32_t> ids_;
    std::vector<float> cen_;
    std::unique_ptr<rabitqlib::ivf::FlatInitializer> router_;

   public:
    LvqIvf(const Dataset& ds, size_t bits, size_t threads)
        : d_(ds.d), dp_((ds.d + 31) / 32 * 32), nlist_(ds.nlist), n_(ds.n), bits_(bits), cb_(bits == 8 ? dp_ : dp_ / 2) {
        if (bits != 4 && bits != 8) throw std::invalid_argument("LVQ: 4 or 8 bits");
        std::vector<uint32_t> order;
        off_ = cluster_offsets(ds, order);
        codes_.assign(n_ * cb_, 0);
        lo_.assign(n_, 0.0F);
        dl_.assign(n_, 0.0F);
        n2_.assign(n_, 0.0F);
        ids_.assign(order.begin(), order.end());
        cen_ = ds.centroids;
        const float levels = static_cast<float>((1U << bits) - 1U);
#pragma omp parallel for num_threads(static_cast<int>(threads)) schedule(dynamic, 1024)
        for (size_t p = 0; p < n_; ++p) {
            const size_t i = order[p];
            const float* x = ds.base.data() + i * d_;
            const float* c = ds.centroids.data() + static_cast<size_t>(ds.labels[i]) * d_;
            float lo = x[0] - c[0], hi = lo;
            for (size_t t = 1; t < d_; ++t) {
                const float r = x[t] - c[t];
                lo = std::min(lo, r);
                hi = std::max(hi, r);
            }
            const float dl = hi > lo ? (hi - lo) / levels : 1.0F;
            double n2 = 0;
            uint8_t* code = codes_.data() + p * cb_;
            for (size_t t = 0; t < d_; ++t) {
                const float r = x[t] - c[t];
                const int q = std::min(static_cast<int>(levels), std::max(0, static_cast<int>(std::lrint((r - lo) / dl))));
                const double rh = lo + dl * static_cast<float>(q);
                n2 += rh * rh;
                if (bits == 8) {
                    code[t] = static_cast<uint8_t>(q);
                } else {   // byte j of a 32-dimension group g: dims 32g + j (low nibble) and 32g + 16 + j (high nibble)
                    const size_t g = t / 32, j = t % 32;
                    if (j < 16) code[g * 16 + j] |= static_cast<uint8_t>(q);
                    else code[g * 16 + (j - 16)] |= static_cast<uint8_t>(q << 4);
                }
            }
            lo_[p] = lo;
            dl_[p] = dl;
            n2_[p] = static_cast<float>(n2);
        }
        router_ = std::make_unique<rabitqlib::ivf::FlatInitializer>(d_, nlist_, rabitqlib::METRIC_L2);
        router_->add_vectors(cen_.data(), 1);
    }
    [[nodiscard]] double bytes_per_vector() const { return static_cast<double>(cb_) + 3 * sizeof(float) + sizeof(uint32_t); }

    void search(const float* q, size_t k, size_t nprobe, uint32_t* out) const {
        nprobe = std::min(nprobe, nlist_);
        std::vector<rabitqlib::AnnCandidate<float>> cand(nprobe);
        router_->centroids_distances(q, nprobe, cand);
        rabitqlib::buffer::SearchBuffer<float> pool(std::min(k, n_));
        thread_local std::vector<float, rabitqlib::memory::AlignedAllocator<float, 64, false>> qc;
        qc.assign(dp_, 0.0F);
        for (size_t i = 0; i < nprobe; ++i) {
            const size_t c = cand[i].id;
            const float* cv = cen_.data() + c * d_;
            float sq = 0, qn = 0;
            for (size_t t = 0; t < d_; ++t) {
                qc[t] = q[t] - cv[t];
                sq += qc[t];
                qn += qc[t] * qc[t];
            }
            for (size_t p = off_[c]; p < off_[c + 1]; ++p) {
                const uint8_t* code = codes_.data() + p * cb_;
                __m512 acc = _mm512_setzero_ps();
                if (bits_ == 8) {
                    for (size_t t = 0; t < dp_; t += 16) {
                        const __m512 cf = _mm512_cvtepi32_ps(_mm512_cvtepu8_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(code + t))));
                        acc = _mm512_fmadd_ps(cf, _mm512_load_ps(qc.data() + t), acc);
                    }
                } else {
                    const __m128i m = _mm_set1_epi8(0x0f);
                    for (size_t g = 0; g < dp_ / 32; ++g) {
                        const __m128i b = _mm_loadu_si128(reinterpret_cast<const __m128i*>(code + 16 * g));
                        const __m512 lo = _mm512_cvtepi32_ps(_mm512_cvtepu8_epi32(_mm_and_si128(b, m)));
                        const __m512 hi = _mm512_cvtepi32_ps(_mm512_cvtepu8_epi32(_mm_and_si128(_mm_srli_epi16(b, 4), m)));
                        acc = _mm512_fmadd_ps(lo, _mm512_load_ps(qc.data() + 32 * g), acc);
                        acc = _mm512_fmadd_ps(hi, _mm512_load_ps(qc.data() + 32 * g + 16), acc);
                    }
                }
                const float dot = _mm512_reduce_add_ps(acc);
                const float est = qn - 2.0F * (lo_[p] * sq + dl_[p] * dot) + n2_[p];
                if (est < pool.top_dist()) pool.insert(ids_[p], est);
            }
        }
        const size_t found = pool.size();
        pool.copy_results(out);
        std::fill(out + found, out + k, rabitqlib::kPidMax);
    }
};

inline Arm make_lvq_arm(const Dataset& ds, const std::string& tag, size_t bits, size_t threads) {
    const auto t0 = Clock::now();
    auto idx = std::make_shared<LvqIvf>(ds, bits, threads);
    const double build_s = seconds_since(t0);
    std::printf("  [%s] LVQ-%zu (IVF residual, AVX-512) built in %.2f s, %.1f bytes/vector\n", tag.c_str(), bits, build_s, idx->bytes_per_vector());
    std::fflush(stdout);
    Arm arm;
    arm.tag = tag;
    arm.search = [idx](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) { idx->search(q, k, nprobe, ids); };
    arm.fixed = {{"dataset", ds.name}, {"method", "LVQ"}, {"code", "lvq"}, {"mode", fmt(bits) + "bit"}, {"bits_per_dim", fmt(bits)},
                 {"bytes_per_vector", fmt(idx->bytes_per_vector())}, {"build_s", fmt(build_s)}, {"build_threads", fmt(threads)},
                 {"kappa", "NA"}, {"lut", "NA"}};
    return arm;
}

}  // namespace bench
