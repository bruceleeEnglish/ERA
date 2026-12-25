// The code of one PCA segment: RaBitQ-Library's (extended) code, encoded and refined by the library's own routines.
//
//   rotation      rabitqlib::choose_rotator<float>(dim, FhtKacRotator, padded_dim, seed)
//   encoder       rabitqlib::quant::quantize_split_batch    one-bit FastScan batches + extra-bit records, stored verbatim
//   query table   rabitqlib::Lut<float>                     uint8 entries, uint16 for codes of 4 bits and more
//   refinement    rabitqlib::split_distance_boosting
//
// EraIndex (era_index.hpp) builds one SegmentIndex per coded segment, copies the codes into its own block layout and
// then calls release_storage(); rotation, query tables and refinement keep working.
#pragma once

#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

#include "rabitqlib/core/data_layout.hpp"
#include "rabitqlib/core/estimator.hpp"
#include "rabitqlib/core/rotator.hpp"
#include "rabitqlib/core/types.hpp"
#include "rabitqlib/fastscan/detail/lut.hpp"
#include "rabitqlib/fastscan/encoder.hpp"
#include "rabitqlib/fastscan/fastscan.hpp"
#include "rabitqlib/fastscan/pack_codes.hpp"
#include "rabitqlib/fastscan/query.hpp"
#include "rabitqlib/index/types.hpp"
#include "rabitqlib/utils/memory.hpp"
#include "rabitqlib/utils/space.hpp"

namespace era {

using rabitqlib::PID;
inline constexpr size_t kBatch = rabitqlib::fastscan::kBatchSize;   // 32 vectors per block

template <typename T>
using Storage = std::vector<T, rabitqlib::memory::AlignedAllocator<T, 64, true>>;   // 64-byte aligned, huge pages advised

// FastScan byte layout: for group g the 16 bytes codes[16 g + i] hold vector kPerm0[i] in the low nibble and vector
// kPerm0[i] + 16 in the high one; nib is kBatch x groups, one 4-bit index per vector and group.
inline void pack_nibbles(const uint8_t* nib, size_t groups, uint8_t* codes) {
    for (size_t g = 0; g < groups; ++g)
        for (size_t i = 0; i < 16; ++i) {
            const size_t lo = static_cast<size_t>(rabitqlib::fastscan::kPerm0[i]);
            codes[g * 16 + i] = static_cast<uint8_t>((nib[lo * groups + g] & 15U) | ((nib[(lo + 16) * groups + g] & 15U) << 4));
        }
}

class SegmentIndex {
    struct Cluster {
        size_t num = 0;
        Storage<uint8_t> batches;   // per 32 vectors: [one-bit codes][f_add x32][f_rescale x32][f_error x32]
        Storage<uint8_t> records;   // per vector: the library's extra-bit record
        Storage<PID> ids;
    };
    size_t dim_, padded_dim_, nlist_, ex_bits_, code_bytes_, batch_bytes_, record_bytes_ = 0;
    bool wide_tables_;
    rabitqlib::ex_ipfunc ex_ip_ = nullptr;
    std::unique_ptr<rabitqlib::Rotator<float>> rotator_;
    std::vector<Cluster> clusters_;

   public:
    SegmentIndex(size_t dim, size_t nlist, size_t bits, uint32_t seed, size_t pad_to = 0)
        : dim_(dim), padded_dim_((std::max(dim, pad_to) + 31) / 32 * 32), nlist_(nlist), ex_bits_(bits - 1),
          code_bytes_(4 * padded_dim_), batch_bytes_(code_bytes_ + 3 * kBatch * sizeof(float)),
          wide_tables_(bits >= 4) {   // the library's policy (IVF::search: high-accuracy tables from 4 bits on)
        if (ex_bits_ > 0) {
            record_bytes_ = rabitqlib::ExDataMap<float>::data_bytes(padded_dim_, ex_bits_);
            ex_ip_ = rabitqlib::select_excode_ipfunc(ex_bits_);
        }
        rotator_.reset(rabitqlib::choose_rotator<float>(dim_, rabitqlib::RotatorType::FhtKacRotator, padded_dim_, seed));
    }

    // data: n x dim, the segment's slice of the PCA-projected vectors; labels: IVF cluster of every vector
    void build(const float* data, size_t n, const float* centroids, const uint32_t* labels, size_t threads) {
        std::vector<float> rc(nlist_ * padded_dim_);
        for (size_t c = 0; c < nlist_; ++c) rotator_->rotate(centroids + c * dim_, rc.data() + c * padded_dim_);
        std::vector<std::vector<PID>> members(nlist_);
        for (size_t i = 0; i < n; ++i) members[labels[i]].push_back(static_cast<PID>(i));
        clusters_.assign(nlist_, Cluster());
#pragma omp parallel num_threads(static_cast<int>(threads))
        {
            std::vector<float> rotated(kBatch * padded_dim_);
#pragma omp for schedule(dynamic, 1)
            for (size_t c = 0; c < nlist_; ++c) {
                Cluster& cl = clusters_[c];
                const auto& mem = members[c];
                cl.num = mem.size();
                cl.ids.assign(mem.begin(), mem.end());
                const size_t nb = (cl.num + kBatch - 1) / kBatch;
                cl.batches.assign(nb * batch_bytes_, 0);
                if (record_bytes_ > 0) cl.records.assign(cl.num * record_bytes_ + 16, 0);   // + 16: vector loads may read past the end
                for (size_t b = 0; b < nb; ++b) {
                    const size_t bs = std::min(kBatch, cl.num - b * kBatch);
                    for (size_t lane = 0; lane < bs; ++lane)
                        rotator_->rotate(data + static_cast<size_t>(mem[b * kBatch + lane]) * dim_, rotated.data() + lane * padded_dim_);
                    rabitqlib::quant::quantize_split_batch(rotated.data(), rc.data() + c * padded_dim_, bs, padded_dim_, ex_bits_,
                                                           reinterpret_cast<char*>(cl.batches.data() + b * batch_bytes_),
                                                           reinterpret_cast<char*>(cl.records.data() + b * kBatch * record_bytes_),
                                                           rabitqlib::METRIC_L2);
                }
            }
        }
    }

    // free the codes after EraIndex has copied them
    void release_storage() { std::vector<Cluster>().swap(clusters_); }

    struct Prepared {   // per-query state of this segment
        std::vector<float> rotated;
        rabitqlib::Lut<float> lut;
        const uint8_t* table = nullptr;
        float delta = 0, sum_vl = 0;   // <plane, q'> = delta * (table sum) + sum_vl
        float correction = 0;          // -sum(q') / 2:         g_k1xsumq of rabitqlib::SplitBatchQuery
        float kbxsumq = 0;             // sum(q') * code center: g_kbxsumq of rabitqlib::SplitBatchQuery
    };
    void prepare(const float* query, Prepared& p) const {
        p.rotated.resize(padded_dim_);
        rotator_->rotate(query, p.rotated.data());
        p.lut = rabitqlib::Lut<float>(p.rotated.data(), padded_dim_, wide_tables_);
        p.table = p.lut.lut();
        p.delta = p.lut.delta();
        p.sum_vl = p.lut.sum_vl();
        float sumq = 0;
        for (size_t i = 0; i < padded_dim_; ++i) sumq += p.rotated[i];
        p.correction = -0.5F * sumq;
        p.kbxsumq = sumq * rabitqlib::fastscan::detail::code_center(ex_bits_ + 1);
    }

    // distance estimate of this segment from the full code; ip0 = <plane 0, q'> of the vector
    [[nodiscard]] float refined_estimate(const uint8_t* record, const Prepared& p, float g_add, float ip0) const {
        struct Query {   // the interface rabitqlib::split_distance_boosting expects
            const float* q;
            float ga, kb;
            [[nodiscard]] float g_add() const { return ga; }
            [[nodiscard]] const float* rotated_query() const { return q; }
            [[nodiscard]] float g_kbxsumq() const { return kb; }
        };
        return rabitqlib::split_distance_boosting(reinterpret_cast<const char*>(record), ex_ip_, Query{p.rotated.data(), g_add, p.kbxsumq},
                                                  padded_dim_, ex_bits_, ip0);
    }

    void rotate(const float* in, float* out) const { rotator_->rotate(in, out); }
    [[nodiscard]] size_t padded_dim() const { return padded_dim_; }
    [[nodiscard]] bool wide_tables() const { return wide_tables_; }
    [[nodiscard]] size_t code_bytes() const { return code_bytes_; }       // of one 32-vector bit plane
    [[nodiscard]] size_t record_bytes() const { return record_bytes_; }   // per vector; 0 for a one-bit segment
    [[nodiscard]] size_t cluster_size(size_t c) const { return clusters_[c].num; }
    [[nodiscard]] const PID* cluster_ids(size_t c) const { return clusters_[c].ids.data(); }
    [[nodiscard]] const uint8_t* batch(size_t c, size_t b) const { return clusters_[c].batches.data() + b * batch_bytes_; }
    [[nodiscard]] const uint8_t* record(size_t c, size_t j) const { return clusters_[c].records.data() + j * record_bytes_; }
};

}  // namespace era
