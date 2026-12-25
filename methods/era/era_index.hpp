// ERA (Energy-aware Read Allocation): an IVF index whose vectors are PCA-projected and coded with a different number of
// bits per segment, and whose FIRST SCAN STAGE is allocated by energy instead of uniformly.
//
//   stage 0   every probed vector: the L most significant bit planes of the leading segment, and an M-bit sketch of all
//             other coded segments together (sketch.hpp).  Two sets of factors, one pooled lower bound per vector:
//                 est_lead + est_tail + dropped  -  sqrt(slack_lead^2 + slack_tail^2)
//             A block of 32 vectors is skipped when no bound is below the current k-th distance.
//   stage s   only surviving blocks: the one-bit code of segment s, with the same pooled bound over the segments read so
//             far, plus a Cauchy-Schwarz bound (|u_t| - |v_t|)^2 for every segment t not read yet.
//   refine    only surviving vectors: the full code, segment by segment, with early termination.
//
// Setting Filter::kBase turns the same engine into the paper's base variant: stage 0 reads one bit of the leading segment,
// stage s one bit of segment s, and the slacks of the segments are added up.  Codes, block layout, kernels, query
// projection and refinement are identical, so the difference between the two is the first pass alone.
//
// Layout: 32 vectors per block, stage-major (stage 0 of consecutive blocks is one sequential stream), 2 MB-aligned arenas.
#pragma once

#include <immintrin.h>
#include <x86intrin.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "fastscan_inline.hpp"
#include "plan.hpp"
#include "query_projection.hpp"
#include "rabitqlib/index/detail/buffer.hpp"
#include "rabitqlib/index/ivf/initializer.hpp"
#include "segment_index.hpp"
#include "sketch.hpp"
#include "spill_buffer.hpp"

namespace era {

enum class Filter {
    kBase,     // leading segment read with one bit, slacks added up                     (the base variant)
    kPooled,   // leading segment read with one bit (L = 1), slacks pooled
    kPrefix,   // leading segment read with L >= 2 bit planes, slacks pooled
};

struct SearchCounters {
    uint64_t scanned = 0;   // vectors of the probed clusters
    uint64_t refined = 0;   // vectors whose full code was read
};

// Fixed before build().
struct EraOptions {
    Filter filter = Filter::kPooled;
    int lead_planes = 1;            // L; at least 2 for kPrefix, 1 otherwise
    size_t sketch_bits = 0;         // M, a multiple of 16; 0 = no sketch
    int sketch_kind = 2;            // code of the sketch, see sketch.hpp
    double sketch_z = 2.5;          // confidence coefficient z_T of the sketch's slack (all other slacks: z = 1.9)
    bool half_factors = false;      // first-pass factors in fp16: 6 bytes less per vector for every coded segment and for the sketch
};

class EraIndex {
   public:
    // run-time options of a query: prefetching helps one query thread by 3-7% and costs bandwidth under many threads
    static constexpr unsigned kPrefetchCluster = 1;   // centroid row and first blocks of the next cluster
    static constexpr unsigned kPrefetchStage = 2;     // stage s + 1 of a block while stage s is evaluated
    static constexpr unsigned kPrefetchRecord = 4;    // records of a block's survivors before their refinement
    static constexpr unsigned kMixedProjection = 8;   // int8 projection rows for segments of at most 4 bits

   private:
    static constexpr size_t kMaxSegments = 8;
    static constexpr float kZ = 1.9F;   // confidence coefficient of the slacks (RaBitQ-Library's constant)
    struct Coded {
        Segment spec;
        std::unique_ptr<SegmentIndex> code;
        size_t rec_off = 0;   // offset of the segment's extra bits inside a vector's record
    };
    struct ClusterRef {       // everything a probe needs about a cluster, in two cache lines
        const uint8_t* stage[kMaxSegments];
        const uint8_t* records;
        const PID* ids;
        const float* centroid;   // PCA-projected
        size_t num;
        size_t pad[4];
    };

    size_t dim_, nlist_, n_ = 0;
    EraOptions opt_;
    bool prefix_, pooled_;
    float sketch_zscale_;   // z_T / z
    unsigned flags_ = 0;
    RowMatrix A_;           // PCA matrix, rows by decreasing variance
    Eigen::VectorXf mean_;
    std::vector<Coded> segs_;
    std::vector<Segment> dropped_;
    TailSketch sketch_;
    size_t tail_off_ = 0, tail_dim_ = 0, tail_pad_ = 0;
    std::unique_ptr<rabitqlib::Rotator<float>> tail_rot_;

    // One arena per stage, one for the records, one for the ids: contiguous and 2 MB aligned, so that huge pages can back
    // them.  (Separate allocations of 50-200 kB per cluster cannot be, which costs TLB misses on every probed cluster.)
    std::vector<Storage<uint8_t>> stage_arena_;
    Storage<uint8_t> rec_arena_;
    Storage<PID> id_arena_;
    std::vector<ClusterRef, rabitqlib::memory::AlignedAllocator<ClusterRef, 64, true>> clusters_;
    RowMatrix centroids_pca_;
    QueryProjection projection_;
    std::unique_ptr<rabitqlib::ivf::FlatInitializer> router_;   // RaBitQ-Library's flat router, original space

    // byte offsets inside a block (B = 32 vectors)
    //   stage 0: [L lead planes][3 lead factors x B][sketch, 4 B per bit][3 sketch factors x B][dropped |u|^2 x B]
    //            without a sketch: [lead planes][factors][|u_s| x B for s >= 1][dropped |u|^2 x B]
    //   stage s: [one-bit codes of segment s][3 factors x B];  with a sketch, stage 1 also holds |u_t| for t >= 2
    std::vector<size_t> stage_bytes_;
    size_t lead_fac_off_ = 0, sk_code_off_ = 0, sk_fac_off_ = 0, dropped_off_ = 0;
    size_t norm0_off_ = 0, norm1_off_ = 0;   // virtual bases: |u_s| of segment s sits at base + s * B floats
    size_t block_bytes_ = 0, rec_bytes_ = 0, lead_bits_off_ = 0;
    double lead_tan2_ = 0;

    // ERA_STATS=1: blocks seen, skipped after stage s, reaching refinement.  ERA_PROF=1: cycles per part of a query.
    // Both are printed by the destructor; single-threaded search only.
    bool stats_on_ = std::getenv("ERA_STATS") != nullptr, prof_on_ = std::getenv("ERA_PROF") != nullptr;
    mutable uint64_t blocks_ = 0, blocks_refined_ = 0, queries_ = 0;
    mutable std::array<uint64_t, kMaxSegments> skipped_{};
    mutable std::array<uint64_t, 7> cycles_{};

    static const float* fptr(const uint8_t* p, size_t off) { return reinterpret_cast<const float*>(p + off); }
    static void prefetch_range(const void* p, size_t bytes) {
        for (size_t o = 0; o < bytes; o += 64) _mm_prefetch(static_cast<const char*>(p) + o, _MM_HINT_T0);
    }

    // First-pass factors.  An estimate is  f_add + |v|^2 + f_rescale * <...>, its slack  f_error * |v|.  In fp16 the
    // error factor is rounded up and the slack gains 2^-10 (|add term| + |rescale term|), twice the unit roundoff of the
    // two rounded factors, so the bound stays valid.  The refinement factors stay fp32: final distances are unchanged,
    // except for segments of one bit, whose first-pass estimate is final.
    static __m512 load_factor(const uint8_t* f, size_t i, int h, bool half) {   // i: 0 add, 1 rescale, 2 error; h: vectors 16h..
        if (half) return _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i*>(f + (i * kBatch + 16 * static_cast<size_t>(h)) * 2)));
        return _mm512_load_ps(reinterpret_cast<const float*>(f) + i * kBatch + 16 * static_cast<size_t>(h));
    }
    static __m512 half_slack(__m512 add, __m512 resc) {
        return _mm512_mul_ps(_mm512_add_ps(_mm512_abs_ps(add), _mm512_abs_ps(resc)), _mm512_set1_ps(1.0F / 1024.0F));
    }
    static float pack_half_factors(const float* src, uint8_t* dst) {   // returns the largest magnitude (fp16 range check)
        auto* d = reinterpret_cast<uint16_t*>(dst);
        float mx = 0;
        for (size_t i = 0; i < 3 * kBatch; ++i) {
            mx = std::max(mx, std::abs(src[i]));
            d[i] = i >= 2 * kBatch ? _cvtss_sh(src[i], _MM_FROUND_TO_POS_INF | _MM_FROUND_NO_EXC)
                                   : _cvtss_sh(src[i], _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
        }
        return mx;
    }

   public:
    EraIndex(size_t dim, size_t nlist, const EraOptions& opt)
        : dim_(dim), nlist_(nlist), opt_(opt), prefix_(opt.filter == Filter::kPrefix), pooled_(opt.filter != Filter::kBase),
          sketch_zscale_(static_cast<float>(opt.sketch_z / static_cast<double>(kZ))), sketch_(opt.sketch_bits, opt.sketch_kind) {
        if (prefix_ ? (opt.lead_planes < 2 || opt.lead_planes > 6) : opt.lead_planes != 1)
            throw std::invalid_argument("lead planes: 2..6 with Filter::kPrefix, 1 otherwise");
        if (sketch_.enabled() && !pooled_) throw std::invalid_argument("the sketch needs a pooled bound");
    }
    ~EraIndex() {
        if (stats_on_ && blocks_ > 0) {
            std::fprintf(stderr, "[era stats] blocks %llu; abandoned after segment:", static_cast<unsigned long long>(blocks_));
            for (size_t s = 0; s < segs_.size(); ++s) std::fprintf(stderr, " %zu:%.3f", s, static_cast<double>(skipped_[s]) / blocks_);
            std::fprintf(stderr, "; reached refinement %.3f\n", static_cast<double>(blocks_refined_) / blocks_);
        }
        if (prof_on_ && queries_ > 0) {
            const char* name[] = {"pca", "seg-prepare", "routing", "probe-setup", "lead-stage", "other-stages", "refine"};
            std::fprintf(stderr, "[era prof] kcycles/query:");
            for (size_t i = 0; i < cycles_.size(); ++i) std::fprintf(stderr, " %s=%.1f", name[i], static_cast<double>(cycles_[i]) / queries_ / 1e3);
            std::fprintf(stderr, "\n");
        }
    }
    EraIndex(const EraIndex&) = delete;
    EraIndex& operator=(const EraIndex&) = delete;

    // A: dim x dim orthonormal matrix, rows by decreasing variance; mean: dim floats
    void set_pca(const std::vector<float>& A, const std::vector<float>& mean) {
        if (A.size() != dim_ * dim_ || mean.size() != dim_) throw std::invalid_argument("PCA shape mismatch");
        A_ = Eigen::Map<const RowMatrix>(A.data(), dim_, dim_);
        mean_ = Eigen::Map<const Eigen::VectorXf>(mean.data(), dim_);
    }
    void set_flags(unsigned flags) { flags_ = flags; }

    // data: n x dim, centroids: nlist x dim, labels: cluster of every vector; plan: see plan.hpp
    void build(const float* data, size_t n, const float* centroids, const uint32_t* labels, const std::string& plan, uint32_t seed, size_t threads) {
        build_index(data, n, centroids, labels, plan, seed, threads);
        // The arrays that every query reads in full are allocated again once the temporaries of the build (the projected
        // data set, GBs) are gone, so that they get fresh, huge-page-backed memory.
        router_ = std::make_unique<rabitqlib::ivf::FlatInitializer>(dim_, nlist_, rabitqlib::METRIC_L2);
        router_->add_vectors(centroids, 1);
        projection_.relocate();
        RowMatrix fresh = centroids_pca_;
        centroids_pca_.swap(fresh);
        for (size_t c = 0; c < nlist_; ++c) clusters_[c].centroid = centroids_pca_.data() + c * dim_;
    }

    // codes, factors, records and the 4-byte id of a vector
    [[nodiscard]] double bytes_per_vector() const {
        return static_cast<double>(block_bytes_) / kBatch + static_cast<double>(rec_bytes_) + sizeof(PID);
    }
    [[nodiscard]] std::string describe() const {
        std::string out;
        for (const auto& s : segs_)
            out += std::to_string(s.spec.dim) + "x" + std::to_string(s.spec.bits) + (s.spec.pad != 0 ? "p" + std::to_string(s.spec.pad) : "") + " ";
        for (const auto& s : dropped_) out += std::to_string(s.dim) + "x0 ";
        const char* filter[] = {"base: one-bit planes, summed slacks", "pooled bound, 1 lead plane", "pooled bound, "};
        out += std::string("{") + filter[static_cast<int>(opt_.filter)] + (prefix_ ? std::to_string(opt_.lead_planes) + " lead planes" : "") + "} {tables";
        for (const auto& s : segs_) out += s.code->wide_tables() ? " u16" : " u8";
        out += "} ";
        if (opt_.half_factors) out += "{fp16 first-pass factors} ";
        if (sketch_.enabled()) {
            const char* code[] = {"sign", "cross-polytope", "simplex"};
            out += std::string("{tail sketch: ") + code[sketch_.kind()] + ", " + std::to_string(sketch_.bits()) + " bits over " +
                   std::to_string(sketch_.span()) + " of " + std::to_string(tail_pad_) + " dims, z " +
                   std::to_string(opt_.sketch_z).substr(0, 4) + "} ";
        }
        out += "[blocks of " + std::to_string(block_bytes_) + " B/32 vectors (stage 0: " + std::to_string(stage_bytes_[0]) + " B), record " +
               std::to_string(rec_bytes_) + " B";
        if ((flags_ & kMixedProjection) != 0) out += "; query projection rows 0.." + std::to_string(projection_.rows_fp16()) + " fp16, rest int8";
        if (prefix_) out += "; lead E[tan^2] = " + std::to_string(lead_tan2_);
        return out + "]";
    }

    // The query projection alone, for batches (one pass over the matrix) and for timing the search without it.
    [[nodiscard]] size_t projection_size() const { return dim_; }
    void project(const float* query, float* out, bool mixed) const {
        thread_local std::vector<float> y;
        y.assign(projection_.output_size(), 0.0F);
        projection_.project(query, y.data(), mixed);
        std::copy_n(y.data(), projection_.rows(), out);
    }
    void project(const float* query, float* out) const { project(query, out, (flags_ & kMixedProjection) != 0); }
    void project_batch(const float* queries, size_t n, float* out) const {
        projection_.project_batch(queries, n, out, (flags_ & kMixedProjection) != 0);
    }

    // projected: the query's output of project() / project_batch(), or nullptr to project here
    void search(const float* query, size_t k, size_t nprobe, PID* result_ids, SearchCounters* counters, const float* projected = nullptr) const;

   private:
    void build_index(const float* data, size_t n, const float* centroids, const uint32_t* labels, const std::string& plan, uint32_t seed, size_t threads);
};

inline void EraIndex::build_index(const float* data, size_t n, const float* centroids, const uint32_t* labels, const std::string& plan,
                                  uint32_t seed, size_t threads) {
    n_ = n;
    const auto specs = parse_plan(plan, dim_);
    Eigen::Map<const RowMatrix> X(data, n, dim_);
    Eigen::setNbThreads(static_cast<int>(threads));

    // ---- project the base (in memory up to 2^31 floats, above that in a spill file filled in chunks of rows;
    //      $ERA_SPILL_FORCE=1 takes the spill path at any size, to check one against the other)
    const bool spill = n * dim_ > (static_cast<size_t>(1) << 31) || std::getenv("ERA_SPILL_FORCE") != nullptr;
    RowMatrix xp_mem;
    std::unique_ptr<SpillBuffer> xp_spill;
    float* xpd = nullptr;
    if (!spill) {
        xp_mem.resize(static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(dim_));
        xp_mem.noalias() = (X.rowwise() - mean_.transpose()) * A_.transpose();
        xpd = xp_mem.data();
    } else {
        xp_spill = std::make_unique<SpillBuffer>(n * dim_);
        xpd = xp_spill->data();
        constexpr size_t kChunk = 65536;
        for (size_t lo = 0; lo < n; lo += kChunk) {
            const size_t m = std::min(kChunk, n - lo);
            Eigen::Map<RowMatrix> out(xpd + lo * dim_, static_cast<Eigen::Index>(m), static_cast<Eigen::Index>(dim_));
            out.noalias() = (X.middleRows(static_cast<Eigen::Index>(lo), static_cast<Eigen::Index>(m)).rowwise() - mean_.transpose()) * A_.transpose();
        }
    }
    Eigen::Map<const RowMatrix> xp(xpd, static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(dim_));
    centroids_pca_ = (Eigen::Map<const RowMatrix>(centroids, nlist_, dim_).rowwise() - mean_.transpose()) * A_.transpose();

    // ---- encode every coded segment with RaBitQ-Library's code
    segs_.clear();
    dropped_.clear();
    {
        std::vector<float> slice, cslice;
        std::unique_ptr<SpillBuffer> slice_spill;
        for (const auto& sp : specs) {
            if (sp.bits == 0) {
                dropped_.push_back(sp);
                continue;
            }
            float* sld = nullptr;
            if (!spill) {
                slice.resize(n * sp.dim);
                sld = slice.data();
            } else {
                slice_spill.reset();
                slice_spill = std::make_unique<SpillBuffer>(n * sp.dim);
                sld = slice_spill->data();
            }
#pragma omp parallel for num_threads(static_cast<int>(threads)) schedule(static, 4096)
            for (size_t i = 0; i < n; ++i) std::memcpy(sld + i * sp.dim, xpd + i * dim_ + sp.off, sizeof(float) * sp.dim);
            cslice.resize(nlist_ * sp.dim);
            for (size_t c = 0; c < nlist_; ++c) std::memcpy(&cslice[c * sp.dim], centroids_pca_.data() + c * dim_ + sp.off, sizeof(float) * sp.dim);
            Coded seg;
            seg.spec = sp;
            seg.code = std::make_unique<SegmentIndex>(sp.dim, nlist_, sp.bits, seed + 977U * static_cast<uint32_t>(segs_.size()), sp.pad);
            seg.code->build(sld, n, cslice.data(), labels, threads);
            segs_.push_back(std::move(seg));
        }
    }
    const size_t S = segs_.size();
    if (S == 0 || S > kMaxSegments) throw std::invalid_argument("the plan needs 1 to 8 coded segments");
    if (prefix_ && segs_[0].spec.bits < static_cast<size_t>(opt_.lead_planes)) throw std::invalid_argument("the leading segment has fewer bits than lead planes");
    const bool sk = sketch_.enabled();
    if (sk) {
        if (S < 2) throw std::invalid_argument("the sketch needs a coded segment after the leading one");
        tail_off_ = segs_[1].spec.off;
        tail_dim_ = 0;
        for (size_t s = 1; s < S; ++s) {
            if (segs_[s].spec.off != tail_off_ + tail_dim_) throw std::invalid_argument("the sketch needs contiguous coded segments");
            tail_dim_ += segs_[s].spec.dim;
        }
        tail_pad_ = (tail_dim_ + 31) / 32 * 32;
        if (tail_dim_ < 64 || sketch_.span() > tail_pad_ || sketch_.bits() > 1024) throw std::invalid_argument("the sketch covers more coordinates than the tail has");
        tail_rot_.reset(rabitqlib::choose_rotator<float>(tail_dim_, rabitqlib::RotatorType::FhtKacRotator, tail_pad_, seed + 7919U));
    }

    // ---- block layout
    const SegmentIndex& lead = *segs_[0].code;
    const size_t L = static_cast<size_t>(opt_.lead_planes), plane = lead.code_bytes(), row = kBatch * sizeof(float);
    const size_t fac_bytes = 3 * kBatch * (opt_.half_factors ? 2 : sizeof(float));
    size_t off = L * plane;   // plane 0 is the library's one-bit code of the leading segment
    lead_fac_off_ = off;
    off += fac_bytes;
    if (sk) {
        sk_code_off_ = off;
        off += 4 * sketch_.bits();
        sk_fac_off_ = off;
        off += fac_bytes;
    } else {   // segment 0 is always read, so its norm bounds nothing and is not stored
        norm0_off_ = off - row;
        off += (S - 1) * row;
    }
    dropped_off_ = off;
    if (!dropped_.empty()) off += row;
    stage_bytes_.assign(S, 0);
    stage_bytes_[0] = (off + 63) / 64 * 64;
    for (size_t s = 1; s < S; ++s) {
        size_t sb = segs_[s].code->code_bytes() + fac_bytes;
        if (sk && s == 1 && S > 2) {
            norm1_off_ = sb - 2 * row;
            sb += (S - 2) * row;
        }
        stage_bytes_[s] = (sb + 63) / 64 * 64;
    }
    block_bytes_ = 0;
    for (size_t b : stage_bytes_) block_bytes_ += b;
    rec_bytes_ = 0;
    for (auto& sg : segs_) {
        sg.rec_off = rec_bytes_;
        rec_bytes_ += sg.code->record_bytes();
    }
    // The refinement of the leading segment needs <plane 0, q'> alone, which the weighted scan of L planes does not give:
    // plane 0 is kept as plain sign bits at the end of the record.
    lead_bits_off_ = rec_bytes_;
    if (prefix_) rec_bytes_ += lead.padded_dim() / 8;

    // ---- assemble the blocks
    const size_t dp = lead.padded_dim(), groups0 = dp / 4, groupsT = sketch_.groups();
    std::vector<size_t> boff(nlist_ + 1, 0), voff(nlist_ + 1, 0);   // first block and first vector of every cluster
    for (size_t c = 0; c < nlist_; ++c) {
        boff[c + 1] = boff[c] + (lead.cluster_size(c) + kBatch - 1) / kBatch;
        voff[c + 1] = voff[c] + lead.cluster_size(c);
    }
    stage_arena_.assign(S, Storage<uint8_t>());
    for (size_t s = 0; s < S; ++s) stage_arena_[s].assign(boff[nlist_] * stage_bytes_[s] + 64, 0);
    rec_arena_.assign(voff[nlist_] * rec_bytes_ + 64, 0);
    id_arena_.assign(voff[nlist_] + 1, 0);
    double tan2 = 0;
    float half_max = 0;   // largest first-pass factor, for the fp16 range check
#pragma omp parallel num_threads(static_cast<int>(threads)) reduction(+ : tan2) reduction(max : half_max)
    {
        std::vector<float> rc(dp), rx(dp), o(dp), x(dp), rcT(sk ? tail_pad_ : 0), rxT(sk ? tail_pad_ : 0);
        std::vector<uint8_t> nibT(kBatch * groupsT);
        std::vector<std::vector<uint8_t>> nib(L - 1, std::vector<uint8_t>(kBatch * groups0));   // planes 1..L-1
        alignas(64) float fac0[3 * kBatch], facT[3 * kBatch], norms[kMaxSegments][kBatch], drop[kBatch];
        auto store_factors = [&](const float* src, uint8_t* dst) {
            if (opt_.half_factors) half_max = std::max(half_max, pack_half_factors(src, dst));
            else std::memcpy(dst, src, 3 * kBatch * sizeof(float));
        };
#pragma omp for schedule(dynamic, 1)
        for (size_t c = 0; c < nlist_; ++c) {
            const size_t num = lead.cluster_size(c);
            const PID* ids = lead.cluster_ids(c);
            std::copy(ids, ids + num, id_arena_.data() + voff[c]);
            uint8_t* const recs = rec_arena_.data() + voff[c] * rec_bytes_;
            const float* cen = centroids_pca_.data() + c * dim_;
            lead.rotate(cen + segs_[0].spec.off, rc.data());
            if (sk) tail_rot_->rotate(cen + tail_off_, rcT.data());
            for (size_t b = 0; b < (num + kBatch - 1) / kBatch; ++b) {
                uint8_t* const blob = stage_arena_[0].data() + (boff[c] + b) * stage_bytes_[0];
                std::fill(fac0, fac0 + 3 * kBatch, 0.0F);
                std::fill(facT, facT + 3 * kBatch, 0.0F);
                std::fill(drop, drop + kBatch, 0.0F);
                for (auto& u : norms) std::fill(u, u + kBatch, 0.0F);
                for (auto& p : nib) std::fill(p.begin(), p.end(), 0);
                std::fill(nibT.begin(), nibT.end(), 0);
                std::memcpy(blob, lead.batch(c, b), plane);
                if (!prefix_) std::memcpy(fac0, lead.batch(c, b) + plane, 3 * kBatch * sizeof(float));   // the library's factors
                for (size_t lane = 0; lane < kBatch && b * kBatch + lane < num; ++lane) {
                    const size_t j = b * kBatch + lane;
                    const float* v = xpd + static_cast<size_t>(ids[j]) * dim_;
                    uint8_t* const rec = recs + j * rec_bytes_;
                    if (prefix_) {   // L-bit prefix code of the leading segment, its planes and factors
                        lead.rotate(v + segs_[0].spec.off, rx.data());
                        double u2 = 0;
                        for (size_t k = 0; k < dp; ++k) {
                            o[k] = rx[k] - rc[k];
                            u2 += static_cast<double>(o[k]) * o[k];
                        }
                        encode_prefix(o.data(), dp, opt_.lead_planes, x.data());
                        double ip = 0, xx = 0, ct = 0;
                        const float shift = 0.5F * static_cast<float>((1U << L) - 1U) + 0.25F;
                        for (size_t k = 0; k < dp; ++k) {
                            ip += static_cast<double>(x[k]) * o[k];
                            xx += static_cast<double>(x[k]) * x[k];
                            ct += static_cast<double>(x[k]) * rc[k];
                            const int level = static_cast<int>(x[k] + shift);
                            for (size_t p = 1; p < L; ++p) nib[p - 1][lane * groups0 + k / 4] |= static_cast<uint8_t>(((level >> (L - 1 - p)) & 1) << (3 - k % 4));
                            if ((level >> (L - 1)) != 0) rec[lead_bits_off_ + (k >> 3)] |= static_cast<uint8_t>(1U << (k & 7));
                        }
                        if (u2 > 0 && ip > 0) {
                            const double cs = ip / std::sqrt(xx * u2), tn = std::sqrt(std::max(0.0, 1.0 - cs * cs)) / cs, r = u2 / ip;
                            tan2 += tn * tn;
                            fac0[lane] = static_cast<float>(u2 + 2.0 * r * ct);
                            fac0[kBatch + lane] = static_cast<float>(r);
                            fac0[2 * kBatch + lane] = static_cast<float>(2.0 * kZ * std::sqrt(u2) * tn / std::sqrt(static_cast<double>(dp) - 1.0));
                        }
                    }
                    auto energy = [&](const Segment& sp) {
                        double a = 0;
                        for (size_t t = sp.off; t < sp.off + sp.dim; ++t) {
                            const double u = static_cast<double>(v[t]) - cen[t];
                            a += u * u;
                        }
                        return a;
                    };
                    for (size_t s = 1; s < S; ++s) norms[s][lane] = static_cast<float>(std::sqrt(energy(segs_[s].spec)));
                    double dd = 0;
                    for (const auto& sp : dropped_)
                        for (size_t t = sp.off; t < sp.off + sp.dim; ++t) {
                            const double u = static_cast<double>(v[t]) - cen[t];
                            dd += u * u;
                        }
                    drop[lane] = static_cast<float>(dd);
                    if (sk) {   // sketch of the tail residual
                        tail_rot_->rotate(v + tail_off_, rxT.data());
                        double u2 = 0;
                        for (size_t k = 0; k < tail_pad_; ++k) {
                            const double ok = static_cast<double>(rxT[k]) - rcT[k];
                            u2 += ok * ok;
                        }
                        const auto e = sketch_.encode(rxT.data(), rcT.data(), nibT.data() + lane * groupsT);
                        if (u2 > 0 && e.ip > 0) {
                            const double cs = std::min(1.0, e.ip / std::sqrt(e.x2 * u2)), tn = std::sqrt(std::max(0.0, 1.0 - cs * cs)) / cs, r = u2 / e.ip;
                            facT[lane] = static_cast<float>(u2 + 2.0 * r * e.ct);
                            facT[kBatch + lane] = static_cast<float>(r);
                            facT[2 * kBatch + lane] = static_cast<float>(2.0 * kZ * std::sqrt(u2) * tn / std::sqrt(static_cast<double>(tail_pad_) - 1.0));
                        }
                    }
                    for (const auto& sg : segs_)
                        if (sg.code->record_bytes() > 0) std::memcpy(rec + sg.rec_off, sg.code->record(c, j), sg.code->record_bytes());
                }
                for (size_t p = 1; p < L; ++p) pack_nibbles(nib[p - 1].data(), groups0, blob + p * plane);
                store_factors(fac0, blob + lead_fac_off_);
                if (sk) {
                    pack_nibbles(nibT.data(), groupsT, blob + sk_code_off_);
                    store_factors(facT, blob + sk_fac_off_);
                } else {
                    for (size_t s = 1; s < S; ++s) std::memcpy(blob + norm0_off_ + s * row, norms[s], row);
                }
                if (!dropped_.empty()) std::memcpy(blob + dropped_off_, drop, row);
                for (size_t s = 1; s < S; ++s) {   // the library's one-bit code of segment s and its factors
                    uint8_t* const dst = stage_arena_[s].data() + (boff[c] + b) * stage_bytes_[s];
                    const uint8_t* src = segs_[s].code->batch(c, b);
                    const size_t cb = segs_[s].code->code_bytes();
                    std::memcpy(dst, src, cb);
                    store_factors(reinterpret_cast<const float*>(src + cb), dst + cb);
                    if (sk && s == 1)
                        for (size_t t = 2; t < S; ++t) std::memcpy(dst + norm1_off_ + t * row, norms[t], row);
                }
            }
        }
    }
    lead_tan2_ = tan2 / static_cast<double>(n_);
    if (opt_.half_factors && !(half_max < 60000.0F)) throw std::runtime_error("the first-pass factors exceed the fp16 range: build with half_factors = false");
    clusters_.assign(nlist_, ClusterRef{});
    for (size_t c = 0; c < nlist_; ++c) {
        for (size_t s = 0; s < S; ++s) clusters_[c].stage[s] = stage_arena_[s].data() + boff[c] * stage_bytes_[s];
        clusters_[c].records = rec_arena_.data() + voff[c] * rec_bytes_;
        clusters_[c].ids = id_arena_.data() + voff[c];
        clusters_[c].num = lead.cluster_size(c);
    }
    for (auto& sg : segs_) sg.code->release_storage();

    // Only the rows of coded segments are projected per query.  The dropped term follows from the routing distance:
    // |v_drop|^2 = |q - c|^2 - sum_s |v_s|^2, because the PCA matrix is orthonormal.
    size_t rows = 0, rows_fp16 = 0;
    for (const auto& sg : segs_) {
        rows = std::max(rows, sg.spec.off + sg.spec.dim);
        if (sg.spec.bits >= 5) rows_fp16 = std::max(rows_fp16, sg.spec.off + sg.spec.dim);
    }
    projection_.build(A_, mean_, rows, rows_fp16);
}

inline void EraIndex::search(const float* query, size_t k, size_t nprobe, PID* result_ids, SearchCounters* counters, const float* projected) const {
    nprobe = std::min(nprobe, nlist_);
    const size_t S = segs_.size();
    const bool prof = prof_on_, half = opt_.half_factors, sk = sketch_.enabled();
    const bool pf_cluster = (flags_ & kPrefetchCluster) != 0, pf_stage = (flags_ & kPrefetchStage) != 0, pf_rec = (flags_ & kPrefetchRecord) != 0;
    uint64_t t0 = prof ? __rdtsc() : 0;
    auto tick = [&](int slot) {
        if (prof) {
            const uint64_t t1 = __rdtsc();
            cycles_[slot] += t1 - t0;
            t0 = t1;
        }
    };

    // ---- per query: projection, one rotation and one table per segment, one rotation and one table for the tail sketch
    thread_local std::vector<SegmentIndex::Prepared> P;
    thread_local std::vector<float> qp, qT;
    P.resize(S);
    qp.resize(projection_.output_size());
    if (projected != nullptr) std::copy_n(projected, projection_.rows(), qp.data());
    else projection_.project(query, qp.data(), (flags_ & kMixedProjection) != 0);
    tick(0);
    for (size_t s = 0; s < S; ++s) segs_[s].code->prepare(qp.data() + segs_[s].spec.off, P[s]);
    TailSketch::Table T;
    if (sk) {
        qT.resize(tail_pad_);
        tail_rot_->rotate(qp.data() + tail_off_, qT.data());
        T = sketch_.query_table(qT.data());
    }
    tick(1);
    std::vector<rabitqlib::AnnCandidate<float>> cand(nprobe);
    router_->centroids_distances(query, nprobe, cand);
    tick(2);

    rabitqlib::buffer::SearchBuffer<float> pool(std::min(k, n_));
    auto stage0_head = [&](const ClusterRef& r) { return std::min<size_t>(2, (r.num + kBatch - 1) / kBatch) * stage_bytes_[0]; };
    if (pf_cluster) {
        for (size_t i = 0; i < std::min<size_t>(2, nprobe); ++i) prefetch_range(&clusters_[cand[i].id], sizeof(ClusterRef));
        if (nprobe > 0) {
            const ClusterRef& r = clusters_[cand[0].id];
            prefetch_range(r.centroid, projection_.rows() * sizeof(float));
            prefetch_range(r.stage[0], stage0_head(r));
        }
    }
    // While a cluster is scanned, a few cache lines per block of the next cluster are prefetched.
    const char* pq_ptr[2] = {nullptr, nullptr};
    size_t pq_len[2] = {0, 0}, pq_i = 2, pq_off = 0;
    auto prefetch_next = [&](size_t lines) {
        while (lines > 0 && pq_i < 2) {
            _mm_prefetch(pq_ptr[pq_i] + pq_off, _MM_HINT_T0);
            pq_off += 64;
            --lines;
            if (pq_off >= pq_len[pq_i]) {
                ++pq_i;
                pq_off = 0;
            }
        }
    };

    alignas(64) static const float kZero[kBatch] = {};
    alignas(64) float est[kMaxSegments][kBatch], slack[kMaxSegments][kBatch], ip0[kMaxSegments][kBatch], lower[kBatch];
    float v2[kMaxSegments], vn[kMaxSegments];   // |v_s|^2 and |v_s| of the query residual, per segment
    const SegmentIndex& lead = *segs_[0].code;
    const int L = opt_.lead_planes;
    const size_t plane = lead.code_bytes(), dp = lead.padded_dim(), row = kBatch * sizeof(float);
    const float weight = static_cast<float>((1 << L) - 1);        // 2^(L-1) + ... + 1
    const size_t bounded = sk ? 1 : S;                            // segments whose norm bound enters at stage 0
    uint64_t scanned = 0, refined = 0;

    for (size_t i = 0; i < nprobe; ++i) {
        const ClusterRef& cl = clusters_[cand[i].id];
        if (pf_cluster) {
            if (i + 2 < nprobe) prefetch_range(&clusters_[cand[i + 2].id], sizeof(ClusterRef));
            if (i + 1 < nprobe) {
                const ClusterRef& nx = clusters_[cand[i + 1].id];
                pq_ptr[0] = reinterpret_cast<const char*>(nx.centroid);
                pq_len[0] = projection_.rows() * sizeof(float);
                pq_ptr[1] = reinterpret_cast<const char*>(nx.stage[0]);
                pq_len[1] = stage0_head(nx);
                pq_i = 0;
                pq_off = 0;
            }
        }
        float vcoded = 0;
        for (size_t s = 0; s < S; ++s) {
            const auto& sp = segs_[s].spec;
            v2[s] = rabitqlib::euclidean_sqr(qp.data() + sp.off, cl.centroid + sp.off, sp.dim);
            vn[s] = std::sqrt(v2[s]);
            vcoded += v2[s];
        }
        const float tail2 = vcoded - v2[0];                                             // |v_tail|^2
        const float tailn = std::sqrt(std::max(0.0F, tail2)) * sketch_zscale_;          // |v_tail| z_T / z
        const float vdrop = dropped_.empty() ? 0.0F : std::max(0.0F, cand[i].distance * cand[i].distance - vcoded);
        const size_t nb = (cl.num + kBatch - 1) / kBatch;
        tick(3);
        const __m512 v_vdrop = _mm512_set1_ps(vdrop);
        for (size_t b = 0; b < nb; ++b) {
            const uint8_t* blob = cl.stage[0] + b * stage_bytes_[0];
            const size_t bs = std::min(kBatch, cl.num - b * kBatch);
            if (pf_stage && S > 1 && !sk) prefetch_range(cl.stage[1] + b * stage_bytes_[1], stage_bytes_[1]);
            if (pf_cluster) prefetch_next(12);
            const __mmask16 valid[2] = {bs >= 16 ? static_cast<__mmask16>(0xFFFF) : static_cast<__mmask16>((1U << bs) - 1U),
                                        bs >= 32 ? static_cast<__mmask16>(0xFFFF) : (bs <= 16 ? static_cast<__mmask16>(0) : static_cast<__mmask16>((1U << (bs - 16)) - 1U))};
            scanned += bs;
            const float dist_k = pool.top_dist();
            const __m512 v_dk = _mm512_set1_ps(dist_k);
            const float* norms = fptr(blob, norm0_off_);
            const float* drop = dropped_.empty() ? kZero : fptr(blob, dropped_off_);
            // running values of the bound, 2 x 16 vectors: sum of estimates, sum of squared slacks (pooled) and of slacks
            // (base), and the terms of everything not estimated (dropped segments, norm bounds of unread segments)
            __m512 sumE[2], sumS2[2], sumS[2], rest[2];

            // ---- stage 0, leading segment
            __m512i w[2];
            if (prefix_) fs::scan_planes(L, lead.wide_tables(), blob, plane, P[0].table, dp, w[0], w[1]);
            else fs::scan_plane(lead.wide_tables(), blob, P[0].table, dp, w[0], w[1]);
            {
                const uint8_t* f = blob + lead_fac_off_;
                const __m512 v_delta = _mm512_set1_ps(P[0].delta), v_v2 = _mm512_set1_ps(v2[0]), v_vn = _mm512_set1_ps(vn[0]);
                const __m512 v_corr = _mm512_set1_ps(P[0].correction);
                // offset of <x, q'>: the library's for one plane, sum_p 2^(L-1-p) times it, centered, for L planes
                const __m512 v_off = _mm512_set1_ps(prefix_ ? weight * P[0].sum_vl - 0.5F * weight * (-2.0F * P[0].correction) : P[0].sum_vl);
                for (int h = 0; h < 2; ++h) {
                    const __m512 ip = _mm512_fmadd_ps(_mm512_cvtepi32_ps(w[h]), v_delta, v_off);
                    const __m512 fa = load_factor(f, 0, h, half), fr = load_factor(f, 1, h, half), fe = load_factor(f, 2, h, half);
                    __m512 e, sv;
                    if (prefix_) {
                        const __m512 r2 = _mm512_mul_ps(_mm512_set1_ps(2.0F), fr);
                        e = _mm512_fnmadd_ps(r2, ip, _mm512_add_ps(fa, v_v2));
                        sv = half ? _mm512_fmadd_ps(fe, v_vn, half_slack(fa, _mm512_mul_ps(r2, ip))) : _mm512_mul_ps(fe, v_vn);
                    } else {
                        const __m512 ipc = _mm512_add_ps(ip, v_corr);
                        e = _mm512_fmadd_ps(fr, ipc, _mm512_add_ps(fa, v_v2));
                        sv = half ? _mm512_fmadd_ps(fe, v_vn, half_slack(fa, _mm512_mul_ps(fr, ipc))) : _mm512_mul_ps(fe, v_vn);
                        _mm512_store_ps(ip0[0] + 16 * h, ip);
                    }
                    _mm512_store_ps(est[0] + 16 * h, e);
                    _mm512_store_ps(slack[0] + 16 * h, sv);
                    sumE[h] = e;
                    sumS2[h] = _mm512_mul_ps(sv, sv);
                    sumS[h] = sv;
                    rest[h] = _mm512_add_ps(_mm512_load_ps(drop + 16 * h), v_vdrop);
                    for (size_t s = 1; s < bounded; ++s) {
                        const __m512 d = _mm512_sub_ps(_mm512_load_ps(norms + s * kBatch + 16 * h), _mm512_set1_ps(vn[s]));
                        rest[h] = _mm512_fmadd_ps(d, d, rest[h]);
                    }
                }
            }
            // Can the block still hold a result?  Pooled: est + rest - d_k < sqrt(sum slack^2), tested without the root.
            auto block_alive = [&]() {
                if (pooled_) {
                    unsigned any = 0;
                    for (int h = 0; h < 2; ++h) {
                        const __m512 y = _mm512_sub_ps(_mm512_add_ps(sumE[h], rest[h]), v_dk);
                        any |= _mm512_mask_cmp_ps_mask(valid[h], y, _mm512_setzero_ps(), _CMP_LT_OQ) |
                               _mm512_mask_cmp_ps_mask(valid[h], _mm512_mul_ps(y, y), sumS2[h], _CMP_LT_OQ);
                    }
                    return any != 0;
                }
                unsigned any = 0;
                for (int h = 0; h < 2; ++h) {
                    const __m512 lb = _mm512_add_ps(_mm512_sub_ps(sumE[h], sumS[h]), rest[h]);
                    _mm512_store_ps(lower + 16 * h, lb);
                    any |= _mm512_mask_cmp_ps_mask(valid[h], lb, v_dk, _CMP_LT_OQ);
                }
                return any != 0;
            };

            // ---- stage 0, sketch of the tail, and the pooled bound of the two parts
            __m512 skE[2], skS2[2];
            bool alive;
            if (sk) {
                __m512i t[2];
                fs::scan_u8(blob + sk_code_off_, T.lut, sketch_.bits(), t[0], t[1]);
                const uint8_t* f = blob + sk_fac_off_;
                const __m512 v_delta = _mm512_set1_ps(T.delta), v_off = _mm512_set1_ps(T.offset), v_v2 = _mm512_set1_ps(tail2), v_vn = _mm512_set1_ps(tailn);
                unsigned any = 0;
                for (int h = 0; h < 2; ++h) {
                    const __m512 ip = _mm512_fmadd_ps(_mm512_cvtepi32_ps(t[h]), v_delta, v_off);
                    const __m512 fa = load_factor(f, 0, h, half), fr = load_factor(f, 1, h, half), fe = load_factor(f, 2, h, half);
                    const __m512 resc = _mm512_mul_ps(_mm512_mul_ps(_mm512_set1_ps(2.0F), fr), ip);
                    const __m512 e = _mm512_sub_ps(_mm512_add_ps(fa, v_v2), resc);
                    const __m512 sv = half ? _mm512_fmadd_ps(fe, v_vn, half_slack(fa, resc)) : _mm512_mul_ps(fe, v_vn);
                    skE[h] = _mm512_add_ps(_mm512_add_ps(sumE[h], e), rest[h]);
                    skS2[h] = _mm512_fmadd_ps(sv, sv, sumS2[h]);
                    const __m512 y = _mm512_sub_ps(skE[h], v_dk);
                    any |= _mm512_mask_cmp_ps_mask(valid[h], y, _mm512_setzero_ps(), _CMP_LT_OQ) |
                           _mm512_mask_cmp_ps_mask(valid[h], _mm512_mul_ps(y, y), skS2[h], _CMP_LT_OQ);
                }
                alive = any != 0;
                if (alive) {   // from here on the tail is read segment by segment; norms of segments 2.. are in stage 1
                    if (pf_stage) prefetch_range(cl.stage[1] + b * stage_bytes_[1], stage_bytes_[1]);
                    norms = fptr(cl.stage[1] + b * stage_bytes_[1], norm1_off_);
                    for (int h = 0; h < 2; ++h)
                        for (size_t s = 2; s < S; ++s) {
                            const __m512 d = _mm512_sub_ps(_mm512_load_ps(norms + s * kBatch + 16 * h), _mm512_set1_ps(vn[s]));
                            rest[h] = _mm512_fmadd_ps(d, d, rest[h]);
                        }
                }
            } else {
                alive = block_alive();
            }
            if (stats_on_) {
                ++blocks_;
                if (!alive) ++skipped_[0];
            }
            tick(4);
            if (sk && !alive) continue;

            // ---- stages 1..: one bit of one more segment, until the block can be skipped
            for (size_t s = 1; s < S && alive; ++s) {
                const SegmentIndex& code = *segs_[s].code;
                const uint8_t* sblob = cl.stage[s] + b * stage_bytes_[s];
                if (pf_stage && s + 1 < S) prefetch_range(cl.stage[s + 1] + b * stage_bytes_[s + 1], stage_bytes_[s + 1]);
                __m512i q[2];
                fs::scan_plane(code.wide_tables(), sblob, P[s].table, code.padded_dim(), q[0], q[1]);
                const uint8_t* f = sblob + code.code_bytes();
                const __m512 v_delta = _mm512_set1_ps(P[s].delta), v_off = _mm512_set1_ps(P[s].sum_vl), v_corr = _mm512_set1_ps(P[s].correction);
                const __m512 v_v2 = _mm512_set1_ps(v2[s]), v_vn = _mm512_set1_ps(vn[s]);
                for (int h = 0; h < 2; ++h) {
                    const __m512 ip = _mm512_fmadd_ps(_mm512_cvtepi32_ps(q[h]), v_delta, v_off), ipc = _mm512_add_ps(ip, v_corr);
                    const __m512 fa = load_factor(f, 0, h, half), fr = load_factor(f, 1, h, half), fe = load_factor(f, 2, h, half);
                    const __m512 e = _mm512_fmadd_ps(fr, ipc, _mm512_add_ps(fa, v_v2));
                    const __m512 sv = half ? _mm512_fmadd_ps(fe, v_vn, half_slack(fa, _mm512_mul_ps(fr, ipc))) : _mm512_mul_ps(fe, v_vn);
                    _mm512_store_ps(ip0[s] + 16 * h, ip);
                    _mm512_store_ps(est[s] + 16 * h, e);
                    _mm512_store_ps(slack[s] + 16 * h, sv);
                    sumE[h] = _mm512_add_ps(sumE[h], e);
                    sumS2[h] = _mm512_fmadd_ps(sv, sv, sumS2[h]);
                    sumS[h] = _mm512_add_ps(sumS[h], sv);
                    if (!sk || s >= 2) {   // the estimate replaces the norm bound of this segment
                        const __m512 d = _mm512_sub_ps(_mm512_load_ps(norms + s * kBatch + 16 * h), _mm512_set1_ps(vn[s]));
                        rest[h] = _mm512_fnmadd_ps(d, d, rest[h]);
                    }
                }
                alive = block_alive();
                if (stats_on_ && !alive) ++skipped_[s];
            }
            tick(5);
            if (!alive) continue;
            if (stats_on_) ++blocks_refined_;

            // ---- refinement of the vectors whose bound is below the k-th distance
            if (pooled_)
                for (int h = 0; h < 2; ++h) {
                    __m512 lb = _mm512_add_ps(_mm512_sub_ps(sumE[h], _mm512_sqrt_ps(sumS2[h])), rest[h]);
                    if (sk) lb = _mm512_max_ps(lb, _mm512_sub_ps(skE[h], _mm512_sqrt_ps(skS2[h])));   // both bounds hold: keep the larger
                    _mm512_store_ps(lower + 16 * h, lb);
                }
            float dk = dist_k;
            const uint8_t* recs = cl.records + b * kBatch * rec_bytes_;
            if (pf_rec)
                for (size_t l = 0; l < bs; ++l)
                    if (lower[l] < dk) prefetch_range(recs + l * rec_bytes_, rec_bytes_);
            for (size_t l = 0; l < bs; ++l) {
                if (!(lower[l] < dk)) continue;
                ++refined;
                const uint8_t* rec = recs + l * rec_bytes_;
                float d = drop[l] + vdrop;
                for (size_t s = 0; s < S; ++s) d += est[s][l] - slack[s][l];
                if (prefix_) {   // <plane 0, q'> of the leading segment from its sign bits
                    const uint8_t* bits = rec + lead_bits_off_;
                    __m512 acc = _mm512_setzero_ps();
                    for (size_t t = 0; t < dp; t += 16) {
                        const __mmask16 m = static_cast<__mmask16>(bits[t >> 3] | (static_cast<uint16_t>(bits[(t >> 3) + 1]) << 8));
                        acc = _mm512_mask_add_ps(acc, m, acc, _mm512_loadu_ps(P[0].rotated.data() + t));
                    }
                    ip0[0][l] = _mm512_reduce_add_ps(acc);
                }
                bool pruned = false;
                for (size_t s = 0; s < S && !pruned; ++s) {   // replace bound by estimate, one segment at a time
                    const auto& sg = segs_[s];
                    const float full = sg.code->record_bytes() > 0 ? sg.code->refined_estimate(rec + sg.rec_off, P[s], v2[s], ip0[s][l]) : est[s][l];
                    d += full - (est[s][l] - slack[s][l]);
                    pruned = !(d < dk);
                }
                if (!pruned) {
                    pool.insert(cl.ids[b * kBatch + l], d);
                    dk = pool.top_dist();
                }
            }
            tick(6);
        }
        if (pf_cluster) prefetch_next(~size_t{0});
    }
    if (prof) ++queries_;
    const size_t found = pool.size();
    pool.copy_results(result_ids);
    std::fill(result_ids + found, result_ids + k, rabitqlib::kPidMax);
    if (counters != nullptr) {
        counters->scanned += scanned;
        counters->refined += refined;
    }
}

}  // namespace era
