// Faiss 1.15.0 baselines: IVF-PQ FastScan and OPQ + IVF-PQ FastScan (the release library of the faiss-cpu wheel, headers of
// the v1.15.0 source tag).  4-bit sub-quantizers, codes scanned in registers in blocks of 32, like the first stage of the
// other methods.  Same IVF centroids as every other arm; one query per call, one thread.
#pragma once

#include <omp.h>

#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include <faiss/IndexFlat.h>
#include <faiss/IndexIVFPQFastScan.h>
#include <faiss/IndexPreTransform.h>
#include <faiss/VectorTransform.h>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"

namespace bench {

// One OpenMP thread while Faiss answers a query (the rotation of OPQ is a BLAS call), then the old limit again.  In every call,
// because each Faiss build sets the limit to --build-threads; restored, because Eigen takes no more threads than this limit when
// the next index is built.
struct OneThread {
    const int before = omp_get_max_threads();
    OneThread() { omp_set_num_threads(1); }
    ~OneThread() { omp_set_num_threads(before); }
};

// IVF-PQ FastScan: M = D * B / 4 sub-quantizers of 4 bits (B bits per dimension; M even and M | D), no residual encoding (Faiss' default),
// Faiss' own search, no re-ranking (raw vectors would exceed the memory budget).  The vectors are added with Faiss'
// assignment to a flat quantizer over the shared centroids, i.e. to the nearest centroid: the shared labels.
inline Arm make_faiss_pqfs_arm(const Dataset& ds, const std::string& tag, double bits, size_t threads, uint32_t seed) {
    size_t M = static_cast<size_t>(std::lround(static_cast<double>(ds.d) * bits / 4.0));
    while (M > 2 && (ds.d % M != 0 || M % 2 != 0)) --M;   // M | D, and M even (two 4-bit codes per byte)
    const auto t0 = Clock::now();
    omp_set_num_threads(static_cast<int>(threads));
    auto* quantizer = new faiss::IndexFlatL2(static_cast<faiss::idx_t>(ds.d));
    quantizer->add(static_cast<faiss::idx_t>(ds.nlist), ds.centroids.data());
    auto idx = std::make_shared<faiss::IndexIVFPQFastScan>(quantizer, ds.d, ds.nlist, M, 4);
    idx->own_fields = true;
    const size_t nt = std::min<size_t>(ds.n, 262144);
    std::vector<float> xt(nt * ds.d);
    std::mt19937_64 rng(seed);
    std::vector<size_t> pick(ds.n);
    for (size_t i = 0; i < ds.n; ++i) pick[i] = i;
    std::shuffle(pick.begin(), pick.end(), rng);
    for (size_t i = 0; i < nt; ++i) std::copy(ds.base.data() + pick[i] * ds.d, ds.base.data() + (pick[i] + 1) * ds.d, xt.data() + i * ds.d);
    idx->train(static_cast<faiss::idx_t>(nt), xt.data());
    idx->add(static_cast<faiss::idx_t>(ds.n), ds.base.data());
    // the partition must be the shared one: compare Faiss' list sizes with the shared labels' cluster sizes
    std::vector<size_t> sz(ds.nlist, 0);
    for (size_t i = 0; i < ds.n; ++i) ++sz[ds.labels[i]];
    size_t moved = 0;
    for (size_t c = 0; c < ds.nlist; ++c) moved += sz[c] > idx->invlists->list_size(c) ? sz[c] - idx->invlists->list_size(c) : 0;
    const double build_s = seconds_since(t0);
    const double bytes = static_cast<double>(M) / 2.0 + sizeof(faiss::idx_t);   // code + Faiss' 64-bit id
    std::printf("  [%s] Faiss %s IVF-PQ FastScan M=%zu nbits=4 (%.2f bits/dim) built in %.2f s (%zu threads), %.1f bytes/vector, "
                "%zu vectors in a different list than the shared labels (ties)\n",
                tag.c_str(), "1.15.0", M, 4.0 * static_cast<double>(M) / static_cast<double>(ds.d), build_s, threads, bytes, moved);
    std::fflush(stdout);
    Arm arm;
    arm.tag = tag;
    arm.search = [idx](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
        const OneThread one;
        thread_local std::vector<float> D;
        thread_local std::vector<faiss::idx_t> I;
        D.resize(k);
        I.resize(k);
        faiss::IVFSearchParameters sp;
        sp.nprobe = nprobe;
        idx->search(1, q, static_cast<faiss::idx_t>(k), D.data(), I.data(), &sp);
        for (size_t i = 0; i < k; ++i) ids[i] = I[i] < 0 ? 0xFFFFFFFFU : static_cast<uint32_t>(I[i]);
    };
    arm.fixed = {{"dataset", ds.name}, {"method", "Faiss IVF-PQ FastScan"}, {"code", "pq4fs"}, {"mode", "M" + std::to_string(M)},
                 {"bits_per_dim", fmt(4.0 * static_cast<double>(M) / static_cast<double>(ds.d))}, {"bytes_per_vector", fmt(bytes)},
                 {"build_s", fmt(build_s)}, {"build_threads", fmt(threads)}, {"kappa", "NA"}, {"lut", "uint8"}};
    return arm;
}

// OPQ (Ge et al., CVPR 2013): Faiss' OPQMatrix (its defaults: 50 iterations, 65536 training points) in front of IVF-PQ
// FastScan, the pipeline "OPQ<M>,IVF,PQ<M>x4fs".  The rotation is learned on raw vectors, the coarse quantizer holds the
// shared centroids rotated by the same orthogonal matrix, and the query rotation is inside the timed search.
inline Arm make_faiss_opqfs_arm(const Dataset& ds, const std::string& tag, double bits, size_t threads, uint32_t seed) {
    constexpr size_t nbits = 4;
    size_t M = static_cast<size_t>(std::lround(static_cast<double>(ds.d) * bits / static_cast<double>(nbits)));
    while (M > 1 && (ds.d % M != 0 || M % 2 != 0)) --M;
    const auto t0 = Clock::now();
    omp_set_num_threads(static_cast<int>(threads));
    const size_t nt = std::min<size_t>(ds.n, 262144);
    std::vector<float> xt(nt * ds.d);
    std::mt19937_64 rng(seed);
    std::vector<size_t> pick(ds.n);
    for (size_t i = 0; i < ds.n; ++i) pick[i] = i;
    std::shuffle(pick.begin(), pick.end(), rng);
    for (size_t i = 0; i < nt; ++i) std::copy(ds.base.data() + pick[i] * ds.d, ds.base.data() + (pick[i] + 1) * ds.d, xt.data() + i * ds.d);
    auto* opq = new faiss::OPQMatrix(static_cast<int>(ds.d), static_cast<int>(M));
    // the learned rotation depends only on (data, M, seed), not on where the index lands in memory: it is trained once
    // and cached in the dataset directory, so placement trials and the second k reuse it (training is minutes to an hour)
    const std::string cache = ds.dir + "/opq_cache_M" + std::to_string(M) + "_s" + std::to_string(seed) + ".bin";
    bool cached = false;
    if (FILE* f = std::fopen(cache.c_str(), "rb")) {
        uint64_t hd[2] = {0, 0};
        opq->A.resize(ds.d * ds.d);
        cached = std::fread(hd, sizeof(hd), 1, f) == 1 && hd[0] == ds.d && hd[1] == M &&
                 std::fread(opq->A.data(), sizeof(float), opq->A.size(), f) == opq->A.size();
        std::fclose(f);
        if (cached) {
            opq->is_trained = true;
            opq->set_is_orthonormal();
            if (!opq->is_orthonormal) throw std::runtime_error("cached OPQ rotation is not orthonormal: " + cache);
        }
    }
    if (!cached) {
        opq->train(static_cast<faiss::idx_t>(nt), xt.data());
        if (FILE* f = std::fopen((cache + ".tmp").c_str(), "wb")) {
            const uint64_t hd[2] = {ds.d, M};
            const bool ok = std::fwrite(hd, sizeof(hd), 1, f) == 1 && std::fwrite(opq->A.data(), sizeof(float), opq->A.size(), f) == opq->A.size();
            std::fclose(f);
            if (ok) std::rename((cache + ".tmp").c_str(), cache.c_str());
        }
    }
    std::unique_ptr<float[]> rc(opq->apply(static_cast<faiss::idx_t>(ds.nlist), ds.centroids.data()));
    std::unique_ptr<float[]> rxt(opq->apply(static_cast<faiss::idx_t>(nt), xt.data()));
    auto* quantizer = new faiss::IndexFlatL2(static_cast<faiss::idx_t>(ds.d));
    quantizer->add(static_cast<faiss::idx_t>(ds.nlist), rc.get());
    auto* ivf = new faiss::IndexIVFPQFastScan(quantizer, ds.d, ds.nlist, M, nbits);
    ivf->own_fields = true;
    ivf->train(static_cast<faiss::idx_t>(nt), rxt.get());
    auto idx = std::make_shared<faiss::IndexPreTransform>(opq, ivf);
    idx->own_fields = true;
    idx->add(static_cast<faiss::idx_t>(ds.n), ds.base.data());
    std::vector<size_t> sz(ds.nlist, 0);
    for (size_t i = 0; i < ds.n; ++i) ++sz[ds.labels[i]];
    size_t moved = 0;
    for (size_t c = 0; c < ds.nlist; ++c) moved += sz[c] > ivf->invlists->list_size(c) ? sz[c] - ivf->invlists->list_size(c) : 0;
    const double build_s = seconds_since(t0);
    const double bytes = static_cast<double>(M * nbits) / 8.0 + sizeof(faiss::idx_t);
    std::printf("  [%s] Faiss %s OPQ%zu (%s) + IVF-PQ FastScan M=%zu nbits=%zu (%.2f bits/dim) built in %.2f s (%zu threads), "
                "%.1f bytes/vector, %zu vectors in a different list than the shared labels (ties)\n",
                tag.c_str(), "1.15.0", M, cached ? "rotation from cache" : "rotation trained", M, nbits,
                static_cast<double>(M * nbits) / static_cast<double>(ds.d), build_s, threads, bytes, moved);
    std::fflush(stdout);
    Arm arm;
    arm.tag = tag;
    arm.search = [idx](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
        const OneThread one;
        thread_local std::vector<float> D;
        thread_local std::vector<faiss::idx_t> I;
        D.resize(k);
        I.resize(k);
        faiss::IVFSearchParameters ivp;
        ivp.nprobe = nprobe;
        faiss::SearchParametersPreTransform sp;
        sp.index_params = &ivp;
        idx->search(1, q, static_cast<faiss::idx_t>(k), D.data(), I.data(), &sp);
        for (size_t i = 0; i < k; ++i) ids[i] = I[i] < 0 ? 0xFFFFFFFFU : static_cast<uint32_t>(I[i]);
    };
    arm.fixed = {{"dataset", ds.name}, {"method", "Faiss OPQ + IVF-PQ FastScan"},
                 {"code", "opq4fs"}, {"mode", "M" + std::to_string(M)},
                 {"bits_per_dim", fmt(static_cast<double>(M * nbits) / static_cast<double>(ds.d))}, {"bytes_per_vector", fmt(bytes)},
                 {"build_s", fmt(build_s)}, {"build_threads", fmt(threads)}, {"kappa", "NA"}, {"lut", "uint8"}};
    return arm;
}

}  // namespace bench
