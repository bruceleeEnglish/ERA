// SAQ (official code, unmodified) as a benchmark arm, through the C interface of libsaqarm.so.
//   saq:<B>        SAQ's query pipeline timed end to end: query PCA (dense D x D) + IVF::search
//   saq:<B>:nopca  query PCA done before timing, as in SAQ's own test_qps (its paper's protocol)
// The index is the one written by SAQ's create_index (same IVF centroids and assignments as every other arm).
#pragma once
#include <algorithm>
#include <cstdio>
#include <memory>
#include <string>
#include <sys/stat.h>
#include <vector>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"
#include "saq_arm.h"

namespace bench {

// caq: SAQ's code adjustment without dimension segmentation (its CAQ, built by create_index -enable_segmentation=false)
inline Arm make_saq_arm(const Dataset& ds, const std::string& tag, const std::string& bits, const std::string& saq_dir,
                        const std::string& saq_name, bool pca_timed, double vars_bound_m, bool caq = false) {
    const std::string index = saq_dir + "/ivf" + std::to_string(ds.nlist) + "_b" + bits + (caq ? "_caq_adj_pca.index" : "_caq_adj_seg_pca.index");
    const std::string pre = saq_dir + "/" + saq_name;
    struct stat st {};
    if (stat(index.c_str(), &st) != 0) throw std::runtime_error("SAQ index not found: " + index);
    SaqArmHandle* raw = saqarm_load(index.c_str(), (pre + "_pca_matrix.fvecs").c_str(), (pre + "_pca_mean.fvecs").c_str(),
                                    static_cast<float>(vars_bound_m));
    std::shared_ptr<SaqArmHandle> h(raw, saqarm_free);
    // SAQ's data may be zero-padded to a multiple of 64 dimensions (scripts/data/pad_for_saq.py: SAQ cannot load its own
    // index otherwise); queries are then zero-padded the same way (distances unchanged)
    const size_t D = saqarm_dim(raw);
    if (D < ds.d || D > (ds.d + 63) / 64 * 64) throw std::runtime_error("SAQ index dimension mismatch");
    auto padded = std::make_shared<std::vector<float>>(ds.nq * D, 0.0F);
    for (size_t i = 0; i < ds.nq; ++i) std::copy(ds.queries.data() + i * ds.d, ds.queries.data() + (i + 1) * ds.d, padded->data() + i * D);
    const double err = saqarm_check_projection(raw, padded->data(), std::min<size_t>(ds.nq, 16), (pre + "_query_pca.fvecs").c_str(), ds.q_begin);
    const double bytes = static_cast<double>(st.st_size) / static_cast<double>(ds.n);
    std::printf("  [%s] %s B=%s m=%g loaded from %s (%.1f bytes/vector incl. its layout); PCA check max|diff|=%.2e; query PCA %s\n",
                tag.c_str(), caq ? "CAQ (SAQ code, no segmentation)" : "SAQ", bits.c_str(), vars_bound_m, index.c_str(), bytes, err,
                pca_timed ? "timed" : "NOT timed (SAQ paper protocol)");
    std::fflush(stdout);
    if (err > 1e-3) throw std::runtime_error("SAQ query projection does not match SAQ's own PCA output");

    Arm arm;
    arm.tag = tag;
    if (pca_timed && D == ds.d) {
        arm.search = [h](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) { saqarm_search(h.get(), q, k, nprobe, ids); };
        // throughput mode with --batch: SAQ's query PCA for the whole batch as one GEMM (timed), then each query
        arm.search_batch = [h, D](const float* qs, size_t n, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
            thread_local std::vector<float> proj;
            proj.resize(n * D);
            saqarm_project_batch(h.get(), qs, n, proj.data());
            for (size_t i = 0; i < n; ++i) saqarm_search_projected(h.get(), proj.data() + i * D, k, nprobe, ids + i * k);
        };
    } else if (pca_timed) {   // padding inside the timed region (a copy of d floats)
        const size_t d = ds.d;
        arm.search = [h, d, D](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
            thread_local std::vector<float> buf;
            buf.assign(D, 0.0F);
            std::copy(q, q + d, buf.data());
            saqarm_search(h.get(), buf.data(), k, nprobe, ids);
        };
    } else {
        auto proj = std::make_shared<std::vector<float>>(ds.nq * D);
        for (size_t i = 0; i < ds.nq; ++i) saqarm_project(raw, padded->data() + i * D, proj->data() + i * D);
        const float* qbase = ds.queries.data();
        const size_t d = ds.d;
        arm.search = [h, proj, qbase, d, D](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
            const size_t i = static_cast<size_t>(q - qbase) / d;
            saqarm_search_projected(h.get(), proj->data() + i * D, k, nprobe, ids);
        };
    }
    arm.fixed = {{"dataset", ds.name},
                 {"method", caq ? "CAQ (SAQ official code 2163ebc; no segmentation)" : "SAQ (official code 2163ebc)"},
                 {"code", caq ? "caq" : "saq"},
                 {"mode", bits + "bit-m" + fmt(vars_bound_m) + (pca_timed ? "" : "-pca-untimed")},
                 {"bits_per_dim", bits},
                 {"bytes_per_vector", fmt(bytes)},
                 {"build_s", "NA"},
                 {"build_threads", "NA"},
                 {"kappa", "NA"},
                 {"lut", "uint16"}};
    return arm;
}

}  // namespace bench
