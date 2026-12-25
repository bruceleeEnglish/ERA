// ERA and the base variant as benchmark arms (experiments/ann_interleaved.cpp).
#pragma once

#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"
#include "era_index.hpp"

namespace bench {

struct EraArmSpec {
    std::string plan;             // "192x8-384x5-256x2-192x0"
    era::EraOptions options;
    unsigned flags = 0;           // EraIndex::kPrefetch*, kMixedProjection
    bool identity = false;        // no PCA (a plan of one segment gains nothing from it)
    bool projection_timed = true; // false: the query projection is done before timing
};

// Three spellings of an arm, fields separated by ':'
//   era:<plan>:<L>:<M>[:<flags>]        ERA with L = 1 to 6 lead planes and an M-bit simplex sketch (M = 0: no sketch)
//   base:<plan>[:<flags>]               the base variant: a uniform one-bit first pass
//   seg2x:<flags>:<plan>[:<mode>[:<sketch>]]   the long form, used by the arm files in logs/
//        mode    p1 (pooled bound, L >= 2 lead planes; default) | pool1 (pooled bound, L = 1) | saq (base variant)
//        sketch  t{g|c|s}<M>[z<z_T>]: sign, cross-polytope or simplex code, M bits, coefficient z_T (default 1.9)
// flags: one character each
//   c s r   prefetch the next cluster / the next stage / the records (one query thread)
//   8       int8 projection rows for segments of at most 4 bits
//   h       first-pass factors in fp16
//   2..6    number L of lead planes (mode p1; default 3)
//   i       identity instead of the PCA
//   n       query projection outside the timed region
//   g q 0   accepted for compatibility with the logs (interleaved projection matrix and square-root-free block test
//           are always on; 0 = no flag)
inline EraArmSpec parse_era_arm(const std::vector<std::string>& f) {
    EraArmSpec a;
    std::string flags, mode, sketch;
    if (f[0] == "era" && (f.size() == 4 || f.size() == 5)) {
        a.plan = f[1];
        if (f[2].size() != 1 || f[2][0] < '1' || f[2][0] > '6') throw std::invalid_argument("ERA arm lead planes '" + f[2] + "' (1 to 6)");
        a.options.lead_planes = std::stoi(f[2]);
        mode = a.options.lead_planes == 1 ? "pool1" : "p1";
        flags = (f.size() == 5 ? f[4] : "csr8h") + (a.options.lead_planes == 1 ? "" : f[2]);
        if (f[3] != "0") sketch = "ts" + f[3] + "z2.5";
    } else if (f[0] == "base" && (f.size() == 2 || f.size() == 3)) {
        a.plan = f[1];
        mode = "saq";
        flags = f.size() == 3 ? f[2] : "csr8";
    } else if (f[0] == "seg2x" && f.size() >= 3 && f.size() <= 5) {
        flags = f[1];
        a.plan = f[2];
        mode = f.size() >= 4 ? f[3] : "p1";
        if (f.size() == 5) sketch = f[4];
    } else {
        throw std::invalid_argument("bad ERA arm (see methods/era/era_arm.hpp)");
    }
    int planes = 3;
    for (char ch : flags) {
        if (ch == 'c') a.flags |= era::EraIndex::kPrefetchCluster;
        else if (ch == 's') a.flags |= era::EraIndex::kPrefetchStage;
        else if (ch == 'r') a.flags |= era::EraIndex::kPrefetchRecord;
        else if (ch == '8') a.flags |= era::EraIndex::kMixedProjection;
        else if (ch == 'h') a.options.half_factors = true;
        else if (ch == 'i') a.identity = true;
        else if (ch == 'n') a.projection_timed = false;
        else if (ch >= '2' && ch <= '6') planes = ch - '0';
        else if (ch != 'g' && ch != 'q' && ch != '0') throw std::invalid_argument(std::string("ERA arm flag '") + ch + "'");
    }
    if (mode == "p1") a.options.filter = era::Filter::kPrefix;
    else if (mode == "pool1") a.options.filter = era::Filter::kPooled;
    else if (mode == "saq" || mode == "base") a.options.filter = era::Filter::kBase;
    else throw std::invalid_argument("ERA arm mode '" + mode + "'");
    a.options.lead_planes = a.options.filter == era::Filter::kPrefix ? planes : 1;
    if (!sketch.empty()) {
        const size_t kind = sketch.size() < 3 || sketch[0] != 't' ? std::string::npos : std::string("gcs").find(sketch[1]);
        if (kind == std::string::npos) throw std::invalid_argument("ERA arm sketch '" + sketch + "'");
        const size_t z = sketch.find('z');
        a.options.sketch_kind = static_cast<int>(kind);
        a.options.sketch_bits = std::stoul(sketch.substr(2, z == std::string::npos ? std::string::npos : z - 2));
        a.options.sketch_z = z == std::string::npos ? 1.9 : std::stod(sketch.substr(z + 1));
    }
    return a;
}

// pca_prefix: <prefix>_pca_matrix.fvecs (D x D, rows by decreasing variance) and <prefix>_pca_mean.fvecs, as written by
// SAQ's python/pca.py, by methods/saq/pca_stream.py or by scripts/data/make_pca.py
inline Arm make_era_arm(const Dataset& ds, const std::string& tag, const EraArmSpec& a, const std::string& pca_prefix, uint32_t seed, size_t threads) {
    std::vector<float> A, mean;
    if (a.identity) {
        A.assign(ds.d * ds.d, 0.0F);
        for (size_t i = 0; i < ds.d; ++i) A[i * ds.d + i] = 1.0F;
        mean.assign(ds.d, 0.0F);
    } else {
        size_t r = 0, c = 0, r2 = 0, c2 = 0;
        A = read_vecs<float>(pca_prefix + "_pca_matrix.fvecs", r, c);
        mean = read_vecs<float>(pca_prefix + "_pca_mean.fvecs", r2, c2);
        if (r != ds.d || c != ds.d || c2 != ds.d) throw std::runtime_error("the PCA files do not match the dimension of the dataset");
    }
    auto idx = std::make_shared<era::EraIndex>(ds.d, ds.nlist, a.options);
    idx->set_pca(A, mean);
    idx->set_flags(a.flags);
    const auto t0 = Clock::now();
    idx->build(ds.base.data(), ds.n, ds.centroids.data(), ds.labels.data(), a.plan, seed, threads);
    const double build_s = seconds_since(t0);

    {   // self-check: the batched projection equals the single-query one bit for bit; error of the int8 rows
        const size_t n = std::min<size_t>(ds.nq, 37), pd = idx->projection_size();
        std::vector<float> batch(n * pd, 0.0F), one(pd, 0.0F), exact(pd, 0.0F);
        idx->project_batch(ds.queries.data(), n, batch.data());
        double num = 0, den = 0;
        for (size_t i = 0; i < n; ++i) {
            idx->project(ds.queries.data() + i * ds.d, one.data());
            if (std::memcmp(one.data(), batch.data() + i * pd, pd * sizeof(float)) != 0) throw std::runtime_error("batched projection mismatch");
            idx->project(ds.queries.data() + i * ds.d, exact.data(), false);
            for (size_t j = 0; j < pd; ++j) {
                num += static_cast<double>(one[j] - exact[j]) * (one[j] - exact[j]);
                den += static_cast<double>(exact[j]) * exact[j];
            }
        }
        if ((a.flags & era::EraIndex::kMixedProjection) != 0)
            std::printf("  [%s] int8 query projection: relative error %.2e\n", tag.c_str(), std::sqrt(num / den));
    }
    std::printf("  [%s] %s, plan %s, built in %.2f s (%zu threads), %.1f bytes/vector\n", tag.c_str(),
                a.options.filter == era::Filter::kBase ? "base variant" : "ERA", idx->describe().c_str(), build_s, threads, idx->bytes_per_vector());
    std::fflush(stdout);

    Arm arm;
    arm.tag = tag;
    const size_t d = ds.d, pd = idx->projection_size();
    auto add = [](SearchStats& st, const era::SearchCounters& c) {
        st.scanned += c.scanned;
        st.exact += c.refined;
        st.available = true;
    };
    if (a.projection_timed) {
        arm.search = [idx, add](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats& st) {
            era::SearchCounters c;
            idx->search(q, k, nprobe, ids, &c);
            add(st, c);
        };
        // throughput mode with --batch: the projections of the whole batch in one pass over the matrix (timed as well)
        arm.search_batch = [idx, add, d, pd](const float* qs, size_t n, size_t k, size_t nprobe, uint32_t* ids, SearchStats& st) {
            thread_local std::vector<float> proj;
            proj.resize(n * pd);
            idx->project_batch(qs, n, proj.data());
            era::SearchCounters c;
            for (size_t i = 0; i < n; ++i) idx->search(qs + i * d, k, nprobe, ids + i * k, &c, proj.data() + i * pd);
            add(st, c);
        };
    } else {
        auto proj = std::make_shared<std::vector<float>>(ds.nq * pd);
        for (size_t i = 0; i < ds.nq; ++i) idx->project(ds.queries.data() + i * d, proj->data() + i * pd);
        const float* first = ds.queries.data();
        arm.search = [idx, add, proj, first, d, pd](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats& st) {
            era::SearchCounters c;
            idx->search(q, k, nprobe, ids, &c, proj->data() + static_cast<size_t>(q - first) / d * pd);
            add(st, c);
        };
    }
    // the method and mode names of the logs, so that logs and new runs are read by the same scripts
    const char* suffix = a.options.filter == era::Filter::kPrefix ? "" : a.options.filter == era::Filter::kPooled ? "/pool1" : "/saqfilter";
    arm.fixed = {{"dataset", ds.name},
                 {"method", a.projection_timed ? "Ours: segmented v2" : "Ours: segmented v2 (query PCA untimed)"},
                 {"code", "seg2"},
                 {"mode", a.plan + suffix},
                 {"bits_per_dim", "NA"},
                 {"bytes_per_vector", fmt(idx->bytes_per_vector())},
                 {"build_s", fmt(build_s)},
                 {"build_threads", fmt(threads)},
                 {"kappa", "NA"},
                 {"lut", "per-segment"}};
    return arm;
}

}  // namespace bench
