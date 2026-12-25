// See saq_arm.h.  Compiled as a separate shared library with SAQ's flags; nothing in SAQ is modified.
#include "saq_arm.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "defines.hpp"
#include "index/ivf.hpp"
#include "utils/IO.hpp"

#define SAQ_EXPORT __attribute__((visibility("default")))

struct SaqArmHandle {
    saqlib::IVF ivf;
    saqlib::SearcherConfig cfg;
    saqlib::FloatRowMat A;  // D x D, row i = i-th principal direction
    Eigen::VectorXf mean;
    size_t d = 0;
    Eigen::VectorXf buf;    // projection scratch
};

extern "C" {
SAQ_EXPORT SaqArmHandle* saqarm_load(const char* index_path, const char* pca_matrix_fvecs, const char* pca_mean_fvecs, float vars_bound_m) {
    Eigen::setNbThreads(1);   // one query thread = one core (no nested GEMM threads in throughput runs)
    auto* h = new SaqArmHandle;
    h->ivf.load(index_path);
    saqlib::FloatRowMat mean;
    saqlib::utils::load_something<float, saqlib::FloatRowMat>(pca_matrix_fvecs, h->A);
    saqlib::utils::load_something<float, saqlib::FloatRowMat>(pca_mean_fvecs, mean);
    h->d = static_cast<size_t>(h->A.cols());
    if (static_cast<size_t>(h->A.rows()) != h->d || static_cast<size_t>(mean.cols()) != h->d)
        throw std::runtime_error("SAQ PCA files have unexpected shapes");
    h->mean = mean.row(0).transpose();
    h->buf.resize(h->d);
    h->cfg.searcher_vars_bound_m = vars_bound_m;
    h->cfg.dist_type = saqlib::DistType::L2Sqr;
    return h;
}

SAQ_EXPORT size_t saqarm_dim(const SaqArmHandle* h) { return h->d; }

SAQ_EXPORT void saqarm_project(const SaqArmHandle* h, const float* query, float* out) {
    Eigen::Map<const Eigen::VectorXf> x(query, h->d);
    Eigen::Map<Eigen::VectorXf> y(out, h->d);
    y.noalias() = h->A * (x - h->mean);
}

SAQ_EXPORT void saqarm_project_batch(const SaqArmHandle* h, const float* queries, size_t n, float* out) {
    Eigen::Map<const saqlib::FloatRowMat> X(queries, static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(h->d));
    Eigen::Map<saqlib::FloatRowMat> Y(out, static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(h->d));
    Y.noalias() = (X.rowwise() - h->mean.transpose()) * h->A.transpose();
}

SAQ_EXPORT void saqarm_search_projected(SaqArmHandle* h, const float* query_pca, size_t k, size_t nprobe, uint32_t* ids) {
    Eigen::RowVectorXf q = Eigen::Map<const Eigen::RowVectorXf>(query_pca, h->d);
    h->ivf.search(q, k, nprobe, h->cfg, ids);
}

SAQ_EXPORT void saqarm_search(SaqArmHandle* h, const float* query, size_t k, size_t nprobe, uint32_t* ids) {
    Eigen::Map<const Eigen::VectorXf> x(query, h->d);
    Eigen::RowVectorXf q = (h->A * (x - h->mean)).transpose();
    h->ivf.search(q, k, nprobe, h->cfg, ids);
}

SAQ_EXPORT double saqarm_check_projection(const SaqArmHandle* h, const float* raw_queries, size_t nq, const char* query_pca_fvecs,
                                          size_t row0) {
    saqlib::FloatRowMat ref;
    saqlib::utils::load_something<float, saqlib::FloatRowMat>(query_pca_fvecs, ref);
    std::vector<float> y(h->d);
    double worst = 0;
    for (size_t i = 0; i < nq && row0 + i < static_cast<size_t>(ref.rows()); ++i) {
        saqarm_project(h, raw_queries + i * h->d, y.data());
        for (size_t j = 0; j < h->d; ++j)
            worst = std::max(worst, static_cast<double>(std::abs(y[j] - ref(static_cast<Eigen::Index>(row0 + i), static_cast<Eigen::Index>(j)))));
    }
    return worst;
}

SAQ_EXPORT void saqarm_free(SaqArmHandle* h) { delete h; }
}
