// C interface to the unmodified SAQ library (github.com/howarlii/SAQ, commit 2163ebc), compiled into its own shared
// library (libsaqarm.so) with SAQ's own flags, C++20, its bundled Eigen 3.4 and hidden symbols, so that it cannot
// clash with RaBitQ-Library's Eigen 5.0 in the benchmark executable.  Only SAQ's public API is used:
// saqlib::IVF::load and saqlib::IVF::search, with an index built by SAQ's own create_index.
#pragma once
#include <cstddef>
#include <cstdint>

extern "C" {
struct SaqArmHandle;
// index_path: written by SAQ's create_index; pca_matrix/pca_mean: written by SAQ's python/pca.py (faiss PCAMatrix,
// y = A (x - mean)); vars_bound_m: SAQ's searcher_vars_bound_m (its default 4).
SaqArmHandle* saqarm_load(const char* index_path, const char* pca_matrix_fvecs, const char* pca_mean_fvecs, float vars_bound_m);
size_t saqarm_dim(const SaqArmHandle* h);
// SAQ's query pipeline on a raw query: PCA projection (dense D x D) followed by IVF::search.
void saqarm_search(SaqArmHandle* h, const float* query, size_t k, size_t nprobe, uint32_t* ids);
// The same split in two, to time SAQ as its paper does (query PCA done beforehand, not timed).
void saqarm_project(const SaqArmHandle* h, const float* query, float* out);
void saqarm_search_projected(SaqArmHandle* h, const float* query_pca, size_t k, size_t nprobe, uint32_t* ids);
// n raw queries (n x dim, row-major) projected at once (one dense GEMM, single-threaded), for batched throughput runs
void saqarm_project_batch(const SaqArmHandle* h, const float* queries, size_t n, float* out);
// max |our projection - SAQ's own projected query| over the first nq rows of a *_query_pca.fvecs file
// raw query i is compared with row row0 + i of SAQ's own projected query file
double saqarm_check_projection(const SaqArmHandle* h, const float* raw_queries, size_t nq, const char* query_pca_fvecs, size_t row0);
void saqarm_free(SaqArmHandle* h);
}
