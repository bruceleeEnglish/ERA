// C interface to the unmodified E8Q library (github.com/LuShuhang/E8Q, version 1.0.0, commit 489d6a8; arXiv:2612.06162).
// E8Q is compiled by its own CMakeLists.txt and linked into a shared library of its own (libe8qarm.so) that exports only
// the functions below, because it bundles its own Eigen and hnswlib.  Only E8Q's public API is used.
//
// Every method of this benchmark keeps codes, factors and ids, and no raw vectors.  E8Q's search for that case is
// IVFIndex::search_estimate_only: the scan of its default search, with the results ranked by the estimated distances
// (its paper, Figure 5(a), "without refinement").
//
// E8Q's code has 4 to 8 bits per block of 8 dimensions, i.e. at most 1 bit per dimension.  The default search of the
// 8-bit index re-ranks with raw vectors, so IVFIndex::build copies them into the index.  E8Q's file format also has an
// index without them, which only search_estimate_only accepts.  e8qarm_build makes that one: it encodes the vectors with
// E8Q's own encoder (Quantizer::encode), writes E8Q's index file with the flag "no raw vectors" and opens it with
// IVFIndex::load.  The result is the index of IVFIndex::build without its raw vectors, byte for byte (tests/test_e8q.cpp).
#pragma once
#include <cstddef>
#include <cstdint>

extern "C" {
struct E8qArmHandle;
// base: n x d; labels: the cluster of every vector; bits_per_8d: 4..8; entries: length of E8Q's half tables at 8 bits
// (16, 32 or 64; ignored at 4..7 bits, where E8Q fixes the lookup itself).  E8Q's default rotation (FHT-Kac, seed 0).
E8qArmHandle* e8qarm_build(const float* base, size_t n, size_t d, const float* centroids, size_t nlist, const uint32_t* labels,
                           unsigned bits_per_8d, size_t entries, size_t threads);
// ids: k results, unfilled slots 0xFFFFFFFF; distances: the estimated squared distances, or nullptr.  Thread-safe.
void e8qarm_search(const E8qArmHandle* h, const float* query, size_t k, size_t nprobe, uint32_t* ids, float* distances);
size_t e8qarm_code_bytes(const E8qArmHandle* h);     // code of one vector (after E8Q's padding of the dimensions)
size_t e8qarm_factor_bytes(const E8qArmHandle* h);   // factors of one vector (add, rescale, error)
size_t e8qarm_id_bytes(const E8qArmHandle* h);       // id of one vector
const char* e8qarm_backend(const E8qArmHandle* h);   // the kernel E8Q selected for this CPU
void e8qarm_save(const E8qArmHandle* h, const char* path);   // IVFIndex::save (used by tests/test_e8q.cpp)
void e8qarm_free(E8qArmHandle* h);
}
