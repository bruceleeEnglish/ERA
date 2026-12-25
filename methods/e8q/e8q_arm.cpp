// See e8q_arm.h.  Compiled into a separate shared library; nothing in E8Q is modified.
#include "e8q_arm.h"

#include <sys/mman.h>
#include <unistd.h>

#include <algorithm>
#include <cstring>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include <e8q/ivf_index.hpp>
#include <e8q/quantizer.hpp>

#define E8Q_EXPORT __attribute__((visibility("default")))

struct E8qArmHandle {
    e8q::IVFIndex index;
};

namespace {

// E8Q's index file, version 10: this header (DiskHeader in E8Q's src/internal.hpp), then the arrays, each preceded by its
// length (uint64): rotation, rotated centroids, list offsets, ids, factors, codes, raw vectors.
struct FileHeader {
    char magic[8];
    uint32_t version;
    uint64_t dimension, padded_dimension, num_clusters, num_vectors, code_stride;
    uint8_t bits_per_8d, fastscan, reserved[6];   // reserved: codebook (2 = 256 words), kind of rotation, content flags
};
constexpr uint8_t kNoRawVectors = 2;              // content flag of IVFIndex::save for an index without raw vectors
struct Factor {
    float add, rescale, error;
};

template <typename T>
void write_array(std::ofstream& out, const std::vector<T>& a) {
    const uint64_t count = a.size();
    out.write(reinterpret_cast<const char*>(&count), sizeof count);
    out.write(reinterpret_cast<const char*>(a.data()), static_cast<std::streamsize>(sizeof(T) * a.size()));
}

// a file in memory with a path, as E8Q's loader takes a path; gone when closed
struct MemoryFile {
    int fd;
    std::string path;
    MemoryFile() : fd(memfd_create("e8q-index", 0)), path("/proc/self/fd/" + std::to_string(fd)) {
        if (fd < 0) throw std::runtime_error("memfd_create failed");
    }
    ~MemoryFile() { close(fd); }
    MemoryFile(const MemoryFile&) = delete;
    MemoryFile& operator=(const MemoryFile&) = delete;
};

void write_index_without_raw_vectors(const std::string& path, const float* base, size_t n, size_t d, const float* centroids,
                                     size_t nlist, const uint32_t* labels, size_t entries, size_t threads) {
    const e8q::Rotation rotation = e8q::Rotation::fht_kac(d);   // the default of IVFIndex
    const size_t padded = rotation.padded_dimension(), stride = padded / 8;
    // posting lists as in IVFIndex::build: the ids of a list in ascending order
    std::vector<uint32_t> offsets(nlist + 1), ids(n);
    for (size_t i = 0; i < n; ++i) {
        if (labels[i] >= nlist) throw std::invalid_argument("E8Q arm: label out of range");
        ++offsets[labels[i] + 1];
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    std::vector<uint32_t> next(offsets.begin(), offsets.end() - 1);
    for (size_t i = 0; i < n; ++i) ids[next[labels[i]]++] = static_cast<uint32_t>(i);
    std::vector<float> rotated_centroids(nlist * padded);
    rotation.apply_rows(centroids, nlist, rotated_centroids.data(), threads);
    std::vector<Factor> factors(n);
    std::vector<uint8_t> codes(n * stride);
#pragma omp parallel for schedule(dynamic) num_threads(static_cast<int>(threads))
    for (size_t list = 0; list < nlist; ++list) {
        const e8q::Quantizer quantizer(d, entries, centroids + list * d, rotation);
        for (size_t pos = offsets[list]; pos < offsets[list + 1]; ++pos) {
            const e8q::EncodedVector v = quantizer.encode(base + static_cast<size_t>(ids[pos]) * d);
            std::copy(v.codes.begin(), v.codes.end(), codes.begin() + static_cast<std::ptrdiff_t>(pos * stride));
            factors[pos] = {v.add, v.rescale, v.error};
        }
    }
    FileHeader h;
    std::memset(&h, 0, sizeof h);
    std::memcpy(h.magic, "E8QIVF", 6);
    h.version = 10;
    h.dimension = d;
    h.padded_dimension = padded;
    h.num_clusters = nlist;
    h.num_vectors = n;
    h.code_stride = stride;
    h.bits_per_8d = 8;
    h.fastscan = 1;
    h.reserved[0] = 2;
    h.reserved[1] = static_cast<uint8_t>(rotation.kind());
    h.reserved[2] = kNoRawVectors;
    std::ofstream out(path, std::ios::binary);
    out.write(reinterpret_cast<const char*>(&h), sizeof h);
    write_array(out, rotation.signs());
    write_array(out, rotated_centroids);
    write_array(out, offsets);
    write_array(out, ids);
    write_array(out, factors);
    write_array(out, codes);
    write_array(out, std::vector<float>());
    out.close();
    if (!out) throw std::runtime_error("E8Q arm: cannot write the index file");
}

}  // namespace

extern "C" {
E8Q_EXPORT E8qArmHandle* e8qarm_build(const float* base, size_t n, size_t d, const float* centroids, size_t nlist,
                                      const uint32_t* labels, unsigned bits_per_8d, size_t entries, size_t threads) {
    if (bits_per_8d == 8) {
        const MemoryFile file;
        write_index_without_raw_vectors(file.path, base, n, d, centroids, nlist, labels, entries, threads);
        return new E8qArmHandle{e8q::IVFIndex::load(file.path, entries)};
    }
    e8q::IVFIndex index(e8q::IndexConfig::subbit(d, nlist, bits_per_8d));   // build() keeps no raw vectors at these rates
    index.build(base, n, centroids, labels, threads);
    return new E8qArmHandle{std::move(index)};
}

E8Q_EXPORT void e8qarm_search(const E8qArmHandle* h, const float* query, size_t k, size_t nprobe, uint32_t* ids, float* distances) {
    h->index.search_estimate_only(query, k, nprobe, ids, distances);
}

E8Q_EXPORT size_t e8qarm_code_bytes(const E8qArmHandle* h) {
    return (h->index.padded_dimension() / 8 * h->index.config().bits_per_8d + 7) / 8;
}
E8Q_EXPORT size_t e8qarm_factor_bytes(const E8qArmHandle*) { return sizeof(Factor); }
E8Q_EXPORT size_t e8qarm_id_bytes(const E8qArmHandle*) { return sizeof(uint32_t); }
E8Q_EXPORT const char* e8qarm_backend(const E8qArmHandle* h) { return h->index.backend(); }
E8Q_EXPORT void e8qarm_save(const E8qArmHandle* h, const char* path) { h->index.save(path); }
E8Q_EXPORT void e8qarm_free(E8qArmHandle* h) { delete h; }
}
