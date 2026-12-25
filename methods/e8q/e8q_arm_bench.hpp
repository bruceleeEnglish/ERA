// E8Q (official code, unmodified) as a benchmark arm, through the C interface of libe8qarm.so.
//   e8q:<b>[:e<16|32|64>]   b = 4..8 bits per block of 8 dimensions (8 = 1 bit per dimension, its widest code), results
//                           ranked by its estimated distances (no raw vectors, as for every arm); e: entries of its
//                           lookup tables at 8 bits, 16 by default (the layout its paper uses on AVX2)
// The index is built over the IVF centroids and assignments that every other arm uses; below 20,000 clusters E8Q's own
// routing is a flat scan of the centroids, as in the other arms.
#pragma once
#include <cstdio>
#include <memory>
#include <string>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"
#include "e8q_arm.h"

namespace bench {

inline Arm make_e8q_arm(const Dataset& ds, const std::string& tag, unsigned bits_per_8d, size_t entries, size_t threads) {
    const auto t0 = Clock::now();
    std::shared_ptr<E8qArmHandle> h(e8qarm_build(ds.base.data(), ds.n, ds.d, ds.centroids.data(), ds.nlist, ds.labels.data(),
                                                 bits_per_8d, entries, threads),
                                    e8qarm_free);
    const double build_s = seconds_since(t0);
    const size_t code = e8qarm_code_bytes(h.get()), factors = e8qarm_factor_bytes(h.get()), id = e8qarm_id_bytes(h.get());
    const std::string layout = bits_per_8d == 8 ? "e" + std::to_string(entries) : "own";
    std::printf("  [%s] E8Q %u bits per 8 dims, kernel \"%s\", tables %s, built in %.2f s (%zu threads), %zu + %zu + %zu bytes/vector\n",
                tag.c_str(), bits_per_8d, e8qarm_backend(h.get()), layout.c_str(), build_s, threads, code, factors, id);
    std::fflush(stdout);
    Arm arm;
    arm.tag = tag;
    arm.search = [h](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) {
        e8qarm_search(h.get(), q, k, nprobe, ids, nullptr);
    };
    arm.fixed = {{"dataset", ds.name},
                 {"method", "E8Q (official code 489d6a8)"},
                 {"code", "e8q"},
                 {"mode", std::to_string(bits_per_8d) + "b8d-" + layout + "-estimates"},
                 {"bits_per_dim", fmt(bits_per_8d / 8.0)},
                 {"bytes_per_vector", fmt(code + factors + id)},
                 {"build_s", fmt(build_s)},
                 {"build_threads", fmt(threads)},
                 {"kappa", "NA"},
                 {"lut", e8qarm_backend(h.get())}};
    return arm;
}

}  // namespace bench
