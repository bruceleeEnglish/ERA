// The original RaBitQ-Library IVF index as a benchmark arm (public C++ API only, unmodified library).
//   bits = 32 : 1-bit RaBitQ + error-bound pruning + exact re-ranking with raw vectors (RaBitQ paper setting)
//   bits = 1  : 1-bit RaBitQ, ranked by estimated distances
//   bits = 2..9 : extended RaBitQ (1-bit FastScan filter + (bits-1)-bit refinement), no raw vectors
#pragma once

#include <cstdio>
#include <memory>
#include <string>

#include "../../common/common.hpp"
#include "../../common/sweep.hpp"
#include "rabitqlib/core/data_layout.hpp"
#include "rabitqlib/core/types.hpp"
#include "rabitqlib/fastscan/data_layout.hpp"
#include "rabitqlib/index/ivf/ivf.hpp"
#include "rabitqlib/index/ivf/types.hpp"

namespace bench {

inline Arm make_rabitqlib_arm(const Dataset& ds, const std::string& tag, size_t bits, uint32_t seed, size_t threads) {
    // Flat routing is what InitializerType::Auto resolves to below 5000 clusters; fixed explicitly so that our
    // index uses the same router.
    auto ivf = std::make_shared<rabitqlib::ivf::IVF>(ds.d, ds.nlist, bits, rabitqlib::METRIC_L2, seed,
                                                     rabitqlib::RotatorType::FhtKacRotator, rabitqlib::ivf::InitializerType::Flat);
    const auto t0 = Clock::now();
    ivf->set_centroids(ds.centroids.data(), threads);
    ivf->add(ds.base.data(), ds.n, ds.labels.data(), /*fast_quantization=*/false, threads);
    const double build_s = seconds_since(t0);
    std::printf("  [%s] RaBitQ-Library bits=%zu built in %.2f s (%zu threads)\n", tag.c_str(), bits, build_s, threads);
    std::fflush(stdout);

    const size_t padded = round_up(ds.d, 32);
    // Storage per vector as laid out by the library: the 32-vector FastScan batch (codes + three float
    // factors), plus the extra-bit record or the raw float vector.
    double bytes = static_cast<double>(rabitqlib::BatchDataMap<float>::data_bytes(padded)) / 32.0;
    if (bits == 32) bytes += 4.0 * ds.d;
    if (bits >= 2 && bits <= 9) bytes += static_cast<double>(rabitqlib::ExDataMap<float>::data_bytes(padded, bits - 1));
    bytes += sizeof(rabitqlib::PID);   // the vector id kept per vector (counted for every method)

    Arm arm;
    arm.tag = tag;
    arm.search = [ivf](const float* q, size_t k, size_t nprobe, uint32_t* ids, SearchStats&) { ivf->search(q, k, nprobe, ids); };
    arm.fixed = {{"dataset", ds.name},
                 {"method", "RaBitQ-Library"},
                 {"code", bits <= 1 || bits == 32 ? "rabitq" : "ext-rabitq"},
                 {"mode", bits == 32 ? "1bit+raw" : fmt(bits) + "bit"},
                 {"bits_per_dim", bits == 32 ? "1" : fmt(bits)},
                 {"bytes_per_vector", fmt(bytes)},
                 {"build_s", fmt(build_s)},
                 {"build_threads", fmt(threads)},
                 {"kappa", "NA"},
                 // IVF::search's own default: high-accuracy tables iff ex_bits > 2 (bits >= 4) without raw vectors
                 {"lut", (bits >= 4 && bits <= 9) ? "uint16" : "uint8"}};
    return arm;
}

}  // namespace bench
