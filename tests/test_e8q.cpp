// Checks of the E8Q arm (methods/e8q), to run before any benchmark with it.  "E8Q's own index" is IVFIndex::build of the
// unmodified library, called directly; the arm goes through libe8qarm.so as in the benchmark.
//   T1  the arm's index is E8Q's own index without the raw vectors: the file saved from the arm equals the file saved
//       from E8Q's own index byte for byte, except the raw vectors at its end and the flag that says they are missing;
//       the bytes per vector the arm reports are those of the file
//   T2  the arm returns the ids and distances of E8Q's own index (search_estimate_only), bit for bit, at 8 bits with the
//       three table layouts and at 4 to 7 bits
//   T3  the distances are the estimates of E8Q's paper, |r|^2 + |q'|^2 - 2 |r|^2 <u,q'> / <u,r> (r, q': rotated residuals of
//       vector and query, u: decoded direction), recomputed here in double precision.  They differ only by the rounding of
//       E8Q's lookup tables, which hold the rotated query itself: 2 entries per block of 8 dimensions, each rounded to a
//       multiple of (largest entry) / 63.  The deviations must have the standard deviation this predicts.
//       The mean similarity <u,r>/|r| is that of E8Q's FastScan code book, 0.8225 in its paper (0.798 for a sign code)
//   T4  the shared partition: for nprobe = P every result lies in the lists of the P nearest centroids; slots beyond the
//       vectors of these lists are 0xFFFFFFFF
//   T5  16 threads searching one index at the same time return what one thread returns
//   build/test_e8q                    synthetic data
//   build/test_e8q data/gist1m ...    T1 and T2 (8 bits, 16 entries) on the vectors, centroids and labels of a data set
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include <e8q/ivf_index.hpp>
#include <e8q/quantizer.hpp>

#include "../common/common.hpp"
#include "../methods/e8q/e8q_arm_bench.hpp"

namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    std::printf("  [%s] %s\n", ok ? " ok " : "FAIL", what.c_str());
    std::fflush(stdout);
    if (!ok) ++failures;
}

constexpr uint32_t kEmpty = 0xFFFFFFFFU;
constexpr size_t kThreads = 8;

// clustered vectors with decaying scales; the list sizes include 0, 1, 63, 64 and 65 (E8Q scans blocks of 64), and 5% of
// the vectors are NOT assigned to their nearest centroid, so an index that ignored the labels would be seen
bench::Dataset synthetic(size_t d, size_t nlist, uint32_t seed) {
    bench::Dataset ds;
    ds.name = "synthetic";
    ds.d = d;
    ds.nlist = nlist;
    std::mt19937 rng(seed);
    std::normal_distribution<float> nd;
    ds.centroids.resize(nlist * d);
    for (auto& x : ds.centroids) x = nd(rng);
    const std::vector<size_t> special = {0, 1, 63, 64, 65};
    for (size_t c = 0; c < nlist; ++c) {
        const size_t size = c < special.size() ? special[c] : 40 + rng() % 200;
        for (size_t i = 0; i < size; ++i) {
            for (size_t j = 0; j < d; ++j)
                ds.base.push_back(ds.centroids[c * d + j] + 0.8F * nd(rng) / (1.0F + 3.0F * static_cast<float>(j) / static_cast<float>(d)));
            ds.labels.push_back(static_cast<uint32_t>(c >= special.size() && rng() % 20 == 0 ? special.size() + rng() % (nlist - special.size()) : c));
        }
    }
    ds.n = ds.labels.size();
    ds.nq = 40;
    for (size_t q = 0; q < ds.nq; ++q) {
        const size_t v = rng() % ds.n;
        for (size_t j = 0; j < d; ++j) ds.queries.push_back(ds.base[v * d + j] + 0.3F * nd(rng));
    }
    return ds;
}

std::vector<char> bytes_of(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

e8q::IVFIndex own_index(const bench::Dataset& ds, unsigned bits, size_t entries) {
    e8q::IVFIndex own(bits == 8 ? e8q::IndexConfig(ds.d, ds.nlist, entries) : e8q::IndexConfig::subbit(ds.d, ds.nlist, bits));
    own.build(ds.base.data(), ds.n, ds.centroids.data(), ds.labels.data(), kThreads);
    return own;
}

struct Handle {
    E8qArmHandle* h;
    Handle(const bench::Dataset& ds, unsigned bits, size_t entries)
        : h(e8qarm_build(ds.base.data(), ds.n, ds.d, ds.centroids.data(), ds.nlist, ds.labels.data(), bits, entries, kThreads)) {}
    ~Handle() { e8qarm_free(h); }
};

void t1_same_index(const bench::Dataset& ds, const e8q::IVFIndex& own, const E8qArmHandle* arm, const std::string& what) {
    const std::string pa = "test_e8q_own.tmp", pb = "test_e8q_arm.tmp";
    own.save(pa);
    e8qarm_save(arm, pb.c_str());
    // positions in the file: header 64 bytes (magic 8, version 4, padding 4, five uint64, bits, fastscan, reserved[6]),
    // arrays of rotation, centroids, offsets, ids, factors, codes, raw vectors, each after its length (uint64)
    const size_t p = own.padded_dimension(), flag = 56 + 2 + 2;
    const size_t fixed = 64 + (8 + p / 2) + (8 + 4 * ds.nlist * p) + (8 + 4 * (ds.nlist + 1)) + 3 * 8;
    const size_t per_vector = 4 + 12 + p / 8, raw = fixed + ds.n * per_vector;
    std::ifstream a(pa, std::ios::binary), b(pb, std::ios::binary);
    a.seekg(0, std::ios::end);
    b.seekg(0, std::ios::end);
    const size_t size_a = static_cast<size_t>(a.tellg()), size_b = static_cast<size_t>(b.tellg());
    a.seekg(0);
    b.seekg(0);
    size_t differ = 0;
    std::vector<char> x(1 << 20), y(1 << 20);
    char flag_a = 0, flag_b = 0;
    for (size_t pos = 0; pos < raw; pos += x.size()) {
        const size_t m = std::min(x.size(), raw - pos);
        a.read(x.data(), static_cast<std::streamsize>(m));
        b.read(y.data(), static_cast<std::streamsize>(m));
        if (pos == 0) {
            flag_a = x[flag];
            flag_b = y[flag];
            x[flag] = y[flag] = 0;
        }
        for (size_t i = 0; i < m; ++i) differ += x[i] != y[i];
    }
    uint64_t raw_a = 0, raw_b = 1;
    a.read(reinterpret_cast<char*>(&raw_a), 8);
    b.read(reinterpret_cast<char*>(&raw_b), 8);
    const bool ok = a.good() && b.good() && differ == 0 && flag_a == 0 && flag_b == 2 && raw_a == ds.n * ds.d && raw_b == 0 &&
                    size_a == raw + 8 + 4 * ds.n * ds.d && size_b == raw + 8;
    check(ok, "T1 " + what + ": the arm's index file equals that of E8Q's own index without its raw vectors (" + std::to_string(raw) +
                  " bytes compared, " + std::to_string(differ) + " differ)");
    check(e8qarm_code_bytes(arm) + e8qarm_factor_bytes(arm) + e8qarm_id_bytes(arm) == per_vector,
          "T1 " + what + ": " + std::to_string(per_vector) + " bytes per vector, as in the file");
    std::remove(pa.c_str());
    std::remove(pb.c_str());
}

void t2_same_results(const bench::Dataset& ds, const e8q::IVFIndex& own, const E8qArmHandle* arm, const std::string& what,
                     const std::vector<size_t>& nprobes) {
    size_t differ = 0, compared = 0;
    for (size_t k : {1UL, 10UL, 100UL})
        for (size_t nprobe : nprobes) {
            std::vector<uint32_t> ia(k), ib(k);
            std::vector<float> da(k), db(k);
            for (size_t q = 0; q < ds.nq; ++q) {
                own.search_estimate_only(ds.queries.data() + q * ds.d, k, nprobe, ia.data(), da.data());
                e8qarm_search(arm, ds.queries.data() + q * ds.d, k, nprobe, ib.data(), db.data());
                differ += ia != ib || std::memcmp(da.data(), db.data(), k * sizeof(float)) != 0;
                ++compared;
            }
        }
    check(differ == 0, "T2 " + what + ": ids and distances of E8Q's own index in " + std::to_string(compared - differ) + " of " +
                           std::to_string(compared) + " searches");
}

double dot(const std::vector<float>& a, const std::vector<float>& b) {
    double s = 0;
    for (size_t i = 0; i < a.size(); ++i) s += static_cast<double>(a[i]) * b[i];
    return s;
}

void t3_estimates(const bench::Dataset& ds, const E8qArmHandle* arm, size_t entries) {
    const e8q::Rotation rot = e8q::Rotation::fht_kac(ds.d);
    const size_t p = rot.padded_dimension();
    std::vector<std::vector<float>> dir(ds.n), centre(ds.nlist, std::vector<float>(p));
    std::vector<double> norm2(ds.n), ur(ds.n);
    double sim = 0;
    std::vector<float> r(p);
    for (size_t c = 0; c < ds.nlist; ++c) rot.apply(ds.centroids.data() + c * ds.d, centre[c].data());
    for (size_t i = 0; i < ds.n; ++i) {
        const size_t c = ds.labels[i];
        const e8q::Quantizer quantizer(ds.d, entries, ds.centroids.data() + c * ds.d, rot);
        const e8q::EncodedVector v = quantizer.encode(ds.base.data() + i * ds.d);
        dir[i] = quantizer.decode_direction(v.codes.data(), v.codes.size());
        rot.apply(ds.base.data() + i * ds.d, r.data());
        for (size_t j = 0; j < p; ++j) r[j] -= centre[c][j];
        norm2[i] = dot(r, r);
        ur[i] = dot(dir[i], r);
        sim += ur[i] / std::sqrt(norm2[i]) / static_cast<double>(ds.n);
    }
    const size_t k = 10;
    size_t common = 0;
    double worst = 0, sum2 = 0;   // deviation from the double-precision estimate / its predicted standard deviation
    std::vector<uint32_t> ids(k);
    std::vector<float> dist(k), q(p), qr(p);
    for (size_t t = 0; t < ds.nq; ++t) {
        rot.apply_query(ds.queries.data() + t * ds.d, q.data());
        double entry = 0;   // largest table entry, (+-q_i +- q_j) / sqrt(2) with i, j in one block
        for (size_t b = 0; b < p; b += 8) {
            float top[8];
            for (size_t j = 0; j < 8; ++j) top[j] = std::abs(q[b + j]);
            std::partial_sort(top, top + 2, top + 8, std::greater<float>());
            entry = std::max(entry, (static_cast<double>(top[0]) + top[1]) / std::sqrt(2.0));
        }
        const double rounding = entry / 63 * std::sqrt(2 * static_cast<double>(p / 8) / 12);   // of one sum of 2 p / 8 entries
        std::vector<std::pair<double, uint32_t>> ref(ds.n);
        for (size_t i = 0; i < ds.n; ++i) {
            const auto& c = centre[ds.labels[i]];
            for (size_t j = 0; j < p; ++j) qr[j] = q[j] - c[j];
            ref[i] = {norm2[i] + dot(qr, qr) - 2 * norm2[i] * dot(dir[i], qr) / ur[i], static_cast<uint32_t>(i)};
        }
        e8qarm_search(arm, ds.queries.data() + t * ds.d, k, ds.nlist, ids.data(), dist.data());
        for (size_t i = 0; i < k; ++i) {
            const uint32_t v = ids[i];
            // the sums use the words themselves, whose concatenation has the length sqrt(2 p / 8); u is the unit vector
            const double sd = 2 * norm2[v] / (ur[v] * std::sqrt(2 * static_cast<double>(p / 8))) * rounding;
            const double e = std::abs(dist[i] - ref[v].first) / sd;
            worst = std::max(worst, e);
            sum2 += e * e / static_cast<double>(k * ds.nq);
        }
        std::partial_sort(ref.begin(), ref.begin() + static_cast<std::ptrdiff_t>(k), ref.end());
        for (size_t i = 0; i < k; ++i)
            common += std::any_of(ids.begin(), ids.end(), [&](uint32_t v) { return v == ref[i].second; });
    }
    char text[256];
    std::snprintf(text, sizeof text, "T3 d=%zu, %zu entries: deviation from the double-precision estimates %.2f (rms) and %.1f (largest) of the "
                  "predicted rounding error, %.1f%% of the top 10 in common", ds.d, entries, std::sqrt(sum2), worst,
                  100.0 * static_cast<double>(common) / static_cast<double>(k * ds.nq));
    check(std::sqrt(sum2) > 0.8 && std::sqrt(sum2) < 1.15 && worst < 4.5 && common > 95 * k * ds.nq / 100, text);
    std::snprintf(text, sizeof text, "T3 d=%zu: mean similarity <u,r>/|r| of the codes %.4f (E8Q's paper: 0.8225; sign code: 0.798)", ds.d, sim);
    check(std::abs(sim - 0.8225) < 0.002, text);
}

void t4_partition(const bench::Dataset& ds, const E8qArmHandle* arm) {
    bool inside = true, filled = true;
    const size_t k = 100;
    std::vector<uint32_t> ids(k);
    std::vector<size_t> size(ds.nlist);
    for (uint32_t c : ds.labels) ++size[c];
    for (size_t nprobe : {1UL, 2UL, 5UL})
        for (size_t q = 0; q < ds.nq; ++q) {
            const float* query = ds.queries.data() + q * ds.d;
            std::vector<std::pair<double, size_t>> cd(ds.nlist);
            for (size_t c = 0; c < ds.nlist; ++c) cd[c] = {bench::exact_sq_dist(query, ds.centroids.data() + c * ds.d, ds.d), c};
            std::sort(cd.begin(), cd.end());
            size_t members = 0;
            for (size_t i = 0; i < nprobe; ++i) members += size[cd[i].second];
            e8qarm_search(arm, query, k, nprobe, ids.data(), nullptr);
            size_t got = 0;
            for (uint32_t v : ids) {
                if (v == kEmpty) continue;
                ++got;
                bool in = false;
                for (size_t i = 0; i < nprobe; ++i) in |= v < ds.n && ds.labels[v] == cd[i].second;
                inside &= in;
            }
            filled &= got == std::min(k, members);
        }
    check(inside, "T4 every result lies in the lists of the nprobe nearest centroids, by the given labels");
    check(filled, "T4 min(k, vectors in these lists) results, the other slots 0xFFFFFFFF");
}

void t5_threads(const bench::Dataset& ds, const E8qArmHandle* arm) {
    const size_t k = 10, nprobe = 7, T = 16;
    auto run = [&](std::vector<uint32_t>& out) {
        out.resize(ds.nq * k);
        for (size_t q = 0; q < ds.nq; ++q) e8qarm_search(arm, ds.queries.data() + q * ds.d, k, nprobe, out.data() + q * k, nullptr);
    };
    std::vector<uint32_t> one;
    run(one);
    std::vector<std::vector<uint32_t>> out(T);
    std::vector<std::thread> pool;
    for (size_t t = 0; t < T; ++t)
        pool.emplace_back([&, t] {
            for (int rep = 0; rep < 20; ++rep) run(out[t]);
        });
    for (auto& t : pool) t.join();
    bool same = true;
    for (const auto& o : out) same &= o == one;
    check(same, "T5 16 threads on one index return the results of one thread");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        for (int i = 1; i < argc; ++i) {   // a data set
            const bench::Dataset ds = bench::load_dataset(argv[i], 50);
            std::printf("%s: n=%zu d=%zu nlist=%zu\n", ds.name.c_str(), ds.n, ds.d, ds.nlist);
            const e8q::IVFIndex own = own_index(ds, 8, 16);
            const Handle arm(ds, 8, 16);
            t1_same_index(ds, own, arm.h, ds.name);
            t2_same_results(ds, own, arm.h, ds.name, {1, 16, 128});
        }
        if (argc == 1) {
            uint32_t seed = 1;
            for (size_t d : {96UL, 256UL, 960UL, 1024UL, 1536UL}) {
                const bench::Dataset ds = synthetic(d, 40, seed++);
                for (size_t entries : {16UL, 32UL, 64UL}) {
                    const std::string what = "d=" + std::to_string(d) + ", 8 bits, " + std::to_string(entries) + " entries";
                    const e8q::IVFIndex own = own_index(ds, 8, entries);
                    const Handle arm(ds, 8, entries);
                    if (entries == 16) std::printf("d=%zu: %zu vectors, kernel \"%s\"\n", d, ds.n, e8qarm_backend(arm.h));
                    t1_same_index(ds, own, arm.h, what);
                    t2_same_results(ds, own, arm.h, what, {1, 7, 40});
                    if (entries == 16 || d == 256) t3_estimates(ds, arm.h, entries);
                    if (entries == 16) {
                        t4_partition(ds, arm.h);
                        t5_threads(ds, arm.h);
                    }
                }
            }
            const bench::Dataset ds = synthetic(256, 40, seed);
            for (unsigned bits : {4U, 5U, 6U, 7U}) {
                const Handle arm(ds, bits, 0);
                t2_same_results(ds, own_index(ds, bits, 0), arm.h, "d=256, " + std::to_string(bits) + " bits, kernel \"" + e8qarm_backend(arm.h) + "\"",
                                {1, 7, 40});
                check(e8qarm_code_bytes(arm.h) == 256 / 8 * bits / 8, "T1 " + std::to_string(bits) + " bits: " + std::to_string(e8qarm_code_bytes(arm.h)) + " bytes of code");
            }
        }
    } catch (const std::exception& e) {
        check(false, std::string("exception: ") + e.what());
    }
    std::printf("%s (%d failure%s)\n", failures ? "TESTS FAILED" : "ALL TESTS PASSED", failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
