// Correctness tests of the method's building blocks on small synthetic data (a few seconds, no dataset needed).
//   1  block packing + RaBitQ-Library's FastScan kernel = scalar sum of table entries
//   2  inline FastScan kernels = the library's kernels, bit for bit; weighted L-plane kernel = weighted sum of L library calls
//   3  one segment, no PCA: EraIndex returns the neighbors of RaBitQ-Library's own IVF index (1, 2, 3 and 5 bits)
//   4  fp16 first-pass factors: 6 bytes less per vector and coded segment, same neighbors, never fewer refinements
//   5  tail sketch, all three codes: with a slack that never prunes the results are identical; with z = 1.9 they agree up to
//      the confidence of the bound; the sketch never causes more refinements
//   6  building through the spill file gives the same neighbors as building in memory
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "../methods/era/era_index.hpp"
#include "rabitqlib/fastscan/fastscan.hpp"
#include "rabitqlib/fastscan/highacc_fastscan.hpp"
#include "rabitqlib/index/ivf/ivf.hpp"

namespace {

int failures = 0;
template <typename... T>
void check(bool ok, const char* format, T... args) {
    std::printf("  [%s] ", ok ? " ok " : "FAIL");
    std::printf(format, args...);
    std::printf("\n");
    if (!ok) ++failures;
}
using ull = unsigned long long;

// Gaussian clusters; every vector is labeled with its nearest centroid
struct Data {
    size_t D, N, nlist;
    std::vector<float> x, centroids;
    std::vector<uint32_t> labels;
    std::mt19937 rng;
    std::normal_distribution<float> nd;
    Data(size_t D_, size_t N_, size_t nlist_, unsigned seed, float spread, const std::function<float(size_t)>& sigma)
        : D(D_), N(N_), nlist(nlist_), x(N_ * D_), centroids(nlist_ * D_), labels(N_), rng(seed) {
        for (auto& v : centroids) v = spread * nd(rng);
        for (size_t i = 0; i < N; ++i) {
            const size_t c = rng() % nlist;
            for (size_t j = 0; j < D; ++j) x[i * D + j] = centroids[c * D + j] + nd(rng) * sigma(j);
            float best = 1e30F;
            for (size_t c2 = 0; c2 < nlist; ++c2) {
                const float d = rabitqlib::euclidean_sqr(x.data() + i * D, centroids.data() + c2 * D, D);
                if (d < best) {
                    best = d;
                    labels[i] = static_cast<uint32_t>(c2);
                }
            }
        }
    }
    std::vector<float> query() {   // a data point with noise
        std::vector<float> q(D);
        const size_t i = rng() % N;
        for (size_t j = 0; j < D; ++j) q[j] = x[i * D + j] + 0.5F * nd(rng);
        return q;
    }
    std::unique_ptr<era::EraIndex> build(const era::EraOptions& opt, const std::string& plan, uint32_t seed) const {
        auto idx = std::make_unique<era::EraIndex>(D, nlist, opt);
        std::vector<float> A(D * D, 0.0F), mean(D, 0.0F);
        for (size_t i = 0; i < D; ++i) A[i * D + i] = 1.0F;
        idx->set_pca(A, mean);
        idx->build(x.data(), N, centroids.data(), labels.data(), plan, seed, 1);
        return idx;
    }
};

void test_packing() {
    std::mt19937 rng(1);
    for (size_t groups : {32UL, 240UL, 960UL}) {
        std::vector<uint8_t> nib(32 * groups), lut(groups * 16), codes(groups * 16);
        for (auto& v : nib) v = rng() & 15U;
        for (auto& v : lut) v = rng() & 255U;
        era::pack_nibbles(nib.data(), groups, codes.data());
        int32_t acc[32];
        rabitqlib::fastscan::accumulate(codes.data(), lut.data(), acc, 4 * groups);
        bool ok = true;
        for (size_t v = 0; v < 32; ++v) {
            int64_t want = 0;
            for (size_t g = 0; g < groups; ++g) want += lut[g * 16 + nib[v * groups + g]];
            ok &= want == acc[v];
        }
        check(ok, "1  packing and the library's FastScan kernel, %zu lookups", groups);
    }
}

void test_kernels() {
    using Bytes = std::vector<uint8_t, rabitqlib::memory::AlignedAllocator<uint8_t, 64>>;
    std::mt19937 rng(2);
    for (size_t dim : {64UL, 96UL, 128UL, 192UL, 448UL, 960UL}) {
        std::vector<float> q(dim);
        std::normal_distribution<float> nd;
        for (auto& v : q) v = nd(rng);
        const size_t plane = 4 * dim;
        Bytes codes(6 * plane);
        for (auto& v : codes) v = static_cast<uint8_t>(rng() & 255U);
        bool one = true, weighted = true;
        for (bool wide : {false, true}) {
            rabitqlib::Lut<float> table(q.data(), dim, wide);   // real tables, so that their value range is the real one
            Bytes lut(table.lut(), table.lut() + (wide ? 8 : 4) * dim);
            int32_t want[6][32];
            for (size_t p = 0; p < 6; ++p) {
                if (wide) rabitqlib::fastscan::accumulate_hacc(codes.data() + p * plane, lut.data(), want[p], dim);
                else rabitqlib::fastscan::accumulate(codes.data() + p * plane, lut.data(), want[p], dim);
            }
            alignas(64) int32_t got[32];
            __m512i r0, r1;
            auto store = [&]() {
                _mm512_store_si512(got, r0);
                _mm512_store_si512(got + 16, r1);
            };
            era::fs::scan_plane(wide, codes.data(), lut.data(), dim, r0, r1);
            store();
            for (int v = 0; v < 32; ++v) one &= got[v] == want[0][v];
            for (int L = 2; L <= 6; ++L) {
                era::fs::scan_planes(L, wide, codes.data(), plane, lut.data(), dim, r0, r1);
                store();
                for (int v = 0; v < 32; ++v) {
                    int64_t sum = 0;
                    for (int p = 0; p < L; ++p) sum += (int64_t{1} << (L - 1 - p)) * want[p][v];
                    weighted &= got[v] == sum;
                }
            }
        }
        check(one, "2  inline kernels = library kernels (uint8 and uint16 tables), dim %zu", dim);
        check(weighted, "2  weighted kernels for L = 2..6 planes = weighted sums of library calls, dim %zu", dim);
    }
}

void test_one_segment_is_rabitq() {
    Data data(96, 4000, 16, 5, 3.0F, [](size_t) { return 1.0F; });
    const uint32_t seed = 11;
    const size_t k = 10;
    for (size_t bits : {1UL, 2UL, 3UL, 5UL}) {
        rabitqlib::ivf::IVF lib(data.D, data.nlist, bits, rabitqlib::METRIC_L2, seed, rabitqlib::RotatorType::FhtKacRotator,
                                rabitqlib::ivf::InitializerType::Flat);
        lib.set_centroids(data.centroids.data(), 1);
        lib.add(data.x.data(), data.N, data.labels.data(), false, 1);
        era::EraOptions opt;
        opt.filter = era::Filter::kBase;
        const auto idx = data.build(opt, "96x" + std::to_string(bits), seed);
        size_t same = 0, total = 0;
        for (int t = 0; t < 100; ++t) {
            const auto q = data.query();
            std::vector<rabitqlib::PID> a(k), b(k);
            lib.search(q.data(), k, 4, a.data());
            idx->search(q.data(), k, 4, b.data(), nullptr);
            for (size_t i = 0; i < k; ++i) same += a[i] == b[i];
            total += k;
        }
        check(same >= total * 99 / 100, "3  one %zu-bit segment: %zu / %zu result slots identical to RaBitQ-Library", bits, same, total);
    }
}

void test_half_factors() {
    Data data(128, 6000, 16, 12, 2.0F, [](size_t j) { return j < 64 ? 1.5F : 0.6F; });
    const size_t k = 10;
    struct Case {
        const char* name;
        era::Filter filter;
        int planes;
        const char* plan;
        size_t segments;
    };
    for (const Case& cs : {Case{"one segment, base filter", era::Filter::kBase, 1, "128x5", 1},
                           Case{"two segments, 3 lead planes", era::Filter::kPrefix, 3, "64x6-64x3", 2}}) {
        era::EraOptions opt;
        opt.filter = cs.filter;
        opt.lead_planes = cs.planes;
        const auto fp32 = data.build(opt, cs.plan, 7);
        opt.half_factors = true;
        const auto fp16 = data.build(opt, cs.plan, 7);
        const double saved = fp32->bytes_per_vector() - fp16->bytes_per_vector();
        size_t same = 0, total = 0;
        era::SearchCounters c32, c16;
        for (int t = 0; t < 100; ++t) {
            const auto q = data.query();
            std::vector<rabitqlib::PID> a(k), b(k);
            fp32->search(q.data(), k, 4, a.data(), &c32);
            fp16->search(q.data(), k, 4, b.data(), &c16);
            for (size_t i = 0; i < k; ++i) same += a[i] == b[i];
            total += k;
        }
        check(std::abs(saved - 6.0 * static_cast<double>(cs.segments)) < 0.01, "4  fp16 factors, %s: %.1f bytes per vector saved", cs.name, saved);
        check(same >= total * 995 / 1000, "4  fp16 factors, %s: %zu / %zu result slots identical", cs.name, same, total);
        check(c16.refined >= c32.refined, "4  fp16 factors, %s: %llu refinements, %llu with fp32 factors", cs.name, static_cast<ull>(c16.refined),
              static_cast<ull>(c32.refined));
    }
}

void test_sketch() {
    Data data(320, 8000, 16, 13, 2.0F, [](size_t j) { return j < 64 ? 1.5F : j < 192 ? 0.6F : 0.35F; });
    const size_t k = 10;
    struct Case {
        const char* name;
        era::Filter filter;
        int planes;
        const char* plan;
        bool half;
    };
    const char* code[] = {"sign", "cross-polytope", "simplex"};
    ull refined[3] = {0, 0, 0};
    for (const Case& cs : {Case{"1 lead plane, two tail segments", era::Filter::kPooled, 1, "64x6-128x4-128x2", false},
                           Case{"3 lead planes, two tail segments, fp16", era::Filter::kPrefix, 3, "64x6-128x4-128x2", true},
                           Case{"3 lead planes, one tail segment, fp16", era::Filter::kPrefix, 3, "64x6-256x3", true}})
        for (int kind = 0; kind < 3; ++kind) {
            era::EraOptions opt;
            opt.filter = cs.filter;
            opt.lead_planes = cs.planes;
            opt.half_factors = cs.half;
            opt.sketch_kind = kind;
            const auto none = data.build(opt, cs.plan, 7);
            opt.sketch_bits = 64;
            opt.sketch_z = 1.9;
            const auto sketch = data.build(opt, cs.plan, 7);
            opt.sketch_z = 1e6;
            const auto open = data.build(opt, cs.plan, 7);
            size_t common = 0, same = 0, total = 0;
            era::SearchCounters c0, c1, c2;
            for (int t = 0; t < 200; ++t) {
                const auto q = data.query();
                std::vector<rabitqlib::PID> a(k), b(k), c(k);
                none->search(q.data(), k, 6, a.data(), &c0);
                sketch->search(q.data(), k, 6, b.data(), &c1);
                open->search(q.data(), k, 6, c.data(), &c2);
                for (size_t i = 0; i < k; ++i) {
                    common += std::find(a.begin(), a.end(), b[i]) != a.end();
                    same += a[i] == c[i];
                }
                total += k;
            }
            check(same == total, "5  %s sketch, %s: %zu / %zu result slots identical when it never prunes", code[kind], cs.name, same, total);
            // the neighbors beyond the first are near ties on this synthetic data, so a 97% bound loses up to about 1%
            check(common >= total * 985 / 1000, "5  %s sketch, %s: %zu / %zu results in common at z = 1.9", code[kind], cs.name, common, total);
            check(c1.refined <= c0.refined, "5  %s sketch, %s: %llu refinements, %llu without", code[kind], cs.name, static_cast<ull>(c1.refined),
                  static_cast<ull>(c0.refined));
            refined[kind] += c1.refined;
        }
    check(refined[1] <= refined[0] * 102 / 100 && refined[2] <= refined[0] * 102 / 100,
          "5  refinements at equal sketch bytes: sign %llu, cross-polytope %llu, simplex %llu", refined[0], refined[1], refined[2]);
}

void test_spill() {
    Data data(192, 5000, 16, 21, 2.0F, [](size_t j) { return j < 64 ? 1.5F : 0.5F; });
    const size_t k = 10;
    era::EraOptions opt;
    opt.sketch_bits = 32;
    const auto memory = data.build(opt, "64x6-128x3", 7);
    setenv("ERA_SPILL_FORCE", "1", 1);
    const auto spill = data.build(opt, "64x6-128x3", 7);
    unsetenv("ERA_SPILL_FORCE");
    size_t same = 0, total = 0;
    for (int t = 0; t < 100; ++t) {
        const auto q = data.query();
        std::vector<rabitqlib::PID> a(k), b(k);
        memory->search(q.data(), k, 4, a.data(), nullptr);
        spill->search(q.data(), k, 4, b.data(), nullptr);
        for (size_t i = 0; i < k; ++i) same += a[i] == b[i];
        total += k;
    }
    check(same >= total * 995 / 1000, "6  build through a spill file: %zu / %zu result slots identical", same, total);
}

}  // namespace

int main() {
    try {
        test_packing();
        test_kernels();
        test_one_segment_is_rabitq();
        test_half_factors();
        test_sketch();
        test_spill();
    } catch (const std::exception& e) {
        std::printf("  [FAIL] exception: %s\n", e.what());
        ++failures;
    }
    std::printf("%s (%d failure%s)\n", failures ? "TESTS FAILED" : "ALL TESTS PASSED", failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
