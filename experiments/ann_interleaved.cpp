// Head-to-head timing of several ANN methods ("arms") in ONE process with the interleaved protocol of common/sweep.hpp:
// every arm is built, then for every nprobe the arms take turns, one timed pass over all queries each per round, the order
// rotating from round to round; QPS is the median over the rounds.  One CSV file per arm in --out-dir (created if needed).
//
//   --data DIR            dataset directory (base, query, gt, centroids, labels; docs/DATASETS.md)
//   --nq N --q-begin Q    queries Q .. Q+N-1 (tuning on one part of the queries, reporting on the other)
//   --nprobe a,b,c        clusters probed;  --k K, or --ks 10,100 with "{k}" in --out-dir
//   --repeats R           timed rounds (the paper: 3);  --build-threads T;  --seed S (default 42)
//   --reverse-build 1     build the arms from last to first;  --saq-m x: multiplier of the saq arms without m<x> (default 4)
//   one query thread:     --search-cpu C  --mem-node N          (pinned; memory bound to NUMA node N)
//   many query threads:   --search-cpus c1,c2,...  [--batch B]  (one pinned thread per CPU)
//   --base-node N         NUMA node of the raw vectors, which are read only while the indexes are built
//   --placement-trials N  build every arm N times and keep the instance with the lowest latency at --placement-nprobe
//   --arms tag=<arm>,...  with <arm> one of
//     era:<plan>:<L>:<M>[:<flags>]     ERA with L lead planes and an M-bit sketch   } --seg-pca-prefix;
//     base:<plan>[:<flags>]            the base variant                             } all spellings and flags:
//     seg2x:<flags>:<plan>[...]        long form, used by the arm files in logs/    } methods/era/era_arm.hpp
//     lib:<bits>                       RaBitQ-Library, its own IVF index and search
//     saq:<B>[:caq][:m<x>][:nopca]     SAQ's official code (--saq-dir, --saq-name); caq: its index without segmentation;
//                                      m<x>: its pruning parameter searcher_vars_bound_m (default 4); nopca: query PCA untimed
//     e8q:<b>[:e<16|32|64>]            E8Q's official code with b = 4..8 bits per 8 dimensions, ranked by its estimated distances;
//                                      e: entries of its lookup tables at 8 bits (default 16)
//     faiss_pqfs:<B> | faiss_opqfs:<B> Faiss IVF-PQ FastScan, without or with an OPQ rotation, 4-bit sub-quantizers
//     lvq:<4|8>                        LVQ on IVF residuals
#include <malloc.h>
#include <sched.h>
#include <stdlib.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <new>
#include <thread>
#include <sstream>
#include <string>
#include <vector>

#include "../common/common.hpp"
#include "../common/sweep.hpp"
#include "../common/throughput.hpp"
#include "../methods/baselines/lvq_arm.hpp"
#ifdef BENCH_WITH_E8Q
#include "../methods/e8q/e8q_arm_bench.hpp"
#endif
#include "../methods/era/era_arm.hpp"
#ifdef BENCH_WITH_FAISS
#include "../methods/baselines/faiss_arms.hpp"
#endif
#include "../methods/rabitqlib/rabitqlib_arm.hpp"
#ifdef BENCH_WITH_SAQ
#include "../methods/saq/saq_arm_bench.hpp"
#endif

// Every C++ allocation of 256 bytes or more in this process is 64-byte aligned, for every method alike (the
// replacement also serves the shared libraries of SAQ and E8Q).  Without it the 16 MB routing tables kept in
// std::vector<float> (RaBitQ-Library's FlatInitializer, used by several arms) start at whatever 16-byte offset the
// allocator returns, which depends on the history of the heap (glibc's dynamic mmap threshold): each 64-byte load
// then straddles two cache lines, and identical code differed by up to 15% in fixed per-query cost between
// instances.
void* operator new(std::size_t n) {
    if (n >= 256) {
        void* p = nullptr;
        if (posix_memalign(&p, 64, n) == 0) return p;
        throw std::bad_alloc();
    }
    if (void* p = std::malloc(n != 0 ? n : 1)) return p;
    throw std::bad_alloc();
}
void* operator new[](std::size_t n) { return ::operator new(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

// resident and huge-page-backed anonymous memory of this process, kB (from /proc/self/smaps_rollup)
static std::pair<double, double> rss_thp_kb() {
    FILE* f = std::fopen("/proc/self/smaps_rollup", "r");
    double rss = 0, thp = 0;
    if (f != nullptr) {
        char line[256];
        while (std::fgets(line, sizeof line, f) != nullptr) {
            double v = 0;
            if (std::sscanf(line, "Rss: %lf kB", &v) == 1) rss = v;
            if (std::sscanf(line, "AnonHugePages: %lf kB", &v) == 1) thp = v;
        }
        std::fclose(f);
    }
    return {rss, thp};
}

int main(int argc, char** argv) {
    try {
        bench::Args args(argc, argv);
        const std::string data_dir = args.str("data");
        const std::string out_dir = args.str("out-dir");
        // --ks 10,100: time every k in turn on the same built arms; --out-dir then contains "{k}", replaced by each k
        const std::vector<size_t> ks = args.list("ks", std::to_string(args.num("k", 10)));
        const size_t k = ks.front();   // (also the k of the placement probe)
        if (ks.size() > 1 && out_dir.find("{k}") == std::string::npos) throw std::invalid_argument("--ks needs {k} in --out-dir");
        auto out_dir_for = [&](size_t kk) {
            std::string d = out_dir;
            const size_t p = d.find("{k}");
            if (p != std::string::npos) d.replace(p, 3, std::to_string(kk));
            return d;
        };
        for (const size_t kk : ks) std::filesystem::create_directories(out_dir_for(kk));
        const size_t nq = args.num("nq", 1000);
        const size_t repeats = args.num("repeats", 5);
        const uint32_t seed = static_cast<uint32_t>(args.num("seed", 42));
        const size_t threads = args.num("build-threads", std::thread::hardware_concurrency());
        const int search_cpu = static_cast<int>(args.num("search-cpu", static_cast<size_t>(-1)));
        const auto nprobes = args.list("nprobe", "1,2,4,8,16,32,64,128");

        const int mem_node = static_cast<int>(args.num("mem-node", static_cast<size_t>(-1)));
        // --base-node B: the base vectors, which are only read while the indexes are built, live on NUMA node B, so
        // that a 10M-scale dataset (41 GB at 1024-d) does not take the memory of the node that holds the indexes.
        // Everything used while searching (queries, centroids, ground truth, every index) is allocated on --mem-node.
        const int base_node = static_cast<int>(args.num("base-node", static_cast<size_t>(-1)));
        if (base_node >= 0 && mem_node < 0) throw std::invalid_argument("--base-node needs --mem-node");
        bench::bind_memory_to_node(base_node >= 0 ? base_node : mem_node);   // before any allocation of data or indexes
        const size_t q_begin = args.num("q-begin", 0);   // held-out split: queries [q_begin, q_begin + nq)
        bench::Dataset ds = bench::load_dataset(data_dir, nq, q_begin);
        if (base_node >= 0) {
            bench::bind_memory_to_node(mem_node);
            std::vector<float>(ds.queries).swap(ds.queries);       // fresh copies, allocated on the search node
            std::vector<float>(ds.centroids).swap(ds.centroids);
            std::vector<uint32_t>(ds.gt).swap(ds.gt);
            std::vector<uint32_t>(ds.labels).swap(ds.labels);
            std::printf("[interleaved] base vectors on node %d, everything else on node %d\n", base_node, mem_node);
        }
        std::printf("[interleaved] %s: n=%zu d=%zu nlist=%zu nq=%zu (queries %zu..%zu) repeats=%zu search cpu=%d\n", ds.name.c_str(), ds.n,
                    ds.d, ds.nlist, ds.nq, ds.q_begin, ds.q_begin + ds.nq - 1, repeats, search_cpu);
        std::vector<bench::Arm> arms;
        std::stringstream ss(args.str("arms"));
        std::string spec;
        // one arm from its spec; with --placement-trials N every arm is built N times and the instance with the
        // lowest latency at --placement-nprobe is kept (the same for every method): routing tables of ~16 MB stay partly in the
        // last-level cache between consecutive queries, and how much of them stays depends on the physical pages
        // the instance received, which can shift the fixed per-query cost of identical code by over 15%
        auto build_arm = [&](const std::string& spec) -> bench::Arm {
            std::vector<bench::Arm> arms;
            const size_t eq = spec.find('=');
            if (eq == std::string::npos) throw std::invalid_argument("arm spec needs tag=...: " + spec);
            const std::string tag = spec.substr(0, eq);
            std::vector<std::string> f;
            std::stringstream fs(spec.substr(eq + 1));
            std::string part;
            while (std::getline(fs, part, ':')) f.push_back(part);
            if (f.size() == 2 && f[0] == "lib") {
                arms.push_back(bench::make_rabitqlib_arm(ds, tag, std::stoul(f[1]), seed, threads));
            } else if (!f.empty() && (f[0] == "era" || f[0] == "base" || f[0] == "seg2x")) {
                const auto era_spec = bench::parse_era_arm(f);
                arms.push_back(bench::make_era_arm(ds, tag, era_spec, era_spec.identity ? "" : args.str("seg-pca-prefix"), seed, threads));
            } else if (f.size() == 2 && f[0] == "lvq") {
                arms.push_back(bench::make_lvq_arm(ds, tag, std::stoul(f[1]), threads));
#ifdef BENCH_WITH_FAISS
            } else if (f.size() == 2 && f[0] == "faiss_pqfs") {
                arms.push_back(bench::make_faiss_pqfs_arm(ds, tag, std::stod(f[1]), threads, seed));
            } else if (f.size() == 2 && f[0] == "faiss_opqfs") {
                arms.push_back(bench::make_faiss_opqfs_arm(ds, tag, std::stod(f[1]), threads, seed));
#endif
#ifdef BENCH_WITH_SAQ
            } else if (f.size() >= 2 && f.size() <= 5 && f[0] == "saq") {   // saq:<B>[:nopca][:caq][:m<x>]
                bool pca_timed = true, caq = false;
                double m = std::stod(args.str("saq-m", "4"));   // SAQ's searcher_vars_bound_m (its default 4)
                for (size_t i = 2; i < f.size(); ++i) {
                    if (f[i] == "nopca") pca_timed = false;
                    else if (f[i] == "caq") caq = true;
                    else if (f[i].size() > 1 && f[i][0] == 'm') m = std::stod(f[i].substr(1));
                    else throw std::invalid_argument("saq option " + f[i]);
                }
                arms.push_back(bench::make_saq_arm(ds, tag, f[1], args.str("saq-dir"), args.str("saq-name"), pca_timed, m, caq));
#endif
#ifdef BENCH_WITH_E8Q
            } else if (f.size() >= 2 && f.size() <= 3 && f[0] == "e8q") {   // e8q:<b>[:e<16|32|64>]
                if (f[1].size() != 1 || f[1][0] < '4' || f[1][0] > '8') throw std::invalid_argument("e8q bits " + f[1]);
                size_t entries = 16;
                if (f.size() == 3) {
                    if (f[2] != "e16" && f[2] != "e32" && f[2] != "e64") throw std::invalid_argument("e8q option " + f[2]);
                    entries = std::stoul(f[2].substr(1));
                }
                arms.push_back(bench::make_e8q_arm(ds, tag, static_cast<unsigned>(f[1][0] - '0'), entries, threads));
#endif
            } else {
                throw std::invalid_argument("bad arm spec " + spec);
            }
            return arms.back();
        };
        const size_t trials = args.num("placement-trials", 1);
        const size_t probe_nprobe = args.num("placement-nprobe", 1);   // nprobe of the placement probe
        // throughput mode: one pinned query thread per CPU in --search-cpus; the placement probe then runs in the same
        // regime (all threads), because the instance luck there is the shared last-level cache under all threads
        const std::vector<size_t> probe_cpus =
            args.str("search-cpus", "none") == "none" ? std::vector<size_t>{} : args.list("search-cpus", "0");
        const size_t qbatch = args.num("batch", 0);   // throughput mode: queries per batch (0/1: one by one)
        auto probe_mt = [&](const bench::Arm& a) {
            const size_t T = probe_cpus.size();
            double best = 1e30;
            for (int r = 0; r < 4; ++r) {   // pass 0 warms up
                std::vector<std::thread> th;
                const auto t0 = std::chrono::steady_clock::now();
                for (size_t t = 0; t < T; ++t)
                    th.emplace_back([&, t] {
                        bench::pin_to_cpu(static_cast<int>(probe_cpus[t]));
                        std::vector<uint32_t> out(ds.nq * k);
                        bench::SearchStats st;
                        if (qbatch > 1) bench::answer_range(a, ds, t * ds.nq / T, (t + 1) * ds.nq / T, qbatch, k, probe_nprobe, out.data(), st);
                        else
                            for (size_t q = t; q < ds.nq; q += T) a.search(ds.queries.data() + q * ds.d, k, probe_nprobe, out.data() + q * k, st);
                    });
                for (auto& x : th) x.join();
                const double tt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (r > 0) best = std::min(best, tt);
            }
            return best / static_cast<double>(ds.nq);   // wall time per query (inverse throughput)
        };
        auto probe = [&](const bench::Arm& a) {
            if (probe_cpus.size() > 1) return probe_mt(a);
            cpu_set_t old;
            sched_getaffinity(0, sizeof(old), &old);
            bench::pin_to_cpu(search_cpu);
            std::vector<uint32_t> out(k);
            const size_t m = std::min<size_t>(ds.nq, 300);
            double best = 1e30;
            for (int r = 0; r < 4; ++r) {   // pass 0 warms up
                bench::SearchStats st;
                const auto t0 = std::chrono::steady_clock::now();
                for (size_t i = 0; i < m; ++i) a.search(ds.queries.data() + i * ds.d, k, probe_nprobe, out.data(), st);
                const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (r > 0) best = std::min(best, t);
            }
            sched_setaffinity(0, sizeof(old), &old);
            return best / static_cast<double>(m);
        };
        // build order: as listed, or reversed (--reverse-build 1; the arms are still timed and written in list order).
        // Later builds can find more fragmented memory (fewer huge pages), so the order is reported and can be swapped.
        std::vector<std::string> specs;
        while (std::getline(ss, spec, ',')) specs.push_back(spec);
        const bool reverse_build = args.num("reverse-build", 0) != 0;
        std::vector<size_t> order(specs.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = reverse_build ? order.size() - 1 - i : i;
        std::vector<bench::Arm> built(specs.size());
        for (size_t oi : order) {
            spec = specs[oi];
            const auto before = rss_thp_kb();
            bench::Arm best = build_arm(spec);
            malloc_trim(0);   // give the build's freed temporaries back to the OS (many arms share one NUMA node)
            if (trials > 1) {
                double tb = probe(best);
                std::printf("  [%s] placement trial 1: %.4f ms/query at nprobe=%zu\n", best.tag.c_str(), tb * 1e3, probe_nprobe);
                for (size_t t = 1; t < trials; ++t) {
                    {
                        bench::Arm c = build_arm(spec);
                        malloc_trim(0);
                        const double tc = probe(c);
                        std::printf("  [%s] placement trial %zu: %.4f ms/query at nprobe=%zu\n", c.tag.c_str(), t + 1, tc * 1e3, probe_nprobe);
                        if (tc < tb) {
                            best = std::move(c);
                            tb = tc;
                        }
                    }
                    malloc_trim(0);   // the discarded instance
                }
                std::printf("  [%s] kept the instance at %.4f ms/query\n", best.tag.c_str(), tb * 1e3);
                std::fflush(stdout);
            }
            const auto after = rss_thp_kb();
            const double drss = after.first - before.first, dthp = after.second - before.second;
            std::printf("  [%s] memory of this arm: %.0f MB resident, %.0f%% in huge pages\n", best.tag.c_str(), drss / 1024.0,
                        drss > 0 ? 100.0 * dthp / drss : 0.0);
            std::fflush(stdout);
            built[oi] = std::move(best);
        }
        for (auto& a : built) arms.push_back(std::move(a));
        for (const size_t kk : ks)
            for (const auto& a : arms) std::remove((out_dir_for(kk) + "/" + a.tag + ".csv").c_str());
        const std::string placement = bench::numa_usage();
        std::printf("  memory binding: %s; resident memory per NUMA node after building: %s\n",
                    mem_node < 0 ? "none" : ("node " + std::to_string(mem_node)).c_str(), placement.c_str());
        const std::vector<size_t>& search_cpus = probe_cpus;
        for (const size_t kk : ks) {
            if (ks.size() > 1) std::printf("[interleaved] k = %zu -> %s\n", kk, out_dir_for(kk).c_str());
            std::fflush(stdout);
            if (search_cpus.size() > 1) {
                std::vector<int> cpus(search_cpus.begin(), search_cpus.end());
                std::printf("  throughput mode: %zu query threads, batch %zu\n", cpus.size(), qbatch);
                bench::run_throughput(ds, kk, nprobes, repeats, arms, out_dir_for(kk), cpus, placement, qbatch);
            } else {
                bench::pin_to_cpu(search_cpu);
                bench::run_interleaved(ds, kk, nprobes, repeats, arms, out_dir_for(kk), placement);
            }
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
