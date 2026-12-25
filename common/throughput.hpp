// Multi-threaded throughput with the interleaved protocol: for every nprobe the arms take turns; in each turn T
// threads (each pinned to its own CPU) answer the query set together, query q going to thread q mod T, or with --batch B
// a contiguous slice to each thread, in batches of B; QPS is nq / wall time, median over rounds.  Same CSV columns as
// run_interleaved, protocol "interleaved-mt<T>" or "interleaved-mt<T>-batch<B>".
#pragma once
#include <immintrin.h>

#include <atomic>
#include <thread>

#include "sweep.hpp"

namespace bench {

inline void run_throughput(const Dataset& ds, size_t k, const std::vector<size_t>& nprobes, size_t repeats,
                           const std::vector<Arm>& arms, const std::string& out_dir, const std::vector<int>& cpus,
                           const std::string& placement = "", size_t batch = 0) {
    const size_t A = arms.size(), T = cpus.size();
    std::vector<std::vector<uint32_t>> ids(A, std::vector<uint32_t>(ds.nq * k));
    // persistent pinned workers; a job is (arm, nprobe); the main thread times one job from release to the last finish
    std::atomic<size_t> gen{0}, done{0};
    std::atomic<bool> quit{false};
    size_t job_arm = 0, job_nprobe = 1;
    std::vector<SearchStats> wstats(T);
    std::vector<std::thread> pool;
    for (size_t t = 0; t < T; ++t) {
        pool.emplace_back([&, t] {
            pin_to_cpu(cpus[t]);
            size_t seen = 0;
            while (true) {
                size_t g;
                while ((g = gen.load(std::memory_order_acquire)) == seen) {
                    if (quit.load(std::memory_order_acquire)) return;
                    _mm_pause();
                }
                seen = g;
                SearchStats st;
                if (batch > 1) {   // a contiguous slice per thread, answered in batches
                    answer_range(arms[job_arm], ds, t * ds.nq / T, (t + 1) * ds.nq / T, batch, k, job_nprobe, ids[job_arm].data(), st);
                } else {
                    for (size_t q = t; q < ds.nq; q += T)
                        arms[job_arm].search(ds.queries.data() + q * ds.d, k, job_nprobe, ids[job_arm].data() + q * k, st);
                }
                wstats[t] = st;
                done.fetch_add(1, std::memory_order_acq_rel);
            }
        });
    }
    auto run_job = [&](size_t a, size_t nprobe) {
        job_arm = a;
        job_nprobe = nprobe;
        done.store(0, std::memory_order_release);
        const auto t0 = Clock::now();
        gen.fetch_add(1, std::memory_order_acq_rel);
        while (done.load(std::memory_order_acquire) < T) _mm_pause();
        SearchStats sum;
        for (const auto& s : wstats) {
            sum.scanned += s.scanned;
            sum.exact += s.exact;
            sum.available = s.available;
        }
        return std::make_pair(seconds_since(t0), sum);
    };
    for (size_t nprobe : nprobes) {
        if (nprobe > ds.nlist) continue;
        std::vector<std::vector<double>> times(A);
        std::vector<SearchStats> stats(A);
        for (size_t a = 0; a < A; ++a) run_job(a, nprobe);   // warm-up
        for (size_t r = 0; r < repeats; ++r)
            for (size_t j = 0; j < A; ++j) {
                const size_t a = (j + r) % A;
                auto [t, st] = run_job(a, nprobe);
                times[a].push_back(t);
                stats[a] = st;
            }
        std::printf("  nprobe %5zu", nprobe);
        for (size_t a = 0; a < A; ++a) {
            const double t = median(times[a]);
            const double rec = recall_at_k(ids[a], ds, k);
            Columns row = arms[a].fixed;
            row.emplace_back("nprobe", fmt(nprobe));
            row.emplace_back("k", fmt(k));
            row.emplace_back("recall", fmt(rec));
            row.emplace_back("qps", fmt(static_cast<double>(ds.nq) / t));
            row.emplace_back("latency_ms", fmt(1e3 * t * static_cast<double>(T) / static_cast<double>(ds.nq)));
            row.emplace_back("time_min_s", fmt(*std::min_element(times[a].begin(), times[a].end())));
            row.emplace_back("time_max_s", fmt(*std::max_element(times[a].begin(), times[a].end())));
            row.emplace_back("scanned_per_query", stats[a].available ? fmt(static_cast<double>(stats[a].scanned) / ds.nq) : "NA");
            row.emplace_back("exact_per_query", stats[a].available ? fmt(static_cast<double>(stats[a].exact) / ds.nq) : "NA");
            row.emplace_back("repeats", fmt(repeats));
            row.emplace_back("protocol", "interleaved-mt" + std::to_string(T) + (batch > 1 ? "-batch" + std::to_string(batch) : ""));
            row.emplace_back("memory_numa", placement.empty() ? "NA" : placement);
            CsvWriter(out_dir + "/" + arms[a].tag + ".csv").write(row);
            std::printf(" | %s %.4f %.0f", arms[a].tag.c_str(), rec, static_cast<double>(ds.nq) / t);
        }
        std::printf("\n");
        std::fflush(stdout);
    }
    quit.store(true, std::memory_order_release);
    for (auto& th : pool) th.join();
}

}  // namespace bench
