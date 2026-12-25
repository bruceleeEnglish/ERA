// The query-timing protocol, one implementation for every method.
#pragma once

#include <sched.h>
#include <sys/syscall.h>
#include <unistd.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "common.hpp"

namespace bench {

// Pin the calling (query) thread to one CPU, so that no method is timed while migrating between cores.
inline void pin_to_cpu(int cpu) {
    if (cpu < 0) return;
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(cpu, &set);
    if (sched_setaffinity(0, sizeof(set), &set) != 0) throw std::runtime_error("sched_setaffinity failed for cpu " + std::to_string(cpu));
}

// Bind every later allocation of this process to one NUMA node (what `numactl --membind` does). Without it,
// a node whose free memory is taken by the page cache makes the kernel (zone_reclaim_mode = 0) place new pages
// on the other node, so arms built later in a process would be served from remote memory.
inline void bind_memory_to_node(int node) {
    if (node < 0) return;
    unsigned long mask = 1UL << node;
    constexpr int kMpolBind = 2;
    if (syscall(SYS_set_mempolicy, kMpolBind, &mask, sizeof(mask) * 8) != 0)
        throw std::runtime_error("set_mempolicy(MPOL_BIND) failed for node " + std::to_string(node));
}

// Resident memory of this process per NUMA node, from /proc/self/numa_maps (evidence for the placement).
inline std::string numa_usage() {
    std::ifstream in("/proc/self/numa_maps");
    std::string line;
    std::vector<double> gb(8, 0.0);
    while (std::getline(in, line)) {
        double page_kb = 4;
        const size_t p = line.find("kernelpagesize_kB=");
        if (p != std::string::npos) page_kb = std::stod(line.substr(p + 18));
        size_t pos = 0;
        while ((pos = line.find(" N", pos)) != std::string::npos) {
            const size_t eq = line.find('=', pos);
            if (eq == std::string::npos) break;
            const int node = std::stoi(line.substr(pos + 2, eq - pos - 2));
            const double pages = std::stod(line.substr(eq + 1));
            if (node >= 0 && node < 8) gb[node] += pages * page_kb / 1048576.0;
            pos = eq;
        }
    }
    std::string out;
    for (size_t n = 0; n < gb.size(); ++n)
        if (gb[n] > 0) out += (out.empty() ? "" : " ") + ("N" + std::to_string(n) + "=" + fmt(gb[n]) + "GB");
    return out.empty() ? "unknown" : out;
}

struct SearchStats {
    uint64_t scanned = 0;   // codes whose distance was estimated
    uint64_t exact = 0;     // vectors whose full code was read
    bool available = false; // false when the arm does not report counters
};

using SearchFn = std::function<void(const float* query, size_t k, size_t nprobe, uint32_t* ids, SearchStats& stats)>;
using Columns = std::vector<std::pair<std::string, std::string>>;

// Interleaved protocol: all methods ("arms") live in one process.  For every nprobe each arm gets one untimed warm-up
// pass, then `repeats` rounds in which every arm runs one timed pass over all queries, the order rotating from round to
// round.  QPS = nq / median(pass time).  Slow drifts (frequency, background load, cache state) hit every arm equally.

// optional: answer n consecutive queries (contiguous, ds.d floats each) at once, k results per query in order
using BatchFn = std::function<void(const float* queries, size_t n, size_t k, size_t nprobe, uint32_t* ids, SearchStats& stats)>;

struct Arm {
    std::string tag;          // output file stem
    SearchFn search;
    Columns fixed;            // method description columns
    BatchFn search_batch;     // empty: the harness calls search() per query
};

// queries [lo, hi) in batches of `batch` (search_batch when the arm has one, else one by one); batch <= 1: one by one
inline void answer_range(const Arm& a, const Dataset& ds, size_t lo, size_t hi, size_t batch, size_t k, size_t nprobe, uint32_t* ids,
                         SearchStats& st) {
    if (batch > 1 && a.search_batch) {
        for (size_t q = lo; q < hi; q += batch) {
            const size_t n = std::min(batch, hi - q);
            a.search_batch(ds.queries.data() + q * ds.d, n, k, nprobe, ids + q * k, st);
        }
    } else {
        for (size_t q = lo; q < hi; ++q) a.search(ds.queries.data() + q * ds.d, k, nprobe, ids + q * k, st);
    }
}

inline void run_interleaved(const Dataset& ds, size_t k, const std::vector<size_t>& nprobes, size_t repeats,
                            const std::vector<Arm>& arms, const std::string& out_dir, const std::string& placement = "") {
    const size_t A = arms.size();
    std::vector<std::vector<uint32_t>> ids(A, std::vector<uint32_t>(ds.nq * k));
    for (size_t nprobe : nprobes) {
        if (nprobe > ds.nlist) continue;
        std::vector<std::vector<double>> times(A);
        std::vector<SearchStats> stats(A);
        for (size_t a = 0; a < A; ++a) {
            SearchStats warm;
            for (size_t q = 0; q < ds.nq; ++q) arms[a].search(ds.queries.data() + q * ds.d, k, nprobe, ids[a].data() + q * k, warm);
        }
        for (size_t r = 0; r < repeats; ++r) {
            for (size_t j = 0; j < A; ++j) {
                const size_t a = (j + r) % A;
                SearchStats pass;
                const auto t0 = Clock::now();
                for (size_t q = 0; q < ds.nq; ++q) arms[a].search(ds.queries.data() + q * ds.d, k, nprobe, ids[a].data() + q * k, pass);
                times[a].push_back(seconds_since(t0));
                stats[a] = pass;
            }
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
            row.emplace_back("latency_ms", fmt(1e3 * t / static_cast<double>(ds.nq)));
            row.emplace_back("time_min_s", fmt(*std::min_element(times[a].begin(), times[a].end())));
            row.emplace_back("time_max_s", fmt(*std::max_element(times[a].begin(), times[a].end())));
            row.emplace_back("scanned_per_query", stats[a].available ? fmt(static_cast<double>(stats[a].scanned) / ds.nq) : "NA");
            row.emplace_back("exact_per_query", stats[a].available ? fmt(static_cast<double>(stats[a].exact) / ds.nq) : "NA");
            row.emplace_back("repeats", fmt(repeats));
            row.emplace_back("protocol", "interleaved");
            row.emplace_back("memory_numa", placement.empty() ? "NA" : placement);
            CsvWriter(out_dir + "/" + arms[a].tag + ".csv").write(row);
            std::printf(" | %s %.4f %.0f", arms[a].tag.c_str(), rec, static_cast<double>(ds.nq) / t);
        }
        std::printf("\n");
        std::fflush(stdout);
    }
}

}  // namespace bench
