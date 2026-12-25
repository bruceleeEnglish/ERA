// Shared by every method: dataset I/O, argument parsing, timing, recall, CSV output.
#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace bench {

// ------------------------------------------------------------------ .fvecs / .ivecs
template <typename T>
inline std::vector<T> read_vecs(const std::string& path, size_t& n, size_t& d, size_t max_rows = 0) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    int32_t dim = 0;
    in.read(reinterpret_cast<char*>(&dim), 4);
    if (!in || dim <= 0) throw std::runtime_error("bad vecs header in " + path);
    in.seekg(0, std::ios::end);
    const size_t bytes = static_cast<size_t>(in.tellg());
    const size_t row_bytes = 4 + sizeof(T) * static_cast<size_t>(dim);
    if (bytes % row_bytes != 0) throw std::runtime_error("truncated vecs file " + path);
    n = bytes / row_bytes;
    if (max_rows != 0) n = std::min(n, max_rows);
    d = static_cast<size_t>(dim);
    std::vector<T> out(n * d);
    in.seekg(0, std::ios::beg);
    for (size_t i = 0; i < n; ++i) {
        int32_t di = 0;
        in.read(reinterpret_cast<char*>(&di), 4);
        if (di != dim) throw std::runtime_error("inconsistent row dimension in " + path);
        in.read(reinterpret_cast<char*>(out.data() + i * d), static_cast<std::streamsize>(sizeof(T) * d));
    }
    if (!in) throw std::runtime_error("read error in " + path);
    return out;
}

struct Dataset {
    std::string dir, name;
    size_t n = 0, d = 0, nq = 0, nlist = 0, gt_k = 0;
    size_t q_begin = 0;             // queries are rows [q_begin, q_begin + nq) of query.fvecs (held-out splits)
    std::vector<float> base, queries, centroids;
    std::vector<uint32_t> labels;   // cluster id of every base vector (shared by all IVF methods)
    std::vector<uint32_t> gt;       // nq x gt_k exact nearest neighbors (squared L2)
};

// Directory layout written by scripts/data/prepare_datasets.py:
//   base.fvecs  query.fvecs  gt.ivecs  centroids.fvecs  labels.ivecs
inline Dataset load_dataset(const std::string& dir, size_t max_queries, size_t q_begin = 0) {
    Dataset ds;
    ds.q_begin = q_begin;
    ds.dir = dir;
    ds.name = dir.substr(dir.find_last_of('/') + 1);
    size_t n = 0, d = 0;
    ds.base = read_vecs<float>(dir + "/base.fvecs", ds.n, ds.d);
    ds.queries = read_vecs<float>(dir + "/query.fvecs", ds.nq, d, q_begin + max_queries);
    if (d != ds.d) throw std::runtime_error("query dimension mismatch");
    auto gt = read_vecs<int32_t>(dir + "/gt.ivecs", n, ds.gt_k, q_begin + max_queries);
    if (n != ds.nq) throw std::runtime_error("ground truth has fewer rows than queries");
    if (q_begin >= ds.nq) throw std::runtime_error("q_begin beyond the query file");
    ds.queries.erase(ds.queries.begin(), ds.queries.begin() + static_cast<std::ptrdiff_t>(q_begin * ds.d));
    gt.erase(gt.begin(), gt.begin() + static_cast<std::ptrdiff_t>(q_begin * ds.gt_k));
    ds.nq -= q_begin;
    ds.gt.assign(gt.begin(), gt.end());
    ds.centroids = read_vecs<float>(dir + "/centroids.fvecs", ds.nlist, d);
    if (d != ds.d) throw std::runtime_error("centroid dimension mismatch");
    size_t one = 0;
    auto lab = read_vecs<int32_t>(dir + "/labels.ivecs", n, one);
    if (n != ds.n || one != 1) throw std::runtime_error("labels.ivecs must hold one id per base vector");
    ds.labels.assign(lab.begin(), lab.end());
    for (uint32_t c : ds.labels)
        if (c >= ds.nlist) throw std::runtime_error("label out of range");
    return ds;
}

// ------------------------------------------------------------------ arguments: --key value
class Args {
    std::map<std::string, std::string> kv_;

   public:
    Args(int argc, char** argv) {
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            if (a.rfind("--", 0) != 0) throw std::runtime_error("unexpected argument " + a);
            std::string v = (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) ? argv[++i] : "1";
            kv_[a.substr(2)] = v;
        }
    }
    bool has(const std::string& k) const { return kv_.count(k) != 0; }
    std::string str(const std::string& k, const std::string& def = "") const {
        auto it = kv_.find(k);
        if (it == kv_.end()) {
            if (def.empty()) throw std::runtime_error("missing --" + k);
            return def;
        }
        return it->second;
    }
    size_t num(const std::string& k, size_t def) const { return has(k) ? std::stoul(kv_.at(k)) : def; }
    double real(const std::string& k, double def) const { return has(k) ? std::stod(kv_.at(k)) : def; }
    std::vector<size_t> list(const std::string& k, const std::string& def) const {
        std::vector<size_t> out;
        std::stringstream ss(str(k, def));
        std::string item;
        while (std::getline(ss, item, ',')) out.push_back(std::stoul(item));
        return out;
    }
};

// ------------------------------------------------------------------ timing and quality
using Clock = std::chrono::steady_clock;
inline double seconds_since(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

inline double exact_sq_dist(const float* a, const float* b, size_t d) {
    double s = 0;
    for (size_t i = 0; i < d; ++i) {
        const double t = static_cast<double>(a[i]) - b[i];
        s += t * t;
    }
    return s;
}

// Recall@k with the ann-benchmarks definition: a returned point counts as a hit if its exact distance does not
// exceed the distance of the k-th true neighbor (all points tied at that distance are correct answers).
// Comparing ids instead is ill-defined on data with duplicate vectors.
// Distances are recomputed here in double precision, outside any timed region.
inline double recall_at_k(const std::vector<uint32_t>& result, const Dataset& ds, size_t k) {
    if (k > ds.gt_k) throw std::runtime_error("k exceeds the ground-truth depth");
    size_t hits = 0;
    for (size_t q = 0; q < ds.nq; ++q) {
        const float* query = ds.queries.data() + q * ds.d;
        const uint32_t kth = ds.gt[q * ds.gt_k + k - 1];
        const double thr = exact_sq_dist(query, ds.base.data() + static_cast<size_t>(kth) * ds.d, ds.d);
        const double tol = 1e-6 * thr + 1e-12;
        const uint32_t* r = result.data() + q * k;
        for (size_t i = 0; i < k; ++i) {
            if (r[i] >= ds.n) continue;   // empty slot
            if (exact_sq_dist(query, ds.base.data() + static_cast<size_t>(r[i]) * ds.d, ds.d) <= thr + tol) ++hits;
        }
    }
    return static_cast<double>(hits) / static_cast<double>(ds.nq * k);
}

inline double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const size_t m = v.size() / 2;
    return v.size() % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

// One CSV row per (method, parameter) point; the header is written when the file is new.
class CsvWriter {
    std::string path_;

   public:
    explicit CsvWriter(std::string path) : path_(std::move(path)) {}
    void write(const std::vector<std::pair<std::string, std::string>>& row) const {
        bool fresh = false;
        {
            std::ifstream probe(path_);
            fresh = !probe.good() || probe.peek() == std::ifstream::traits_type::eof();
        }
        std::ofstream out(path_, std::ios::app);
        if (!out) throw std::runtime_error("cannot write " + path_);
        if (fresh) {
            for (size_t i = 0; i < row.size(); ++i) out << (i ? "," : "") << row[i].first;
            out << "\n";
        }
        for (size_t i = 0; i < row.size(); ++i) out << (i ? "," : "") << row[i].second;
        out << "\n";
    }
};

template <typename T>
inline std::string fmt(T v) {
    std::ostringstream o;
    o.precision(8);
    o << v;
    return o.str();
}

inline size_t round_up(size_t x, size_t m) { return (x + m - 1) / m * m; }

}  // namespace bench
