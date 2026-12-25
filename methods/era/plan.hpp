// Bit plan of the segmented code and the encoder of the lead prefix.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace era {

// One segment of the PCA-ordered dimensions.
struct Segment {
    size_t off = 0;    // first dimension
    size_t dim = 0;    // number of dimensions
    size_t bits = 0;   // bits per dimension, 0..9 (0 = dropped segment)
    size_t pad = 0;    // dimension the segment is rotated into (0: dim rounded up to a multiple of 32)
};

// Plan syntax: "192x8-384x5-256x2-192x0" = dimensions x bits per segment, in PCA order.
// "96x5p128" pads a segment to 128 dimensions before the rotation.
inline std::vector<Segment> parse_plan(const std::string& plan, size_t D) {
    std::vector<Segment> out;
    size_t off = 0, pos = 0;
    while (pos < plan.size()) {
        size_t end = plan.find('-', pos);
        if (end == std::string::npos) end = plan.size();
        const std::string tok = plan.substr(pos, end - pos);
        pos = end + 1;
        const size_t x = tok.find('x');
        if (x == std::string::npos) throw std::invalid_argument("bad plan segment '" + tok + "'");
        Segment s;
        s.off = off;
        s.dim = std::stoul(tok.substr(0, x));
        const std::string rest = tok.substr(x + 1);
        const size_t p = rest.find('p');
        s.bits = std::stoul(rest.substr(0, p));
        if (p != std::string::npos) s.pad = std::stoul(rest.substr(p + 1));
        if (s.dim == 0 || s.bits > 9) throw std::invalid_argument("plan segment '" + tok + "': empty, or more than 9 bits");
        if (s.bits > 0 && std::max(s.dim, s.pad) > 1024) throw std::invalid_argument("plan segment '" + tok + "': more than 1024 dimensions can overflow the 16-bit sums of the scan, split it");
        off += s.dim;
        out.push_back(s);
    }
    if (off != D) throw std::invalid_argument("the plan covers " + std::to_string(off) + " dimensions, the data has " + std::to_string(D));
    return out;
}

// L-bit code of a rotated residual o of the leading segment: the point of the grid {-(2^L-1)/2, ..., (2^L-1)/2}^d
// with the largest cosine to o among a fixed number of scalings of o.  O(d) time per scaling.  The most significant
// bit is the sign of o, so plane 0 of the prefix is the library's one-bit code of the segment.
inline void encode_prefix(const float* o, size_t d, int L, float* x) {
    const double half = 0.5 * static_cast<double>((1 << L) - 1);
    double n2 = 0;
    for (size_t k = 0; k < d; ++k) n2 += static_cast<double>(o[k]) * o[k];
    if (n2 <= 0) {
        std::fill(x, x + d, -0.5F);
        return;
    }
    const double unit = std::sqrt(static_cast<double>(d) / n2);   // scales o to unit variance per coordinate
    const double range = std::ldexp(1.0, L - 3);                  // the scalings grow with the number of levels
    const int steps = L == 3 ? 48 : 64;
    double best = -2;
    std::vector<float> y(d);
    for (int it = 0; it < steps; ++it) {
        const double t = range * 0.3 * std::pow(10.0, it / static_cast<double>(steps - 1));
        double ip = 0, yy = 0;
        for (size_t k = 0; k < d; ++k) {
            const double u = o[k] * unit;
            double v = std::floor(t * u) + 0.5;
            if (u <= 0 && v > 0) v = -0.5;
            v = std::min(half, std::max(-half, v));
            y[k] = static_cast<float>(v);
            ip += v * u;
            yy += v * v;
        }
        const double cs = ip / std::sqrt(yy * static_cast<double>(d));
        if (cs > best) {
            best = cs;
            std::copy(y.begin(), y.end(), x);
        }
    }
}

}  // namespace era
