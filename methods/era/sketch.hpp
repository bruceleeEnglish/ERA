// The tail sketch: M bits that code the residual of ALL coded segments after the leading one, after one joint rotation.
//
// Every FastScan lookup reads 4 bits, i.e. selects one of 16 code words for a block of rotated coordinates.  Three codes
// are available.  They cost the same bytes, use the same scan kernel and differ only in how many coordinates one lookup
// covers and in the energy it explains (coordinates of unit variance; the larger, the smaller the error of the sketch):
//
//   kind             block   code word                                       explained energy per lookup
//   0 sign             4     the signs of the coordinates (+-1/2)            8/pi = 2.546
//   1 cross-polytope   8     +-e_j, j = coordinate of largest magnitude      3.180
//   2 simplex         16     e_j - 1/16, j = largest coordinate              3.327     (the default of ERA)
//
// theory/README.md derives these constants and proves that no separable code explains more than 3.872 per 4-bit lookup.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "rabitqlib/fastscan/detail/lut.hpp"

namespace era {

class TailSketch {
    size_t bits_ = 0;
    int kind_ = 2;

   public:
    TailSketch() = default;
    TailSketch(size_t bits, int kind) : bits_(bits), kind_(kind) {
        if (bits % 16 != 0) throw std::invalid_argument("the sketch size must be a multiple of 16 bits");
        if (kind < 0 || kind > 2) throw std::invalid_argument("sketch code kind must be 0, 1 or 2");
    }
    [[nodiscard]] bool enabled() const { return bits_ > 0; }
    [[nodiscard]] size_t bits() const { return bits_; }
    [[nodiscard]] int kind() const { return kind_; }
    [[nodiscard]] size_t groups() const { return bits_ / 4; }                         // lookups per vector
    [[nodiscard]] size_t block() const { return static_cast<size_t>(4) << kind_; }    // coordinates per lookup
    [[nodiscard]] size_t span() const { return groups() * block(); }                  // rotated coordinates covered

    struct Encoded {
        double ip = 0;   // <x, o>: code word sum x against the rotated residual o
        double ct = 0;   // <x, rotated centroid>
        double x2 = 0;   // |x|^2
    };
    // rx, rc: rotated vector and rotated centroid (residual o = rx - rc); nib receives one 4-bit index per lookup
    Encoded encode(const float* rx, const float* rc, uint8_t* nib) const {
        Encoded e;
        if (kind_ == 0) {
            for (size_t k = 0; k < bits_; ++k) {
                const double ok = static_cast<double>(rx[k]) - rc[k];
                const double xk = ok > 0 ? 0.5 : -0.5;
                e.ip += xk * ok;
                e.ct += xk * rc[k];
                if (ok > 0) nib[k / 4] |= static_cast<uint8_t>(1U << (3 - k % 4));
            }
            e.x2 = 0.25 * static_cast<double>(bits_);
            return e;
        }
        const size_t nb = block();
        for (size_t g = 0; g < groups(); ++g) {
            const float* xb = rx + g * nb;
            const float* cb = rc + g * nb;
            size_t best = 0;
            if (kind_ == 1) {   // sign(o_j) e_j, j = argmax |o_j|
                double bv = -1;
                for (size_t t = 0; t < nb; ++t) {
                    const double a = std::fabs(static_cast<double>(xb[t]) - cb[t]);
                    if (a > bv) {
                        bv = a;
                        best = t;
                    }
                }
                const bool neg = static_cast<double>(xb[best]) - cb[best] < 0;
                e.ip += bv;
                e.ct += neg ? -static_cast<double>(cb[best]) : static_cast<double>(cb[best]);
                nib[g] = static_cast<uint8_t>(best | (neg ? 8U : 0U));
            } else {            // e_j - 1/16, j = argmax o_j
                double bv = -1e300, so = 0, sc = 0;
                for (size_t t = 0; t < nb; ++t) {
                    const double a = static_cast<double>(xb[t]) - cb[t];
                    so += a;
                    sc += cb[t];
                    if (a > bv) {
                        bv = a;
                        best = t;
                    }
                }
                e.ip += bv - so / 16.0;
                e.ct += static_cast<double>(cb[best]) - sc / 16.0;
                nib[g] = static_cast<uint8_t>(best);
            }
        }
        e.x2 = static_cast<double>(groups()) * (kind_ == 1 ? 1.0 : 15.0 / 16.0);
        return e;
    }

    struct Table {   // <x, q'> = delta * (table sum) + offset
        const uint8_t* lut = nullptr;
        float delta = 0, offset = 0;
    };
    // lookup table of a rotated query tail; the storage is thread-local and valid until the next call on this thread
    [[nodiscard]] Table query_table(const float* q) const {
        Table t;
        if (kind_ == 0) {   // bits 0/1 against the library's table; centring to +-1/2 enters the offset
            thread_local rabitqlib::Lut<float> lut;
            lut = rabitqlib::Lut<float>(q, bits_, false);
            t.lut = lut.lut();
            t.delta = lut.delta();
            float sq = 0;
            for (size_t i = 0; i < bits_; ++i) sq += q[i];
            t.offset = lut.sum_vl() - 0.5F * sq;
            return t;
        }
        thread_local std::vector<float> val;
        thread_local std::vector<uint8_t> u8;
        const size_t G = groups(), nb = block();
        val.resize(G * 16);
        u8.resize(G * 16);
        float lo = 3.0e38F, hi = -3.0e38F;
        for (size_t g = 0; g < G; ++g) {
            const float* qb = q + g * nb;
            float* v = val.data() + g * 16;
            if (kind_ == 1) {
                for (size_t i = 0; i < 8; ++i) {
                    v[i] = qb[i];
                    v[i + 8] = -qb[i];
                }
            } else {
                float m = 0;
                for (size_t i = 0; i < 16; ++i) m += qb[i];
                m *= 1.0F / 16.0F;
                for (size_t i = 0; i < 16; ++i) v[i] = qb[i] - m;
            }
            for (size_t i = 0; i < 16; ++i) {
                lo = std::min(lo, v[i]);
                hi = std::max(hi, v[i]);
            }
        }
        t.delta = std::max((hi - lo) / 255.0F, 1e-30F);
        const float inv = 1.0F / t.delta;
        for (size_t i = 0; i < G * 16; ++i) u8[i] = static_cast<uint8_t>(std::min(255.0F, std::max(0.0F, (val[i] - lo) * inv + 0.5F)));
        t.lut = u8.data();
        t.offset = lo * static_cast<float>(G);
        return t;
    }
};

}  // namespace era
