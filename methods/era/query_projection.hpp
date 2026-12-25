// PCA projection of a query, y = A (x - mean), restricted to the rows of the coded segments.
//
// The matrix is stored in blocks of 8 rows, interleaved so that one projection reads it as ONE sequential stream.
// Two precisions: rows [0, rows_fp16) as fp16; the other rows can also be read as int8 (one scale per row, times an 8-bit
// query, AVX-512 VNNI).  The int8 rows add about 1% relative error to the projected query.  EraIndex uses them only for
// segments of at most 4 bits, whose own quantization error is an order of magnitude larger.
// (The energy of the dropped segments needs no projection: it follows from the routing distance, see EraIndex.)
#pragma once

#include <immintrin.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "rabitqlib/third/Eigen/Dense"
#include "segment_index.hpp"

namespace era {

using RowMatrix = Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

class QueryProjection {
    size_t dim_ = 0;         // D
    size_t rows_ = 0;        // projected rows
    size_t rows8_ = 0;       // rows rounded up to 8
    size_t rows16_ = 0;      // rows kept in fp16 when the int8 rows are used
    size_t cols16_ = 0;      // D rounded up to 16 (fp16 stream)
    size_t cols64_ = 0;      // D rounded up to 64 (int8 stream)
    Eigen::VectorXf mean_;
    Storage<uint16_t> a16_;  // [row block of 8][16-column chunk][8 rows x 16 halves]
    Storage<int8_t> a8_;     // [row block of 8][64-column chunk][8 rows x 64 bytes]
    std::vector<float> scale_;
    std::vector<int32_t> rowsum_;

    static void prefetch_stream(const void* p, int lines) {
        for (int i = 0; i < lines; ++i) _mm_prefetch(static_cast<const char*>(p) + 2048 + 64 * i, _MM_HINT_T0);
    }
    static void block_f16(const uint16_t* p, size_t cols, const float* x, float* y, bool prefetch) {
        __m512 a[8];
        for (auto& v : a) v = _mm512_setzero_ps();
        for (size_t j = 0; j < cols; j += 16) {
            if (prefetch) prefetch_stream(p, 4);
            const __m512 xv = _mm512_loadu_ps(x + j);
            for (int r = 0; r < 8; ++r)
                a[r] = _mm512_fmadd_ps(_mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i*>(p + 16 * r))), xv, a[r]);
            p += 128;
        }
        for (int r = 0; r < 8; ++r) y[r] = _mm512_reduce_add_ps(a[r]);
    }
    // y[r] = s_r * (lo * rowsum_r + dx * sum_j A8[r][j] * x8[j]),  x_j ~ lo + dx * x8_j
    void block_i8(size_t rb, const uint8_t* x8, float lo, float dx, float* y, bool prefetch) const {
        const int8_t* p = a8_.data() + rb * cols64_;
        __m512i a[8];
        for (auto& v : a) v = _mm512_setzero_si512();
        for (size_t j = 0; j < cols64_; j += 64) {
            if (prefetch) prefetch_stream(p, 8);
            const __m512i xv = _mm512_load_si512(x8 + j);
            for (int r = 0; r < 8; ++r) a[r] = _mm512_dpbusd_epi32(a[r], xv, _mm512_load_si512(p + 64 * r));
            p += 512;
        }
        for (int r = 0; r < 8; ++r) {
            const size_t row = rb + static_cast<size_t>(r);
            if (row < rows_)
                y[row] = scale_[row] * (lo * static_cast<float>(rowsum_[row]) + dx * static_cast<float>(_mm512_reduce_add_epi32(a[r])));
        }
    }
    // x (dim_ floats) -> 8-bit query over its own range
    void quantize_query(const float* x, uint8_t* x8, float& lo, float& dx) const {
        float hi = x[0];
        lo = x[0];
        for (size_t j = 1; j < dim_; ++j) {
            lo = std::min(lo, x[j]);
            hi = std::max(hi, x[j]);
        }
        dx = hi > lo ? (hi - lo) / 255.0F : 1.0F;
        const float inv = 1.0F / dx;
        for (size_t j = 0; j < dim_; ++j) x8[j] = static_cast<uint8_t>(std::lrint((x[j] - lo) * inv));
        for (size_t j = dim_; j < cols64_; ++j) x8[j] = 0;   // the matrix has zero columns there
    }

   public:
    void build(const RowMatrix& A, const Eigen::VectorXf& mean, size_t rows, size_t rows_fp16) {
        dim_ = static_cast<size_t>(A.cols());
        if (dim_ > 4096) throw std::invalid_argument("the query projection supports up to 4096 dimensions");
        mean_ = mean;
        rows_ = rows;
        rows8_ = (rows + 7) / 8 * 8;
        rows16_ = std::min(rows8_, (rows_fp16 + 7) / 8 * 8);
        cols16_ = (dim_ + 15) / 16 * 16;
        cols64_ = (dim_ + 63) / 64 * 64;
        a16_.assign(rows8_ * cols16_, 0);
        a8_.assign(rows8_ * cols64_, 0);
        scale_.assign(rows8_, 0.0F);
        rowsum_.assign(rows8_, 0);
        for (size_t r = 0; r < rows_; ++r) {
            const float* a = A.data() + r * dim_;
            float mx = 0;
            for (size_t j = 0; j < dim_; ++j) {
                a16_[(r / 8) * 8 * cols16_ + (j / 16) * 128 + (r % 8) * 16 + j % 16] = _cvtss_sh(a[j], 0);
                mx = std::max(mx, std::abs(a[j]));
            }
            scale_[r] = mx > 0 ? mx / 127.0F : 1.0F;
            for (size_t j = 0; j < dim_; ++j) {
                const int v = std::max(-127, std::min(127, static_cast<int>(std::lrint(a[j] / scale_[r]))));
                a8_[(r / 8) * 8 * cols64_ + (j / 64) * 512 + (r % 8) * 64 + j % 64] = static_cast<int8_t>(v);
                rowsum_[r] += v;
            }
        }
    }
    // fresh allocations once the temporaries of the build are gone (see EraIndex::build)
    void relocate() {
        Storage<uint16_t>(a16_.begin(), a16_.end()).swap(a16_);
        Storage<int8_t>(a8_.begin(), a8_.end()).swap(a8_);
    }

    [[nodiscard]] size_t dim() const { return dim_; }
    [[nodiscard]] size_t rows() const { return rows_; }
    [[nodiscard]] size_t rows_fp16() const { return rows16_; }
    [[nodiscard]] size_t output_size() const { return std::max(dim_, rows8_); }

    // y receives rows() values (and needs room for output_size()); mixed: int8 for the rows from rows_fp16() on
    void project(const float* x, float* y, bool mixed) const {
        thread_local std::vector<float> xc;
        xc.assign(cols16_, 0.0F);
        for (size_t t = 0; t < dim_; ++t) xc[t] = x[t] - mean_[static_cast<Eigen::Index>(t)];
        const size_t split = mixed ? rows16_ : rows8_;
        for (size_t rb = 0; rb < split; rb += 8) block_f16(a16_.data() + rb * cols16_, cols16_, xc.data(), y + rb, true);
        if (split == rows8_) return;
        alignas(64) uint8_t x8[4096];
        float lo, dx;
        quantize_query(xc.data(), x8, lo, dx);
        for (size_t rb = split; rb < rows8_; rb += 8) block_i8(rb, x8, lo, dx, y, true);
    }
    // n consecutive queries -> n x dim() values, bit for bit project() per query.  The matrix is streamed once per
    // batch: every block of 8 rows serves all queries of the batch while it sits in the L1/L2 cache.
    void project_batch(const float* X, size_t n, float* out, bool mixed) const {
        thread_local std::vector<float> xc, y;
        thread_local Storage<uint8_t> x8;
        thread_local std::vector<float> lo, dx;
        const size_t ys = output_size(), split = mixed ? rows16_ : rows8_;
        xc.assign(n * cols16_, 0.0F);
        y.assign(n * ys, 0.0F);
        for (size_t b = 0; b < n; ++b)
            for (size_t t = 0; t < dim_; ++t) xc[b * cols16_ + t] = X[b * dim_ + t] - mean_[static_cast<Eigen::Index>(t)];
        for (size_t rb = 0; rb < split; rb += 8)
            for (size_t b = 0; b < n; ++b) block_f16(a16_.data() + rb * cols16_, cols16_, xc.data() + b * cols16_, y.data() + b * ys + rb, false);
        if (split < rows8_) {
            x8.assign(n * cols64_, 0);
            lo.resize(n);
            dx.resize(n);
            for (size_t b = 0; b < n; ++b) quantize_query(xc.data() + b * cols16_, x8.data() + b * cols64_, lo[b], dx[b]);
            for (size_t rb = split; rb < rows8_; rb += 8)
                for (size_t b = 0; b < n; ++b) block_i8(rb, x8.data() + b * cols64_, lo[b], dx[b], y.data() + b * ys, false);
        }
        for (size_t b = 0; b < n; ++b) std::copy_n(y.data() + b * ys, rows_, out + b * dim_);
    }
};

}  // namespace era
