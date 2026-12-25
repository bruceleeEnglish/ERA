// Inline AVX-512 FastScan kernels.
//
// The one-plane kernels are the algorithms of RaBitQ-Library's src/fastscan/fastscan_avx512.cpp (Apache-2.0;
// accumulate_chunk_avx512 and accumulate_hacc_chunk_avx512) with the sums left in registers instead of being stored, so
// that one block can scan several short segments without a call and a store per segment.  The weighted kernel is new: it
// reads L bit planes of one code with ONE lookup table and accumulates sum_p 2^(L-1-p) <plane p, table> in one pass.
//
// Packed byte-pair sums stay exact under power-of-two weights, because the separation of the two bytes,
// accu0 - (accu1 << 8), is linear modulo 2^16.  The weighted sums must stay below 2^16, which bounds the dimensions per
// chunk: (2^L - 1) * 255 * chunk / 4 < 65536.
#pragma once

#include <immintrin.h>

#include <cstddef>
#include <cstdint>

namespace era::fs {

// int32 lanes 0..15 / 16..31 from the four 16-bit accumulators of the uint8-table kernel
inline void epilogue_u8(__m512i accu0, __m512i accu1, __m512i accu2, __m512i accu3, __m512i& r0, __m512i& r1) {
    accu0 = _mm512_sub_epi16(accu0, _mm512_slli_epi16(accu1, 8));
    accu2 = _mm512_sub_epi16(accu2, _mm512_slli_epi16(accu3, 8));
    const __m512i ret1 = _mm512_add_epi16(_mm512_mask_blend_epi64(0b11110000, accu0, accu1), _mm512_shuffle_i64x2(accu0, accu1, 0b01001110));
    const __m512i ret2 = _mm512_add_epi16(_mm512_mask_blend_epi64(0b11110000, accu2, accu3), _mm512_shuffle_i64x2(accu2, accu3, 0b01001110));
    const __m512i ret = _mm512_add_epi16(_mm512_shuffle_i64x2(ret1, ret2, 0b10001000), _mm512_shuffle_i64x2(ret1, ret2, 0b11011101));
    r0 = _mm512_cvtepu16_epi32(_mm512_castsi512_si256(ret));
    r1 = _mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(ret, 1));
}

// the same for the uint16-table kernel (low and high bytes of the table entries are accumulated separately)
inline void epilogue_u16(__m512i (&accu)[2][4], __m512i& r0, __m512i& r1) {
    __m512i dis0[2], dis1[2];
    for (int i = 0; i < 2; ++i) {
        __m256i t0 = _mm256_add_epi16(_mm512_castsi512_si256(accu[i][0]), _mm512_extracti64x4_epi64(accu[i][0], 1));
        const __m256i t1 = _mm256_add_epi16(_mm512_castsi512_si256(accu[i][1]), _mm512_extracti64x4_epi64(accu[i][1], 1));
        t0 = _mm256_sub_epi16(t0, _mm256_slli_epi16(t1, 8));
        dis0[i] = _mm512_add_epi32(_mm512_cvtepu16_epi32(_mm256_permute2f128_si256(t0, t1, 0x21)),
                                   _mm512_cvtepu16_epi32(_mm256_blend_epi32(t0, t1, 0xF0)));
        __m256i t2 = _mm256_add_epi16(_mm512_castsi512_si256(accu[i][2]), _mm512_extracti64x4_epi64(accu[i][2], 1));
        const __m256i t3 = _mm256_add_epi16(_mm512_castsi512_si256(accu[i][3]), _mm512_extracti64x4_epi64(accu[i][3], 1));
        t2 = _mm256_sub_epi16(t2, _mm256_slli_epi16(t3, 8));
        dis1[i] = _mm512_add_epi32(_mm512_cvtepu16_epi32(_mm256_permute2f128_si256(t2, t3, 0x21)),
                                   _mm512_cvtepu16_epi32(_mm256_blend_epi32(t2, t3, 0xF0)));
    }
    r0 = _mm512_add_epi32(dis0[0], _mm512_slli_epi32(dis0[1], 8));
    r1 = _mm512_add_epi32(dis1[0], _mm512_slli_epi32(dis1[1], 8));
}

// one plane, uint8 table (= rabitqlib::fastscan::accumulate); dim a multiple of 16, at most 1024
inline void scan_u8(const uint8_t* __restrict__ codes, const uint8_t* __restrict__ lut, size_t dim, __m512i& r0, __m512i& r1) {
    const __m512i m = _mm512_set1_epi8(0x0f);
    __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512(), a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
    const size_t len = dim << 2;
    for (size_t i = 0; i < len; i += 64) {
        const __m512i c = _mm512_loadu_si512(codes + i);
        const __m512i t = _mm512_loadu_si512(lut + i);
        const __m512i lo = _mm512_and_si512(c, m), hi = _mm512_and_si512(_mm512_srli_epi16(c, 4), m);
        const __m512i rl = _mm512_shuffle_epi8(t, lo), rh = _mm512_shuffle_epi8(t, hi);
        a0 = _mm512_add_epi16(a0, rl);
        a1 = _mm512_add_epi16(a1, _mm512_srli_epi16(rl, 8));
        a2 = _mm512_add_epi16(a2, rh);
        a3 = _mm512_add_epi16(a3, _mm512_srli_epi16(rh, 8));
    }
    epilogue_u8(a0, a1, a2, a3, r0, r1);
}

// one plane, uint16 table (= rabitqlib::fastscan::accumulate_hacc); dim a multiple of 16, at most 1024
inline void scan_u16(const uint8_t* __restrict__ codes, const uint8_t* __restrict__ lut, size_t dim, __m512i& r0, __m512i& r1) {
    const __m512i m = _mm512_set1_epi8(0x0f);
    __m512i accu[2][4];
    for (auto& a : accu)
        for (auto& r : a) r = _mm512_setzero_si512();
    for (size_t g = 0; g < (dim >> 2); g += 4) {
        const __m512i c = _mm512_loadu_si512(codes);
        const __m512i lo = _mm512_and_si512(c, m), hi = _mm512_and_si512(_mm512_srli_epi16(c, 4), m);
        for (auto& a : accu) {
            const __m512i t = _mm512_loadu_si512(lut);
            const __m512i rl = _mm512_shuffle_epi8(t, lo), rh = _mm512_shuffle_epi8(t, hi);
            a[0] = _mm512_add_epi16(a[0], rl);
            a[1] = _mm512_add_epi16(a[1], _mm512_srli_epi16(rl, 8));
            a[2] = _mm512_add_epi16(a[2], rh);
            a[3] = _mm512_add_epi16(a[3], _mm512_srli_epi16(rh, 8));
            lut += 64;
        }
        codes += 64;
    }
    epilogue_u16(accu, r0, r1);
}

inline void scan_plane(bool wide, const uint8_t* codes, const uint8_t* lut, size_t dim, __m512i& r0, __m512i& r1) {
    if (wide) scan_u16(codes, lut, dim, r0, r1);
    else scan_u8(codes, lut, dim, r0, r1);
}

// L planes, plane_bytes apart, plane p weighted 2^(L-1-p); one chunk of dimensions
template <int L>
inline void scan_planes_u16(const uint8_t* __restrict__ codes, size_t plane_bytes, const uint8_t* __restrict__ lut, size_t dim, __m512i& r0,
                            __m512i& r1) {
    const __m512i m = _mm512_set1_epi8(0x0f);
    __m512i accu[2][4];
    for (auto& a : accu)
        for (auto& r : a) r = _mm512_setzero_si512();
    for (size_t g = 0; g < (dim >> 2); g += 4) {
        __m512i lo[L], hi[L];
        for (int p = 0; p < L; ++p) {
            const __m512i c = _mm512_loadu_si512(codes + static_cast<size_t>(p) * plane_bytes);
            lo[p] = _mm512_and_si512(c, m);
            hi[p] = _mm512_and_si512(_mm512_srli_epi16(c, 4), m);
        }
        for (auto& a : accu) {
            const __m512i t = _mm512_loadu_si512(lut);
            for (int p = 0; p < L; ++p) {
                const int sh = L - 1 - p;
                const __m512i rl = _mm512_shuffle_epi8(t, lo[p]), rh = _mm512_shuffle_epi8(t, hi[p]);
                a[0] = _mm512_add_epi16(a[0], _mm512_slli_epi16(rl, sh));
                a[1] = _mm512_add_epi16(a[1], _mm512_slli_epi16(_mm512_srli_epi16(rl, 8), sh));
                a[2] = _mm512_add_epi16(a[2], _mm512_slli_epi16(rh, sh));
                a[3] = _mm512_add_epi16(a[3], _mm512_slli_epi16(_mm512_srli_epi16(rh, 8), sh));
            }
            lut += 64;
        }
        codes += 64;
    }
    epilogue_u16(accu, r0, r1);
}

template <int L>
inline void scan_planes_u8(const uint8_t* __restrict__ codes, size_t plane_bytes, const uint8_t* __restrict__ lut, size_t dim, __m512i& r0,
                           __m512i& r1) {
    const __m512i m = _mm512_set1_epi8(0x0f);
    __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512(), a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
    const size_t len = dim << 2;
    for (size_t i = 0; i < len; i += 64) {
        const __m512i t = _mm512_loadu_si512(lut + i);
        for (int p = 0; p < L; ++p) {
            const int sh = L - 1 - p;
            const __m512i c = _mm512_loadu_si512(codes + static_cast<size_t>(p) * plane_bytes + i);
            const __m512i lo = _mm512_and_si512(c, m), hi = _mm512_and_si512(_mm512_srli_epi16(c, 4), m);
            const __m512i rl = _mm512_shuffle_epi8(t, lo), rh = _mm512_shuffle_epi8(t, hi);
            a0 = _mm512_add_epi16(a0, _mm512_slli_epi16(rl, sh));
            a1 = _mm512_add_epi16(a1, _mm512_slli_epi16(_mm512_srli_epi16(rl, 8), sh));
            a2 = _mm512_add_epi16(a2, _mm512_slli_epi16(rh, sh));
            a3 = _mm512_add_epi16(a3, _mm512_slli_epi16(_mm512_srli_epi16(rh, 8), sh));
        }
    }
    epilogue_u8(a0, a1, a2, a3, r0, r1);
}

// any dimension, in 16-bit-safe chunks: 128 dimensions for L <= 3, then 64, 32, 16
template <int L>
inline void scan_planes_chunked(bool wide, const uint8_t* codes, size_t plane_bytes, const uint8_t* lut, size_t dim, __m512i& r0, __m512i& r1) {
    constexpr size_t kChunk = L <= 3 ? 128 : (L == 4 ? 64 : (L == 5 ? 32 : 16));
    r0 = _mm512_setzero_si512();
    r1 = _mm512_setzero_si512();
    for (size_t c0 = 0; c0 < dim; c0 += kChunk) {
        const size_t cd = dim - c0 < kChunk ? dim - c0 : kChunk;
        __m512i q0, q1;   // code bytes per chunk: 4 * dim per plane; table bytes: 4 * dim (uint8) or 8 * dim (uint16)
        if (wide) scan_planes_u16<L>(codes + 4 * c0, plane_bytes, lut + 8 * c0, cd, q0, q1);
        else scan_planes_u8<L>(codes + 4 * c0, plane_bytes, lut + 4 * c0, cd, q0, q1);
        r0 = _mm512_add_epi32(r0, q0);
        r1 = _mm512_add_epi32(r1, q1);
    }
}

// number of planes at run time, 2..6
inline void scan_planes(int L, bool wide, const uint8_t* codes, size_t plane_bytes, const uint8_t* lut, size_t dim, __m512i& r0, __m512i& r1) {
    switch (L) {
        case 2: scan_planes_chunked<2>(wide, codes, plane_bytes, lut, dim, r0, r1); break;
        case 3: scan_planes_chunked<3>(wide, codes, plane_bytes, lut, dim, r0, r1); break;
        case 4: scan_planes_chunked<4>(wide, codes, plane_bytes, lut, dim, r0, r1); break;
        case 5: scan_planes_chunked<5>(wide, codes, plane_bytes, lut, dim, r0, r1); break;
        default: scan_planes_chunked<6>(wide, codes, plane_bytes, lut, dim, r0, r1); break;
    }
}

}  // namespace era::fs
