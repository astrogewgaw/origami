// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_PORT_H_
#define ORIGAMI_PORT_H_

#ifdef __F16C__
#include <immintrin.h>
#endif

#include <algorithm>
#include <bit>
#include <cstring>

// Wrappers for the compiler extensions that origami uses. Use these instead of
// the extensions themselves, so that porting to another compiler only requires
// changes here. (OpenMP is wrapped in parallel.h.)

// Promises that a pointer does not alias any other pointer in its scope.
#define ORIGAMI_RESTRICT __restrict__

namespace origami {

// Signed 128-bit integer.
using int128 = __int128;

// Half-precision (16-bit) floating point number.
using Half = _Float16;

// Eight floats, which arithmetic and comparisons apply to at once. In a struct,
// so that it can be stored in containers.
using Floats8 __attribute__((vector_size(32))) = float;
struct PackedFloats8 {
  Floats8 v;
};

// Loads eight consecutive numbers as floats.
inline void Load8(const float* x, Floats8& out) {
  std::memcpy(&out, x, sizeof(out));
}

// GCC converts vectors of Half one element at a time, hence the intrinsics.
#ifdef __F16C__
inline constexpr bool kHasFastHalf = true;
inline void Load8(const Half* x, Floats8& out) {
  out = _mm256_cvtph_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(x)));
}
// Conversions to Half round towards zero, as in riptide: values that are too
// large then become the largest Half, not infinity.
inline Half ToHalf(float x) {
  return std::bit_cast<Half>(_cvtss_sh(x, _MM_FROUND_TO_ZERO));
}
inline void Store8(const Floats8& x, Half* out) {
  _mm_storeu_si128(reinterpret_cast<__m128i*>(out),
                   _mm256_cvtps_ph(x, _MM_FROUND_TO_ZERO));
}
#else
// Half works without hardware conversions, but is much slower than float. It is
// then not used for searches, and rounds to nearest.
inline constexpr bool kHasFastHalf = false;
inline void Load8(const Half* x, Floats8& out) {
  for (int i = 0; i < 8; ++i) out[i] = x[i];
}
inline Half ToHalf(float x) {
  return static_cast<Half>(std::clamp(x, -65504.0f, 65504.0f));
}
inline void Store8(const Floats8& x, Half* out) {
  for (int i = 0; i < 8; ++i) out[i] = ToHalf(x[i]);
}
#endif

}  // namespace origami

#endif  // ORIGAMI_PORT_H_
