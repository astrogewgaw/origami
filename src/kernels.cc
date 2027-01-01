// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/kernels.h"

#include <cstddef>

#include "origami/port.h"

namespace origami {

namespace {
// out[i] = f(i) in half precision. f8(i, v) must set v to f(i) ... f(i + 7).
template <typename F, typename F8>
void StoreHalf(size_t n, Half* ORIGAMI_RESTRICT out, F f, F8 f8) {
  size_t i = 0;
  for (; i + 8 <= n; i += 8) {
    Floats8 v;
    f8(i, v);
    Store8(v, out + i);
  }
  for (; i < n; ++i) out[i] = ToHalf(f(i));
}
}  // namespace

template <>
void Add(const float* ORIGAMI_RESTRICT x, const float* ORIGAMI_RESTRICT y,
         size_t n, float* ORIGAMI_RESTRICT z) {
  for (size_t i = 0; i < n; ++i) z[i] = x[i] + y[i];
}

template <>
void Add(const Half* ORIGAMI_RESTRICT x, const Half* ORIGAMI_RESTRICT y,
         size_t n, Half* ORIGAMI_RESTRICT z) {
  StoreHalf(
      n, z,
      [=](size_t i) {
        return static_cast<float>(x[i]) + static_cast<float>(y[i]);
      },
      [=](size_t i, Floats8& v) {
        Floats8 w;
        Load8(x + i, v);
        Load8(y + i, w);
        v += w;
      });
}

template <typename T>
void FusedRollbackAdd(const T* ORIGAMI_RESTRICT x, const T* ORIGAMI_RESTRICT y,
                      size_t n, size_t shift, T* ORIGAMI_RESTRICT z) {
  const size_t p = shift % n;
  const size_t q = n - p;
  Add(x, y + p, q, z);
  Add(x + q, y, p, z + q);
}

template void FusedRollbackAdd(const float*, const float*, size_t, size_t,
                               float*);
template void FusedRollbackAdd(const Half*, const Half*, size_t, size_t, Half*);

void ScaleToHalf(const float* ORIGAMI_RESTRICT x, size_t n, float scale,
                 Half* ORIGAMI_RESTRICT out) {
  StoreHalf(
      n, out, [=](size_t i) { return scale * x[i]; },
      [=](size_t i, Floats8& v) {
        Load8(x + i, v);
        v *= scale;
      });
}

}  // namespace origami
