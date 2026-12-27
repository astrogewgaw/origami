// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/kernels.h"

#include <algorithm>
#include <cstddef>

#include "origami/port.h"

namespace origami {

void Add(const float* ORIGAMI_RESTRICT x, const float* ORIGAMI_RESTRICT y,
         size_t n, float* ORIGAMI_RESTRICT z) {
  for (size_t i = 0; i < n; ++i) z[i] = x[i] + y[i];
}

void FusedRollbackAdd(const float* ORIGAMI_RESTRICT x,
                      const float* ORIGAMI_RESTRICT y, size_t n, size_t shift,
                      float* ORIGAMI_RESTRICT z) {
  const size_t p = shift % n;
  const size_t q = n - p;
  Add(x, y + p, q, z);
  Add(x + q, y, p, z + q);
}

float DiffMax(const float* ORIGAMI_RESTRICT x, const float* ORIGAMI_RESTRICT y,
              size_t n) {
  float dmax = x[0] - y[0];
  for (size_t i = 1; i < n; ++i) {
    const float d = x[i] - y[i];
    dmax = d > dmax ? d : dmax;
  }
  return dmax;
}

void CircularPrefixSum(const float* ORIGAMI_RESTRICT x, size_t size,
                       size_t nsum, float* ORIGAMI_RESTRICT out) {
  double acc = 0.0;
  const size_t jmax = std::min(size, nsum);
  for (size_t j = 0; j < jmax; ++j) {
    acc += x[j];
    out[j] = static_cast<float>(acc);
  }
  if (nsum <= size) return;

  const auto sumx = static_cast<float>(acc);
  const size_t q = nsum / size;  // number of full wraps
  const size_t r = nsum % size;  // elements beyond the last full wrap
  for (size_t i = 1; i < q; ++i) {
    float* dst = out + i * size;
    const float offset = i * sumx;
    for (size_t j = 0; j < size; ++j) dst[j] = out[j] + offset;
  }
  float* dst = out + q * size;
  const float offset = q * sumx;
  for (size_t j = 0; j < r; ++j) dst[j] = out[j] + offset;
}

}  // namespace origami
