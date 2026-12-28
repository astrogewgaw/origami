// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_KERNELS_H_
#define ORIGAMI_KERNELS_H_

#include <cstddef>

#include "origami/port.h"

namespace origami {

// z = x + y
void Add(const float* ORIGAMI_RESTRICT x, const float* ORIGAMI_RESTRICT y,
         size_t n, float* ORIGAMI_RESTRICT z);

// z = x + roll(y, -shift), i.e. z[i] = x[i] + y[(i + shift) % n].
void FusedRollbackAdd(const float* ORIGAMI_RESTRICT x,
                      const float* ORIGAMI_RESTRICT y, size_t n, size_t shift,
                      float* ORIGAMI_RESTRICT z);

// max_i (x[i] - y[i])
float DiffMax(const float* ORIGAMI_RESTRICT x, const float* ORIGAMI_RESTRICT y,
              size_t n);

// Prefix sum of x over size + margin elements, as if x repeated circularly
// beyond its size. margin must be at most size, and out must have capacity for
// size + margin elements. A double accumulator is used, as in riptide.
void CircularPrefixSum(const float* ORIGAMI_RESTRICT x, size_t size,
                       size_t margin, float* ORIGAMI_RESTRICT out);

}  // namespace origami

#endif  // ORIGAMI_KERNELS_H_
