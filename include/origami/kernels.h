// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_KERNELS_H_
#define ORIGAMI_KERNELS_H_

#include <cstddef>

#include "origami/port.h"

namespace origami {

// z = x + y, for T = float or Half. Half sums saturate instead of overflowing.
template <typename T>
void Add(const T* ORIGAMI_RESTRICT x, const T* ORIGAMI_RESTRICT y, size_t n,
         T* ORIGAMI_RESTRICT z);

// z = x + roll(y, -shift), i.e. z[i] = x[i] + y[(i + shift) % n].
template <typename T>
void FusedRollbackAdd(const T* ORIGAMI_RESTRICT x, const T* ORIGAMI_RESTRICT y,
                      size_t n, size_t shift, T* ORIGAMI_RESTRICT z);

// out = scale * x in half precision, saturating instead of overflowing.
void ScaleToHalf(const float* ORIGAMI_RESTRICT x, size_t n, float scale,
                 Half* ORIGAMI_RESTRICT out);

}  // namespace origami

#endif  // ORIGAMI_KERNELS_H_
