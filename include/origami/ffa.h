// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_FFA_H_
#define ORIGAMI_FFA_H_

#include <cstddef>

#include "origami/blocks.h"

namespace origami {

// FFA transform of a (rows x cols) block, as implemented in riptide. temp and
// out must both have the same shape as the input; the result is written to out.
void FfaTransform(ConstBlock input, Block temp, Block out);

// Convenience overload working on raw row-major buffers of rows * cols floats.
void FfaTransform(const float* input, size_t rows, size_t cols, float* temp,
                  float* out);

}  // namespace origami

#endif  // ORIGAMI_FFA_H_
