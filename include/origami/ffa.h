// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_FFA_H_
#define ORIGAMI_FFA_H_

#include <cstddef>

namespace origami {

// FFA transform of a row-major block of rows * cols numbers, as implemented in
// riptide, for T = float or Half. temp and out must both have the same size as
// the input; the result is written to out.
template <typename T>
void FfaTransform(const T* input, size_t rows, size_t cols, T* temp, T* out);

}  // namespace origami

#endif  // ORIGAMI_FFA_H_
