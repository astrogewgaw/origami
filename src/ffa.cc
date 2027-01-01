// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/ffa.h"

#include <algorithm>
#include <cstddef>

#include "origami/blocks.h"
#include "origami/kernels.h"
#include "origami/port.h"

namespace origami {

namespace {
template <typename T>
void Merge(BlockTemplate<const T> thead, BlockTemplate<const T> ttail,
           BlockTemplate<T> out) {
  const size_t m = out.rows;
  const size_t p = out.cols;
  const float kh = (thead.rows - 1.0f) / (m - 1.0f);
  const float kt = (ttail.rows - 1.0f) / (m - 1.0f);
  for (size_t s = 0; s < m; ++s) {
    // This rounding is riptide's; any other changes the transform.
    // NOLINTBEGIN(bugprone-incorrect-roundings)
    const auto h = static_cast<size_t>(kh * s + 0.5f);
    const auto t = static_cast<size_t>(kt * s + 0.5f);
    // NOLINTEND(bugprone-incorrect-roundings)
    const size_t b = s - (h + t);
    FusedRollbackAdd(thead.Row(h), ttail.Row(t), p, h + b, out.Row(s));
  }
}
}  // namespace

template <typename T>
void FfaTransform(BlockTemplate<const T> input, BlockTemplate<T> temp,
                  BlockTemplate<T> out) {
  const size_t m = input.rows;
  const size_t p = input.cols;
  if (m == 2) {
    Add(input.Row(0), input.Row(1), p, out.Row(0));
    FusedRollbackAdd(input.Row(0), input.Row(1), p, 1, out.Row(1));
    return;
  }
  if (m == 1) {
    std::copy_n(input.data, p, out.data);
    return;
  }
  // The halves are transformed into temp, using the matching halves of out as
  // scratch.
  FfaTransform(input.Head(), out.Head(), temp.Head());
  FfaTransform(input.Tail(), out.Tail(), temp.Tail());
  Merge(temp.Head().AsConst(), temp.Tail().AsConst(), out);
}

template <typename T>
void FfaTransform(const T* input, size_t rows, size_t cols, T* temp, T* out) {
  FfaTransform(BlockTemplate<const T>(input, rows, cols),
               BlockTemplate<T>(temp, rows, cols),
               BlockTemplate<T>(out, rows, cols));
}

template void FfaTransform(const float*, size_t, size_t, float*, float*);
template void FfaTransform(const Half*, size_t, size_t, Half*, Half*);

}  // namespace origami
