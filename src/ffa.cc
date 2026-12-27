// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/ffa.h"

#include <cstring>

#include "origami/blocks.h"
#include "origami/kernels.h"

namespace origami {

namespace {
void Merge(ConstBlock thead, ConstBlock ttail, Block out) {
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

void FfaTransform(ConstBlock input, Block temp, Block out) {
  const size_t m = input.rows;
  const size_t p = input.cols;
  if (m == 2) {
    Add(input.Row(0), input.Row(1), p, out.Row(0));
    FusedRollbackAdd(input.Row(0), input.Row(1), p, 1, out.Row(1));
    return;
  }
  if (m == 1) {
    std::memcpy(out.data, input.data, p * sizeof(float));
    return;
  }
  // The halves are transformed into temp, using the matching halves of out as
  // scratch.
  FfaTransform(input.Head(), out.Head(), temp.Head());
  FfaTransform(input.Tail(), out.Tail(), temp.Tail());
  Merge(temp.Head().AsConst(), temp.Tail().AsConst(), out);
}

void FfaTransform(const float* input, size_t rows, size_t cols, float* temp,
                  float* out) {
  FfaTransform(ConstBlock(input, rows, cols), Block(temp, rows, cols),
               Block(out, rows, cols));
}

}  // namespace origami
