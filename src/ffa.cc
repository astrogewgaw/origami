#include "origami/ffa.h"

#include <cstring>

#include "origami/kernels.h"

namespace og {

  namespace {
    void merge(ConstBlock thead, ConstBlock ttail, Block out) {
      const std::size_t m = out.rows;
      const std::size_t p = out.cols;
      const float kh = (thead.rows - 1.0f) / (m - 1.0f);
      const float kt = (ttail.rows - 1.0f) / (m - 1.0f);
      for (std::size_t s = 0; s < m; ++s) {
        const std::size_t h = static_cast<std::size_t>(kh * s + 0.5f);
        const std::size_t t = static_cast<std::size_t>(kt * s + 0.5f);
        const std::size_t b = s - (h + t);
        fused_rollback_add(thead.torow(h), ttail.torow(t), p, h + b, out.torow(s));
      }
    }
  }  // namespace

  void ffa_transform(ConstBlock input, Block temp, Block out) {
    const std::size_t m = input.rows;
    const std::size_t p = input.cols;
    if (m == 2) {
      add(input.torow(0), input.torow(1), p, out.torow(0));
      fused_rollback_add(input.torow(0), input.torow(1), p, 1, out.torow(1));
      return;
    }
    if (m == 1) {
      std::memcpy(out.data, input.data, p * sizeof(float));
      return;
    }
    // The halves are transformed into temp, using the matching halves of out as scratch.
    ffa_transform(input.head(), out.head(), temp.head());
    ffa_transform(input.tail(), out.tail(), temp.tail());
    merge(temp.head().asconst(), temp.tail().asconst(), out);
  }

  void ffa_transform(const float* input, std::size_t rows, std::size_t cols, float* temp,
                     float* out) {
    ffa_transform(ConstBlock(input, rows, cols), Block(temp, rows, cols), Block(out, rows, cols));
  }

}  // namespace og
