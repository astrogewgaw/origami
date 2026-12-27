// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_BLOCKS_H_
#define ORIGAMI_BLOCKS_H_

#include <cstddef>
#include <type_traits>

namespace origami {

// Wraps a pointer to a contiguous, row-major two-dimensional array.
template <typename T>
struct BlockTemplate {
  T* const data;
  const size_t rows;
  const size_t cols;

  BlockTemplate(T* data, size_t rows, size_t cols)
      : data(data), rows(rows), cols(cols) {}
  size_t nhead() const { return rows >> 1; }
  T* Row(size_t irow) const { return data + irow * cols; }
  BlockTemplate Head() const { return BlockTemplate(data, nhead(), cols); }
  BlockTemplate Tail() const {
    const size_t n = nhead();
    return BlockTemplate(Row(n), rows - n, cols);
  }
  BlockTemplate<std::add_const_t<T>> AsConst() const {
    return BlockTemplate<std::add_const_t<T>>(data, rows, cols);
  }
};

using Block = BlockTemplate<float>;
using ConstBlock = BlockTemplate<const float>;

}  // namespace origami

#endif  // ORIGAMI_BLOCKS_H_
