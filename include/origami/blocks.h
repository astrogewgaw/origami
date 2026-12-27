#ifndef ORIGAMI_BLOCKS_H_
#define ORIGAMI_BLOCKS_H_

#include <cstddef>
#include <type_traits>

namespace origami {

  // Wraps a pointer to a contiguous, row-major two-dimensional array.
  template <typename T> class BlockTemplate {
  public:
    T* const data;
    const size_t rows;
    const size_t cols;

  public:
    BlockTemplate(T* data, size_t rows, size_t cols)
        : data(data), rows(rows), cols(cols) {}
    size_t nhead() const { return rows >> 1; }
    T* Row(size_t irow) const { return data + irow * cols; }
    BlockTemplate Head() const { return BlockTemplate(data, nhead(), cols); }
    BlockTemplate Tail() const {
      const size_t N = nhead();
      return BlockTemplate(Row(N), rows - N, cols);
    }
    BlockTemplate<std::add_const_t<T>> AsConst() const {
      return BlockTemplate<std::add_const_t<T>>(data, rows, cols);
    }
  };

  typedef BlockTemplate<float> Block;
  typedef BlockTemplate<const float> ConstBlock;

}  // namespace origami

#endif  // ORIGAMI_BLOCKS_H_
