#ifndef ORIGAMI_BLOCKS_H_
#define ORIGAMI_BLOCKS_H_

#include <cstddef>
#include <type_traits>

namespace og {

  /* Wraps a pointer to a contiguous, row-major two-dimensional array. */
  template <typename T> class BlockTemplate {
  public:
    T* const data;
    const std::size_t rows;
    const std::size_t cols;

  public:
    BlockTemplate(T* data, std::size_t rows, std::size_t cols)
        : data(data), rows(rows), cols(cols) {}
    std::size_t nhead() const { return rows >> 1; }
    T* torow(std::size_t irow) const { return data + irow * cols; }
    BlockTemplate head() const { return BlockTemplate(data, nhead(), cols); }
    BlockTemplate tail() const {
      const std::size_t N = nhead();
      return BlockTemplate(torow(N), rows - N, cols);
    }
    BlockTemplate<std::add_const_t<T>> asconst() const {
      return BlockTemplate<std::add_const_t<T>>(data, rows, cols);
    }
  };

  typedef BlockTemplate<float> Block;
  typedef BlockTemplate<const float> ConstBlock;

}  // namespace og

#endif  // ORIGAMI_BLOCKS_H_
