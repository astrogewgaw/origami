#ifndef ORIGAMI_FFA_H_
#define ORIGAMI_FFA_H_

#include <cstddef>

#include "origami/blocks.h"

namespace og {

  /*
   * FFA transform of a (rows x cols) block, as implemented in riptide. temp and out must
   * both have the same shape as the input; the result is written to out.
   */
  void ffa_transform(ConstBlock input, Block temp, Block out);

  /* Convenience overload working on raw row-major buffers of rows * cols floats. */
  void ffa_transform(const float* input, std::size_t rows, std::size_t cols, float* temp,
                     float* out);

}  // namespace og

#endif  // ORIGAMI_FFA_H_
