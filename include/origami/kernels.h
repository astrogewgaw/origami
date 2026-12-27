#ifndef ORIGAMI_KERNELS_H_
#define ORIGAMI_KERNELS_H_

#include <cstddef>

namespace og {

  /* z = x + y */
  void add(const float* __restrict__ x, const float* __restrict__ y, std::size_t n,
           float* __restrict__ z);

  /* z = x + roll(y, -shift), i.e. z[i] = x[i] + y[(i + shift) % n]. */
  void fused_rollback_add(const float* __restrict__ x, const float* __restrict__ y, std::size_t n,
                          std::size_t shift, float* __restrict__ z);

  /* max_i (x[i] - y[i]) */
  float diff_max(const float* __restrict__ x, const float* __restrict__ y, std::size_t n);

  /*
   * Prefix sum of x over nsum elements, as if x repeated circularly beyond its size.
   * out must have capacity for nsum elements. A double accumulator is used for the
   * first wrap, as in riptide.
   */
  void circular_prefix_sum(const float* __restrict__ x, std::size_t size, std::size_t nsum,
                           float* __restrict__ out);

}  // namespace og

#endif  // ORIGAMI_KERNELS_H_
