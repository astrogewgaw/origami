#ifndef ORIGAMI_KERNELS_H_
#define ORIGAMI_KERNELS_H_

#include <cstddef>

namespace origami {

  // z = x + y
  void Add(const float* __restrict__ x, const float* __restrict__ y, size_t n,
           float* __restrict__ z);

  // z = x + roll(y, -shift), i.e. z[i] = x[i] + y[(i + shift) % n].
  void FusedRollbackAdd(const float* __restrict__ x, const float* __restrict__ y, size_t n,
                          size_t shift, float* __restrict__ z);

  // max_i (x[i] - y[i])
  float DiffMax(const float* __restrict__ x, const float* __restrict__ y, size_t n);

  // Prefix sum of x over nsum elements, as if x repeated circularly beyond its size.
  // out must have capacity for nsum elements. A double accumulator is used for the
  // first wrap, as in riptide.
  void CircularPrefixSum(const float* __restrict__ x, size_t size, size_t nsum,
                           float* __restrict__ out);

}  // namespace origami

#endif  // ORIGAMI_KERNELS_H_
