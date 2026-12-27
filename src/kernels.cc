#include "origami/kernels.h"

#include <algorithm>

namespace og {

  void add(const float* __restrict__ x, const float* __restrict__ y, std::size_t n,
           float* __restrict__ z) {
    for (std::size_t i = 0; i < n; ++i) z[i] = x[i] + y[i];
  }

  void fused_rollback_add(const float* __restrict__ x, const float* __restrict__ y, std::size_t n,
                          std::size_t shift, float* __restrict__ z) {
    const std::size_t p = shift % n;
    const std::size_t q = n - p;
    add(x, y + p, q, z);
    add(x + q, y, p, z + q);
  }

  float diff_max(const float* __restrict__ x, const float* __restrict__ y, std::size_t n) {
    float dmax = x[0] - y[0];
    for (std::size_t i = 1; i < n; ++i) {
      const float d = x[i] - y[i];
      dmax = d > dmax ? d : dmax;
    }
    return dmax;
  }

  void circular_prefix_sum(const float* __restrict__ x, std::size_t size, std::size_t nsum,
                           float* __restrict__ out) {
    double acc = 0.0;
    const std::size_t jmax = std::min(size, nsum);
    for (std::size_t j = 0; j < jmax; ++j) {
      acc += x[j];
      out[j] = static_cast<float>(acc);
    }
    if (nsum <= size) return;

    const float sumx = static_cast<float>(acc);
    const std::size_t q = nsum / size;  // number of full wraps
    const std::size_t r = nsum % size;  // elements beyond the last full wrap
    for (std::size_t i = 1; i < q; ++i) {
      float* dst = out + i * size;
      const float offset = i * sumx;
      for (std::size_t j = 0; j < size; ++j) dst[j] = out[j] + offset;
    }
    float* dst = out + q * size;
    const float offset = q * sumx;
    for (std::size_t j = 0; j < r; ++j) dst[j] = out[j] + offset;
  }

}  // namespace og
