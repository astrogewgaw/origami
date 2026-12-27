#include "origami/downsample.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace og {

  std::size_t downsampled_size(std::size_t n, double f) {
    return static_cast<std::size_t>(std::floor(n / f));
  }

  double downsampled_variance(std::size_t n, double f) {
    const double k = std::round(f);
    const double r = std::abs(f - k);
    const double x = downsampled_size(n, f) * r;
    if (x > 1) return f - 1.0 / 3.0;
    // f is close to an integer: the fractional tail of the window grows from 0 to x
    return k - x + 2.0 / 3.0 * x * x;
  }

  void downsample(const float* __restrict__ in, std::size_t size, double f,
                  float* __restrict__ out) {
    if (!(f > 1.0 && f <= static_cast<double>(size)))
      throw std::invalid_argument("downsampling factor must verify: 1 < f <= size");

    const std::size_t N = size;
    const std::size_t n = downsampled_size(N, f);
    for (std::size_t k = 0; k < n; ++k) {
      const double start = k * f;
      const double end = start + f;
      const auto imin = static_cast<std::size_t>(std::floor(start));
      // When f divides N, end == N for the last output sample: enforce imax < N
      const auto imax = static_cast<std::size_t>(std::min(std::floor(end), N - 1.0));
      const float wmin = static_cast<float>((imin + 1) - start);
      const float wmax = static_cast<float>(end - imax);
      float acc = wmin * in[imin];
      for (std::size_t i = imin + 1; i < imax; ++i) acc += in[i];
      acc += wmax * in[imax];
      out[k] = acc;
    }
  }

}  // namespace og
