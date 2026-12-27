// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/downsample.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "origami/port.h"

namespace origami {

size_t DownsampledSize(size_t n, double f) {
  return static_cast<size_t>(std::floor(n / f));
}

double DownsampledVariance(size_t n, double f) {
  const double k = std::round(f);
  const double r = std::abs(f - k);
  const double x = DownsampledSize(n, f) * r;
  if (x > 1) return f - 1.0 / 3.0;
  // f is close to an integer: the fractional tail of the window grows from 0 to
  // x
  return k - x + 2.0 / 3.0 * x * x;
}

void Downsample(const float* ORIGAMI_RESTRICT in, size_t size, double f,
                float* ORIGAMI_RESTRICT out) {
  if (!(f > 1.0 && f <= static_cast<double>(size))) {
    throw std::invalid_argument(
        "downsampling factor must verify: 1 < f <= size");
  }

  const size_t n = DownsampledSize(size, f);
  for (size_t k = 0; k < n; ++k) {
    const double start = k * f;
    const double end = start + f;
    const auto imin = static_cast<size_t>(std::floor(start));
    // When f divides size, end == size for the last output sample: enforce imax
    // < size
    const auto imax =
        static_cast<size_t>(std::min(std::floor(end), size - 1.0));
    const auto wmin = static_cast<float>((imin + 1) - start);
    const auto wmax = static_cast<float>(end - imax);
    float acc = wmin * in[imin];
    for (size_t i = imin + 1; i < imax; ++i) acc += in[i];
    acc += wmax * in[imax];
    out[k] = acc;
  }
}

}  // namespace origami
