// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/downsample.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "origami/port.h"

namespace origami {

size_t DownsampledSize(size_t n, double f) {
  return static_cast<size_t>(std::floor(n / f));
}

namespace {
constexpr size_t kMaxDenominator = 1000;

// A factor counts as rational only while the drift stays below this value,
// which riptide chose empirically.
constexpr double kMaxDrift = 0.2;

// The irreducible fraction p/q closest to f, with q <= kMaxDenominator.
std::pair<size_t, size_t> ClosestFraction(double f) {
  auto best_p = static_cast<size_t>(std::round(f));
  size_t best_q = 1;
  double best_error = std::abs(f - static_cast<double>(best_p));
  for (size_t q = 1; q <= kMaxDenominator; ++q) {
    const auto p = static_cast<size_t>(std::round(f * q));
    const double error = std::abs(f - static_cast<double>(p) / q);
    if (error < best_error) {
      const size_t divisor = std::gcd(p, q);
      best_p = p / divisor;
      best_q = q / divisor;
      best_error = error;
    }
  }
  return {best_p, best_q};
}
}  // namespace

NoiseMoments DownsampledNoiseMoments(size_t n, double f) {
  const size_t nout = DownsampledSize(n, f);
  const auto [p, q] = ClosestFraction(f);
  // How far the window edges drift, over the whole output, from the q phases
  // they would cycle through if f were exactly p/q
  const double drift =
      static_cast<double>(nout) * q * std::abs(f - static_cast<double>(p) / q);
  if (q == 1 && drift < 1.0) {
    return {f - drift + 2.0 / 3.0 * drift * drift,
            drift / 2.0 - drift * drift / 3.0};
  }
  if (drift < kMaxDrift) {
    const double q2 = static_cast<double>(q) * q;
    return {f - 1.0 / 3.0 + 1.0 / (3.0 * q2), 1.0 / 6.0 - 1.0 / (6.0 * q2)};
  }
  return {f - 1.0 / 3.0, 1.0 / 6.0};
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
