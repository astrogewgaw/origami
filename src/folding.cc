// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/folding.h"

#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "origami/downsample.h"

namespace origami {

std::vector<float> Folded::Profile() const {
  std::vector<float> prof(bins, 0.0f);
  for (size_t r = 0; r < rows; ++r) {
    for (size_t b = 0; b < bins; ++b) prof[b] += data[r * bins + b];
  }
  return prof;
}

Folded Fold(std::span<const float> data, double tsamp, double period,
            size_t bins, std::optional<size_t> subints) {
  const double length = data.size() * tsamp;
  if (period > length) {
    throw std::invalid_argument("period exceeds data length");
  }
  const double tbin = period / bins;
  if (!(tbin > tsamp)) {
    throw std::invalid_argument("bin width is shorter than sampling time");
  }
  if (subints) {
    if (*subints < 1) throw std::invalid_argument("subints must be >= 1");
    const double full_periods = length / period;
    if (*subints > full_periods) {
      throw std::invalid_argument(
          "subints (" + std::to_string(*subints) +
          ") exceeds the number of signal periods in the data");
    }
  }

  const double factor = tbin / tsamp;
  std::vector<float> down(DownsampledSize(data.size(), factor));
  Downsample(data.data(), data.size(), factor, down.data());
  const size_t m = down.size() / bins;
  const auto norm = static_cast<float>(std::pow(m * factor, -0.5));

  Folded full{m, bins,
              std::vector<float>(down.begin(), down.begin() + m * bins)};
  for (auto& x : full.data) x *= norm;

  if ((subints && *subints == 1) || m == 1) {
    return Folded{1, bins, full.Profile()};
  }
  if (!subints || *subints == m) return full;

  // Vertical downsampling of every phase bin column by m / subints
  const double vf = static_cast<double>(m) / *subints;
  if (!(vf > 1.0)) throw std::invalid_argument("vertical factor must be > 1");
  if (!(vf < static_cast<double>(m))) {
    throw std::invalid_argument("vertical factor must be < number of rows");
  }
  const size_t rows = DownsampledSize(m, vf);
  Folded out{rows, bins, std::vector<float>(rows * bins)};
  std::vector<float> col(m), dcol(rows);
  for (size_t b = 0; b < bins; ++b) {
    for (size_t r = 0; r < m; ++r) col[r] = full.data[r * bins + b];
    Downsample(col.data(), m, vf, dcol.data());
    for (size_t r = 0; r < rows; ++r) out.data[r * bins + b] = dcol[r];
  }
  return out;
}

}  // namespace origami
