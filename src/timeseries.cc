// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/timeseries.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "origami/running_median.h"

namespace origami {

namespace {
// A single NaN or infinity would spread to the whole series.
void CheckFinite(std::span<const float> data) {
  if (!std::all_of(data.begin(), data.end(),
                   [](float x) { return std::isfinite(x); })) {
    throw std::invalid_argument("the data contain NaN or infinite samples");
  }
}
}  // namespace

void Deredden(std::span<float> data, double tsamp, double width,
              size_t minpts) {
  CheckFinite(data);
  // Round half to even, as Python does
  const auto width_samples = static_cast<size_t>(std::nearbyint(width / tsamp));
  const std::vector<double> rmed =
      FastRunningMedian(data, width_samples, minpts);
  for (size_t i = 0; i < data.size(); ++i) {
    data[i] = static_cast<float>(data[i] - rmed[i]);
  }
}

void Normalise(std::span<float> data) {
  CheckFinite(data);
  const size_t n = data.size();
  double mean = 0.0;
  for (const float x : data) mean += x;
  mean /= n;
  double var = 0.0;
  for (const float x : data) {
    const double d = x - mean;
    var += d * d;
  }
  var /= n;
  const double norm = std::sqrt(var);
  for (auto& x : data) x = static_cast<float>((x - mean) / norm);
}

}  // namespace origami
