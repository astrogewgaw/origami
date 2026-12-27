// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/snratio.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"
#include "origami/kernels.h"
#include "origami/port.h"

namespace origami {

size_t SnRatioScratchSize(size_t n, std::span<const size_t> widths) {
  const size_t wmax =
      widths.empty() ? 0 : *std::max_element(widths.begin(), widths.end());
  return n + wmax;
}

void SnRatio(float* ORIGAMI_RESTRICT snrs,
             const float* ORIGAMI_RESTRICT profile, size_t nbins,
             std::span<const size_t> widths, float stdnoise,
             float* ORIGAMI_RESTRICT scratch) {
  const size_t wmax = *std::max_element(widths.begin(), widths.end());
  float* cps = scratch;
  CircularPrefixSum(profile, nbins, nbins + wmax, cps);
  const float sum = cps[nbins - 1];
  for (size_t iw = 0; iw < widths.size(); ++iw) {
    const size_t width = widths[iw];
    // Height (+height) and baseline (-base) of a boxcar with zero mean and unit
    // square sum
    const float height =
        std::sqrt((nbins - width) / static_cast<float>(nbins * width));
    const float base = width / static_cast<float>(nbins - width) * height;
    const float dmax = DiffMax(cps + width, cps, nbins);
    snrs[iw] = ((height + base) * dmax - base * sum) / stdnoise;
  }
}

void SnRatioBlock(float* ORIGAMI_RESTRICT snrs, ConstBlock block,
                  std::span<const size_t> widths, float stdnoise,
                  float* ORIGAMI_RESTRICT scratch) {
  for (size_t ii = 0; ii < block.rows; ++ii) {
    SnRatio(snrs, block.Row(ii), block.cols, widths, stdnoise, scratch);
    snrs += widths.size();
  }
}

std::vector<size_t> WidthTrials(size_t nbins, double ducy_max, double wtsp) {
  std::vector<size_t> widths;
  const auto wmax = static_cast<size_t>(std::max(1.0, ducy_max * nbins));
  size_t w = 1;
  while (w <= wmax) {
    widths.push_back(w);
    w = static_cast<size_t>(std::max(static_cast<double>(w + 1), wtsp * w));
  }
  return widths;
}

}  // namespace origami
