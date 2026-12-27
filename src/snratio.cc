// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/snratio.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"
#include "origami/downsample.h"
#include "origami/kernels.h"
#include "origami/port.h"

namespace origami {

size_t SnRatioScratchSize(size_t n, std::span<const size_t> widths) {
  const size_t wmax =
      widths.empty() ? 0 : *std::max_element(widths.begin(), widths.end());
  return n + wmax;
}

void SnRatioBlock(float* ORIGAMI_RESTRICT snrs, ConstBlock block,
                  std::span<const size_t> widths, NoiseMoments noise,
                  float* ORIGAMI_RESTRICT scratch) {
  const size_t nbins = block.cols;
  const size_t wmax = *std::max_element(widths.begin(), widths.end());

  // Per width: a boxcar with zero mean and unit square sum, of value +height
  // on the pulse and -base off it, and the noise level of its S/N
  struct Boxcar {
    float swing;  // height + base
    float base;
    double stdnoise;
  };
  std::vector<Boxcar> boxcars;
  boxcars.reserve(widths.size());
  for (const size_t width : widths) {
    const float height =
        std::sqrt((nbins - width) / static_cast<float>(nbins * width));
    const float base = width / static_cast<float>(nbins - width) * height;
    // Lag-1 autocorrelation of the boxcar, which weights the covariance of
    // adjacent bins
    const double a1 = 1.0 - static_cast<double>(nbins) /
                                (static_cast<double>(width) * (nbins - width));
    boxcars.push_back(
        {height + base, base, std::sqrt(noise.var + 2.0 * noise.cov1 * a1)});
  }

  float* cps = scratch;
  for (size_t ii = 0; ii < block.rows; ++ii) {
    CircularPrefixSum(block.Row(ii), nbins, nbins + wmax, cps);
    const float sum = cps[nbins - 1];
    for (size_t iw = 0; iw < widths.size(); ++iw) {
      const Boxcar& boxcar = boxcars[iw];
      const float dmax = DiffMax(cps + widths[iw], cps, nbins);
      snrs[iw] = static_cast<float>((boxcar.swing * dmax - boxcar.base * sum) /
                                    boxcar.stdnoise);
    }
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
