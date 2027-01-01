// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/snratio.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"
#include "origami/downsample.h"
#include "origami/port.h"

namespace origami {

namespace {
// Profiles are processed kLanes at a time: lane p of a vector belongs to
// profile p. Widths are processed kWidths at a time, so that each prefix sum is
// loaded once for all of them.
constexpr size_t kLanes = 8;
constexpr size_t kWidths = 4;

// Plain arrays of vectors, since GCC makes up to 4x slower code for std::array.
// NOLINTBEGIN(modernize-avoid-c-arrays)

// Transposes an 8 x 8 matrix held in 8 vectors.
void Transpose(Floats8 (&m)[kLanes]) {
  Floats8 a[kLanes], b[kLanes];
  // Interleave pairs of rows, then groups of four, then swap halves
  for (size_t i = 0; i < kLanes; i += 2) {
    a[i] = __builtin_shufflevector(m[i], m[i + 1], 0, 8, 1, 9, 4, 12, 5, 13);
    a[i + 1] =
        __builtin_shufflevector(m[i], m[i + 1], 2, 10, 3, 11, 6, 14, 7, 15);
  }
  for (size_t i = 0; i < kLanes; i += 4) {
    for (size_t k = 0; k < 2; ++k) {
      const Floats8 &x = a[i + k], &y = a[i + k + 2];
      b[i + 2 * k] = __builtin_shufflevector(x, y, 0, 1, 8, 9, 4, 5, 12, 13);
      b[i + 2 * k + 1] =
          __builtin_shufflevector(x, y, 2, 3, 10, 11, 6, 7, 14, 15);
    }
  }
  for (size_t i = 0; i < 4; ++i) {
    m[i] = __builtin_shufflevector(b[i], b[i + 4], 0, 1, 2, 3, 8, 9, 10, 11);
    m[i + 4] =
        __builtin_shufflevector(b[i], b[i + 4], 4, 5, 6, 7, 12, 13, 14, 15);
  }
}

// Prefix sums of kLanes profiles over size + margin bins, as if they repeated
// circularly beyond their size.
template <typename T>
void CircularPrefixSums(const std::array<const T*, kLanes>& profiles,
                        size_t size, size_t margin,
                        PackedFloats8* ORIGAMI_RESTRICT out) {
  Floats8 acc = {};
  for (size_t j = 0; j < size; j += kLanes) {
    const size_t n = std::min(kLanes, size - j);
    Floats8 bins[kLanes];
    for (size_t p = 0; p < kLanes; ++p) {
      if (n == kLanes) {
        Load8(profiles[p] + j, bins[p]);
      } else {
        std::array<T, kLanes> last = {};
        std::copy_n(profiles[p] + j, n, last.data());
        Load8(last.data(), bins[p]);
      }
    }
    Transpose(bins);
    for (size_t k = 0; k < n; ++k) {
      acc += bins[k];
      out[j + k].v = acc;
    }
  }
  for (size_t j = 0; j < margin; ++j) out[size + j].v = out[j].v + acc;
}

// For each width, the largest boxcar sum of every profile over phase.
void MaxBoxcarSums(const PackedFloats8* cps, size_t size,
                   const std::array<size_t, kWidths>& widths,
                   Floats8 (&best)[kWidths]) {
  for (size_t u = 0; u < kWidths; ++u) best[u] = cps[widths[u]].v - cps[0].v;
  for (size_t j = 1; j < size; ++j) {
    for (size_t u = 0; u < kWidths; ++u) {
      const Floats8 sum = cps[j + widths[u]].v - cps[j].v;
      best[u] = sum > best[u] ? sum : best[u];
    }
  }
}
}  // namespace

template <typename T>
void SnRatioBlock(float* ORIGAMI_RESTRICT snrs, BlockTemplate<const T> block,
                  std::span<const size_t> widths, NoiseMoments noise) {
  const size_t nbins = block.cols;
  const size_t nw = widths.size();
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

  std::vector<PackedFloats8> cps(nbins + wmax);
  for (size_t row = 0; row < block.rows; row += kLanes) {
    // Spare lanes repeat the last profile, and spare widths the last width;
    // their results are not used
    const size_t nrows = std::min(kLanes, block.rows - row);
    std::array<const T*, kLanes> profiles = {};
    for (size_t p = 0; p < kLanes; ++p) {
      profiles[p] = block.Row(row + std::min(p, nrows - 1));
    }
    CircularPrefixSums(profiles, nbins, wmax, cps.data());
    const Floats8 sum = cps[nbins - 1].v;

    for (size_t first = 0; first < nw; first += kWidths) {
      const size_t count = std::min(kWidths, nw - first);
      std::array<size_t, kWidths> group = {};
      for (size_t u = 0; u < kWidths; ++u) {
        group[u] = widths[first + std::min(u, count - 1)];
      }
      Floats8 best[kWidths];
      MaxBoxcarSums(cps.data(), nbins, group, best);
      for (size_t u = 0; u < count; ++u) {
        const Boxcar& boxcar = boxcars[first + u];
        for (size_t p = 0; p < nrows; ++p) {
          snrs[(row + p) * nw + first + u] = static_cast<float>(
              (boxcar.swing * best[u][p] - boxcar.base * sum[p]) /
              boxcar.stdnoise);
        }
      }
    }
  }
}

template void SnRatioBlock(float*, BlockTemplate<const float>,
                           std::span<const size_t>, NoiseMoments);
template void SnRatioBlock(float*, BlockTemplate<const Half>,
                           std::span<const size_t>, NoiseMoments);

// NOLINTEND(modernize-avoid-c-arrays)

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
