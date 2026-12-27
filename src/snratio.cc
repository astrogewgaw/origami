#include "origami/snratio.h"

#include <algorithm>
#include <cmath>

#include "origami/kernels.h"

namespace og {

  std::size_t snratio_scratch_size(std::size_t n, std::span<const std::size_t> widths) {
    const std::size_t wmax = widths.empty() ? 0 : *std::max_element(widths.begin(), widths.end());
    return n + wmax;
  }

  void snratio(float* __restrict__ snrs, const float* __restrict__ X, std::size_t N,
               std::span<const std::size_t> widths, float stdnoise, float* __restrict__ scratch) {
    const std::size_t wmax = *std::max_element(widths.begin(), widths.end());
    float* cps = scratch;
    circular_prefix_sum(X, N, N + wmax, cps);
    const float sum = cps[N - 1];
    for (std::size_t iw = 0; iw < widths.size(); ++iw) {
      const std::size_t W = widths[iw];
      // Height (+H) and baseline (-B) of a boxcar with zero mean and unit square sum
      const float H = std::sqrt((N - W) / float(N * W));
      const float B = W / float(N - W) * H;
      const float D = diff_max(cps + W, cps, N);
      snrs[iw] = ((H + B) * D - B * sum) / stdnoise;
    }
  }

  void snrblock(float* __restrict__ snrs, ConstBlock block, std::span<const std::size_t> widths,
                float stdnoise, float* __restrict__ scratch) {
    for (std::size_t ii = 0; ii < block.rows; ++ii) {
      snratio(snrs, block.torow(ii), block.cols, widths, stdnoise, scratch);
      snrs += widths.size();
    }
  }

  std::vector<std::size_t> width_trials(std::size_t nbins, double ducy_max, double wtsp) {
    std::vector<std::size_t> widths;
    const auto wmax = static_cast<std::size_t>(std::max(1.0, ducy_max * nbins));
    std::size_t w = 1;
    while (w <= wmax) {
      widths.push_back(w);
      w = static_cast<std::size_t>(std::max(double(w + 1), wtsp * w));
    }
    return widths;
  }

}  // namespace og
