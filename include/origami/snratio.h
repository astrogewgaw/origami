#ifndef ORIGAMI_SNRATIO_H_
#define ORIGAMI_SNRATIO_H_

#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"

namespace og {

  /* Number of floats of scratch space that snratio() needs for a profile of n bins. */
  std::size_t snratio_scratch_size(std::size_t n, std::span<const std::size_t> widths);

  /*
   * Boxcar S/N of a single profile X of N bins for every trial width, using a boxcar of
   * zero mean and unit square sum. scratch must hold snratio_scratch_size(N, widths) floats;
   * snrs must hold widths.size() floats.
   */
  void snratio(float* __restrict__ snrs, const float* __restrict__ X, std::size_t N,
               std::span<const std::size_t> widths, float stdnoise, float* __restrict__ scratch);

  /* snratio() applied to every row of a block; snrs holds rows * widths.size() floats. */
  void snrblock(float* __restrict__ snrs, ConstBlock block, std::span<const std::size_t> widths,
                float stdnoise, float* __restrict__ scratch);

  /*
   * Boxcar width trials: 1, then w -> max(w + 1, floor(wtsp * w)), up to
   * max(1, floor(ducy_max * nbins)). This is riptide's generate_width_trials().
   */
  std::vector<std::size_t> width_trials(std::size_t nbins, double ducy_max, double wtsp);

}  // namespace og

#endif  // ORIGAMI_SNRATIO_H_
