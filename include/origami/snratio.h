// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_SNRATIO_H_
#define ORIGAMI_SNRATIO_H_

#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"
#include "origami/port.h"

namespace origami {

// Number of floats of scratch space that SnRatio() needs for a profile of n
// bins.
size_t SnRatioScratchSize(size_t n, std::span<const size_t> widths);

// Boxcar S/nbins of a single profile profile of nbins bins for every trial
// width, using a boxcar of zero mean and unit square sum. scratch must hold
// SnRatioScratchSize(nbins, widths) floats; snrs must hold widths.size()
// floats.
void SnRatio(float* ORIGAMI_RESTRICT snrs,
             const float* ORIGAMI_RESTRICT profile, size_t nbins,
             std::span<const size_t> widths, float stdnoise,
             float* ORIGAMI_RESTRICT scratch);

// SnRatio() applied to every row of a block; snrs holds rows * widths.size()
// floats.
void SnRatioBlock(float* ORIGAMI_RESTRICT snrs, ConstBlock block,
                  std::span<const size_t> widths, float stdnoise,
                  float* ORIGAMI_RESTRICT scratch);

// Boxcar width trials: 1, then w -> max(w + 1, floor(wtsp * w)), up to max(1,
// floor(ducy_max * nbins)). This is riptide's generate_width_trials().
std::vector<size_t> WidthTrials(size_t nbins, double ducy_max, double wtsp);

}  // namespace origami

#endif  // ORIGAMI_SNRATIO_H_
