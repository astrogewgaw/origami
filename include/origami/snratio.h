// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_SNRATIO_H_
#define ORIGAMI_SNRATIO_H_

#include <cstddef>
#include <span>
#include <vector>

#include "origami/blocks.h"
#include "origami/downsample.h"
#include "origami/port.h"

namespace origami {

// Number of floats of scratch space that SnRatioBlock() needs for profiles of n
// bins.
size_t SnRatioScratchSize(size_t n, std::span<const size_t> widths);

// S/N of every profile (row) of a block for each boxcar width, maximised over
// phase. 'noise' describes the noise in the profiles' bins. snrs must hold
// rows * widths.size() floats, and scratch SnRatioScratchSize() floats.
void SnRatioBlock(float* ORIGAMI_RESTRICT snrs, ConstBlock block,
                  std::span<const size_t> widths, NoiseMoments noise,
                  float* ORIGAMI_RESTRICT scratch);

// Boxcar width trials: 1, then w -> max(w + 1, floor(wtsp * w)), up to max(1,
// floor(ducy_max * nbins)). This is riptide's generate_width_trials().
std::vector<size_t> WidthTrials(size_t nbins, double ducy_max, double wtsp);

}  // namespace origami

#endif  // ORIGAMI_SNRATIO_H_
