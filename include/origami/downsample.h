// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_DOWNSAMPLE_H_
#define ORIGAMI_DOWNSAMPLE_H_

#include <cstddef>

#include "origami/port.h"

namespace origami {

// Number of output samples after downsampling n samples by a real factor f.
size_t DownsampledSize(size_t n, double f);

// Variance of unit-variance white noise after downsampling n samples by factor
// f.
double DownsampledVariance(size_t n, double f);

// Downsamples by a real-valued factor 1 < f <= size, adding together
// consecutive samples and fractions of samples (riptide's algorithm). out must
// hold DownsampledSize(size, f) floats. Throws std::invalid_argument for an
// invalid factor.
void Downsample(const float* ORIGAMI_RESTRICT in, size_t size, double f,
                float* ORIGAMI_RESTRICT out);

}  // namespace origami

#endif  // ORIGAMI_DOWNSAMPLE_H_
