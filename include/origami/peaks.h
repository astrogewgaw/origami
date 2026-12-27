// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_PEAKS_H_
#define ORIGAMI_PEAKS_H_

#include <cstddef>
#include <vector>

#include "origami/periodogram.h"

namespace origami {

// A significant peak in a periodogram.
struct Peak {
  double period = 0.0;
  double freq = 0.0;
  size_t width = 0;   // boxcar width, in phase bins
  double ducy = 0.0;  // duty cycle: width / foldbins
  size_t iw = 0;      // width trial index
  size_t ip = 0;      // period trial index
  double snr = 0.0;
  double dm = 0.0;
};

// Parameters of the peak detection (riptide's find_peaks()).
struct PeakParams {
  double smin = 6.0;
  double segwidth = 5.0;
  double nstd = 6.0;
  size_t minseg = 10;
  double polydeg = 2.0;
  double clrad = 0.1;
};

// Finds the significant peaks of a periodogram with a dynamic S/N threshold,
// fitted as a polynomial in log(f) to segment statistics, separately for each
// width trial. Peaks are returned in decreasing S/N order.
std::vector<Peak> FindPeaks(const Periodogram& pgram, const PeakParams& params);

}  // namespace origami

#endif  // ORIGAMI_PEAKS_H_
