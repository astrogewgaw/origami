// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_DEDISP_H_
#define ORIGAMI_DEDISP_H_

#include <cstddef>
#include <vector>

#include "origami/io/sigproc.h"

namespace origami {

// Trial DMs between dm_min and dm_max from dmt's S/N-loss rule, for a band
// [fmin, fmax] (MHz) of nchans channels sampled every tsamp seconds, and pulses
// of pulse_width seconds.
std::vector<double> GenerateDmGrid(double fmin, double fmax, size_t nchans,
                                   double tsamp, double pulse_width,
                                   double max_snr_loss, double dm_min,
                                   double dm_max);

// Dedispersed time series: one row of nsamp samples per DM trial.
struct DedispersedBlock {
  // Actual DMs of the rows (dmt rounds DMs to integer delays).
  std::vector<double> dms;
  std::vector<float> data;  // row-major, dms.size() x nsamp
  size_t nsamp = 0;
  double tsamp = 0.0;

  const float* Row(size_t i) const { return data.data() + i * nsamp; }
  float* Row(size_t i) { return data.data() + i * nsamp; }
};

// Dedisperses a whole filterbank at the given DMs with dmt's FDMT, after
// summing 'tscrunch' consecutive time samples. The file is streamed through the
// transform in blocks; the leading samples without complete support across the
// band are discarded. Rows that dmt rounds to the same delay are returned once.
// Of max_memory bytes, half is dmt's, which throws if that is too little, and
// an eighth is for the input and output blocks. The result is not counted.
DedispersedBlock Dedisperse(sigproc::FilterbankReader& reader, size_t tscrunch,
                            const std::vector<double>& dms, int nthreads,
                            size_t max_memory);

}  // namespace origami

#endif  // ORIGAMI_DEDISP_H_
