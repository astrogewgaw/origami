// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_TIMESERIES_H_
#define ORIGAMI_TIMESERIES_H_

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace origami {

// Observation metadata carried along with a time series.
struct Metadata {
  std::string fname;
  std::string source_name;
  double dm = 0.0;
  double mjd = 0.0;
  double tobs = 0.0;
  double ra_deg = 0.0;   // J2000 right ascension, degrees
  double dec_deg = 0.0;  // J2000 declination, degrees
  bool has_coords = false;
  // Observing band: bottom and top edges in MHz, and number of channels
  double fmin = 0.0;
  double fmax = 0.0;
  size_t nchans = 0;
  bool has_band = false;
};

// A single dedispersed time series.
struct TimeSeries {
  std::vector<float> data;
  double tsamp = 0.0;
  Metadata meta;

  size_t nsamp() const { return data.size(); }
  double length() const { return data.size() * tsamp; }
};

// Subtracts a running median of 'width' seconds, computed with
// FastRunningMedian() using at least 'minpts' points in the window (riptide's
// TimeSeries.deredden()). Throws if a sample is not finite.
void Deredden(std::span<float> data, double tsamp, double width, size_t minpts);

// Normalises to zero mean and unit variance, using double precision statistics.
// Throws if a sample is not finite.
void Normalise(std::span<float> data);

}  // namespace origami

#endif  // ORIGAMI_TIMESERIES_H_
