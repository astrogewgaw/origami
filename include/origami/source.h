// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_SOURCE_H_
#define ORIGAMI_SOURCE_H_

#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "origami/config.h"
#include "origami/timeseries.h"

namespace origami {

// Source of dedispersed time series: either files, or a dedispersed filterbank.
class Source {
 public:
  // Receives the index of a DM trial in dms(), its data (which it may modify),
  // its sampling time, and the number of threads it may use.
  using Callback = std::function<void(size_t, std::span<float>, double, int)>;

  virtual ~Source() = default;

  // Selected DM trials, in increasing order.
  virtual const std::vector<double>& dms() const = 0;
  virtual double tobs_median() const = 0;
  // Edges of the observing band, in MHz.
  virtual double fmin() const = 0;
  virtual double fmax() const = 0;

  // Calls fn for every selected DM, in parallel.
  virtual void ForEach(const Callback& fn, int nthreads) = 0;
  // Loads the (raw) time series of the given selected DMs.
  virtual std::vector<TimeSeries> Load(const std::vector<double>& dms,
                                       int nthreads) = 0;
};

// Opens the input files of a search, inferring their format if the
// configuration does not give it. Throws if the files are unsuitable for the
// configured search.
std::unique_ptr<Source> OpenSource(const std::vector<std::string>& files,
                                   const Config& config);

}  // namespace origami

#endif  // ORIGAMI_SOURCE_H_
