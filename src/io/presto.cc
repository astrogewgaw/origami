// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/io/presto.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>

#include "origami/coords.h"
#include "origami/timeseries.h"
#include "priwo/presto/dat.h"
#include "priwo/presto/inf.h"
#include "spdlog/spdlog.h"

namespace origami::presto {

namespace {
bool IsHighEnergy(const priwo::presto::Inf& inf) {
  return inf.band == "X-ray" || inf.band == "Gamma";
}
}  // namespace

Metadata GetMetadata(const priwo::presto::Inf& inf, const std::string& fname) {
  if (inf.is_fake()) {
    throw std::invalid_argument(
        fname +
        ": reading data generated with PRESTO's makedata is not supported");
  }
  if (inf.band != "Radio" && !IsHighEnergy(inf)) {
    throw std::invalid_argument(fname + ": EM band '" + inf.band +
                                "' not supported");
  }

  Metadata md;
  md.fname = std::filesystem::absolute(fname).string();
  md.source_name = inf.object;
  md.dm = inf.dm;
  md.mjd = static_cast<double>(inf.mjd_i) + inf.mjd_f;
  md.tobs = inf.nsamples * inf.dt;
  md.ra_deg = ParseSexagesimal(inf.ra) * 15.0;
  md.dec_deg = ParseSexagesimal(inf.dec);
  md.has_coords = true;
  if (inf.band == "Radio") {
    const double ftop = inf.freq + inf.num_chan * inf.chan_wid;
    md.fmin = std::min(inf.freq, ftop);
    md.fmax = std::max(inf.freq, ftop);
    md.nchans = static_cast<size_t>(inf.num_chan);
    md.has_band = true;
  }
  return md;
}

void CheckData(const priwo::presto::Inf& inf, const std::string& fname) {
  const auto dat = std::filesystem::path(fname).replace_extension(".dat");
  const auto size = std::filesystem::file_size(dat);
  if (size != inf.nsamples * sizeof(float)) {
    throw std::invalid_argument(dat.string() + " has " + std::to_string(size) +
                                " bytes, but its .inf file says " +
                                std::to_string(inf.nsamples) +
                                " samples of 4 bytes");
  }
}

TimeSeries Load(const std::string& inf_fname) {
  priwo::presto::Dat dat = priwo::presto::readdat(
      std::filesystem::path(inf_fname).replace_extension(".dat"));
  TimeSeries ts;
  ts.meta = GetMetadata(dat.inf, inf_fname);
  ts.data = std::move(dat.data);
  ts.tsamp = dat.inf.dt;
  if (IsHighEnergy(dat.inf)) {
    spdlog::warn(
        "{} contains data observed in the high-energy band '{}'. origami is "
        "NOT "
        "designed to process low photon count time series, where the "
        "background "
        "noise statistics are non-Gaussian. Be VERY careful when interpreting "
        "any "
        "search outputs.",
        inf_fname, dat.inf.band);
  }
  return ts;
}

}  // namespace origami::presto
