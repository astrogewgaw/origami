#include "origami/io/presto.h"

#include <priwo/presto/dat.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <utility>

#include "origami/coords.h"

namespace og::presto {

  namespace {
    bool is_high_energy(const priwo::presto::Inf& inf) {
      return inf.band == "X-ray" || inf.band == "Gamma";
    }
  }  // namespace

  Metadata metadata(const priwo::presto::Inf& inf, const std::string& fname) {
    if (inf.is_fake())
      throw std::invalid_argument(
          fname + ": reading data generated with PRESTO's makedata is not supported");
    if (inf.band != "Radio" && !is_high_energy(inf))
      throw std::invalid_argument(fname + ": EM band '" + inf.band + "' not supported");

    Metadata md;
    md.fname = std::filesystem::absolute(fname).string();
    md.source_name = inf.object;
    md.dm = inf.dm;
    md.mjd = static_cast<double>(inf.mjd_i) + inf.mjd_f;
    md.tobs = inf.nsamples * inf.dt;
    md.ra_deg = parse_sexagesimal(inf.ra) * 15.0;
    md.dec_deg = parse_sexagesimal(inf.dec);
    md.has_coords = true;
    if (inf.band == "Radio") {
      const double ftop = inf.freq + inf.num_chan * inf.chan_wid;
      md.fmin = std::min(inf.freq, ftop);
      md.fmax = std::max(inf.freq, ftop);
      md.nchans = static_cast<std::size_t>(inf.num_chan);
      md.has_band = true;
    }
    return md;
  }

  TimeSeries load(const std::string& inf_fname) {
    priwo::presto::Dat dat
        = priwo::presto::readdat(std::filesystem::path(inf_fname).replace_extension(".dat"));
    TimeSeries ts;
    ts.meta = metadata(dat.inf, inf_fname);
    ts.data = std::move(dat.data);
    ts.tsamp = dat.inf.dt;
    if (is_high_energy(dat.inf))
      spdlog::warn(
          "{} contains data observed in the high-energy band '{}'. origami is NOT "
          "designed to process low photon count time series, where the background "
          "noise statistics are non-Gaussian. Be VERY careful when interpreting any "
          "search outputs.",
          inf_fname, dat.inf.band);
    return ts;
  }

}  // namespace og::presto
