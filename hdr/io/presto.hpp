#ifndef ORIGAMI_IO_PRESTO_HPP
#define ORIGAMI_IO_PRESTO_HPP

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "timeseries.hpp"

namespace og::presto {

  /* Contents of a PRESTO .inf file. */
  struct Inf {
    std::string fname;  // path to the .inf file
    std::string basename, telescope, instrument, source_name, raj, decj, observer, analyst;
    double mjd = 0.0;
    bool barycentered = false;
    std::size_t nsamp = 0;
    double tsamp = 0.0;
    bool breaks = false;
    std::vector<std::pair<long, long>> onoff_pairs;
    std::string em_band;
    // Radio band
    double fov_arcsec = 0.0, dm = 0.0, fbot = 0.0, bandwidth = 0.0, cbw = 0.0;
    std::size_t nchan = 0;
    // X-ray and Gamma bands
    double central_energy_kev = 0.0, energy_bandpass_kev = 0.0;

    /* Path to the associated .dat file. */
    std::string data_fname() const;
  };

  /* Parse a .inf file the way riptide does: values follow an '=' at column 40. */
  Inf read_inf(const std::string& fname);

  /* Metadata of the time series described by a .inf file. */
  Metadata metadata(const Inf& inf);

  /*
   * Load the time series described by a .inf file from its .dat file (float32). Logs a
   * warning for X-ray and Gamma data, whose noise statistics are not Gaussian.
   */
  TimeSeries load(const std::string& inf_fname);

}  // namespace og::presto

#endif
