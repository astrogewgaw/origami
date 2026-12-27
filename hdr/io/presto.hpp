#ifndef ORIGAMI_IO_PRESTO_HPP
#define ORIGAMI_IO_PRESTO_HPP

#include <priwo/presto/inf.h>

#include <string>

#include "timeseries.hpp"

namespace og::presto {

  // Metadata of the time series described by the .inf file 'fname', parsed by priwo. Throws
  // for artificial data and for bands other than Radio, X-ray and Gamma, as riptide does.
  Metadata metadata(const priwo::presto::Inf& inf, const std::string& fname);

  // Loads the time series described by a .inf file from the .dat file next to it. Logs a
  // warning for X-ray and Gamma data, whose noise statistics are not Gaussian.
  TimeSeries load(const std::string& inf_fname);

}  // namespace og::presto

#endif
