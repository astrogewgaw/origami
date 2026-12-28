// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_IO_PRESTO_H_
#define ORIGAMI_IO_PRESTO_H_

#include <string>

#include "origami/timeseries.h"
#include "priwo/presto/inf.h"

namespace origami::presto {

// Metadata of the time series described by the .inf file 'fname', parsed by
// priwo. Throws for artificial data and for bands other than Radio, X-ray and
// Gamma, as riptide does.
Metadata GetMetadata(const priwo::presto::Inf& inf, const std::string& fname);

// Throws unless the .dat file next to the .inf file 'fname' has the size that
// the latter gives.
void CheckData(const priwo::presto::Inf& inf, const std::string& fname);

// Loads the time series described by a .inf file from the .dat file next to it.
// Logs a warning for X-ray and Gamma data, whose noise statistics are not
// Gaussian.
TimeSeries Load(const std::string& inf_fname);

}  // namespace origami::presto

#endif  // ORIGAMI_IO_PRESTO_H_
