// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_DMSELECT_H_
#define ORIGAMI_DMSELECT_H_

#include <cstddef>
#include <vector>

namespace origami {

// Selects the minimal subset of the available trial DMs between dm_start and
// dm_end such that the pulse broadening caused by DM error stays below
// max(intra-channel smearing, wmin), as riptide's select_dms(). fmin and fmax
// are in MHz, wmin in seconds. Returns the selected DMs in increasing order.
// Throws if no trial DM is in range.
std::vector<double> SelectDms(std::vector<double> trial_dms, double dm_start,
                              double dm_end, double fmin, double fmax,
                              size_t nchans, double wmin);

}  // namespace origami

#endif  // ORIGAMI_DMSELECT_H_
