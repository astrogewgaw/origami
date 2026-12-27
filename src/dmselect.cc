// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/dmselect.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "origami/harmonics.h"
#include "spdlog/spdlog.h"

namespace origami {

std::vector<double> SelectDms(std::vector<double> trial_dms, double dm_start,
                              double dm_end, double fmin, double fmax,
                              size_t nchans, double wmin) {
  std::erase_if(trial_dms,
                [&](double dm) { return !(dm >= dm_start && dm <= dm_end); });
  std::sort(trial_dms.begin(), trial_dms.end());
  const size_t n = trial_dms.size();
  if (n == 0) {
    throw std::invalid_argument("no trial DMs between " +
                                std::to_string(dm_start) + " and " +
                                std::to_string(dm_end));
  }

  const double kdisp =
      kDispersionConstant * (std::pow(fmin, -2) - std::pow(fmax, -2));
  const double cw = (fmax - fmin) / nchans;
  const double fmid = (fmax + fmin) / 2.0;
  const double ksmear = kDispersionConstant * (std::pow(fmid - cw / 2, -2) -
                                               std::pow(fmid + cw / 2, -2));
  std::vector<double> radii(n);
  for (size_t i = 0; i < n; ++i) {
    radii[i] = std::max(wmin, ksmear * trial_dms[i]) / kdisp;
  }

  auto dm_gap = [&](size_t i, size_t j) {
    return (trial_dms[j] - radii[j]) - (trial_dms[i] + radii[i]);
  };
  auto largest_in_range = [&](size_t i) {
    size_t j = i;
    for (; j < n; ++j) {
      if (dm_gap(i, j) > 0) return std::max(j - 1, i + 1);
    }
    return std::max(n - 1, i + 1);
  };

  size_t icur = 0;
  std::vector<double> selected{trial_dms[icur]};
  while (true) {
    const size_t inext = largest_in_range(icur);
    if (inext >= n) break;
    if (inext == icur + 1 && dm_gap(icur, inext) > 0) {
      spdlog::warn(
          "The step from trial DM {:.4f} should not exceed {:.4f}, but the "
          "next "
          "available trial DM lies farther, at {:.4f}",
          trial_dms[icur], 2 * radii[icur], trial_dms[inext]);
    }
    selected.push_back(trial_dms[inext]);
    icur = inext;
  }
  return selected;
}

}  // namespace origami
