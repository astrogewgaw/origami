// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_FOLDING_H_
#define ORIGAMI_FOLDING_H_

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace origami {

// Folded data: a (rows x bins) row-major array of sub-integrations.
struct Folded {
  size_t rows = 0;
  size_t bins = 0;
  std::vector<float> data;

  // Sum of all sub-integrations.
  std::vector<float> Profile() const;
};

// Folds a time series at the given period (seconds) into 'bins' phase bins, as
// riptide's fold(): the data are downsampled so that one sample is one phase
// bin, normalised by (m * factor)^-0.5 where m is the number of full periods,
// then grouped into 'subints' sub-integrations (all m periods if subints is
// empty). Throws std::invalid_argument if the data cannot be folded with those
// parameters.
Folded Fold(std::span<const float> data, double tsamp, double period,
            size_t bins, std::optional<size_t> subints);

}  // namespace origami

#endif  // ORIGAMI_FOLDING_H_
