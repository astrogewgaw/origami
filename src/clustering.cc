// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/clustering.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <span>
#include <vector>

namespace origami {

std::vector<std::vector<size_t>> Cluster1d(std::span<const double> x, double r,
                                           bool already_sorted) {
  std::vector<std::vector<size_t>> clusters;
  const size_t n = x.size();
  if (n == 0) return clusters;

  std::vector<size_t> indices(n);
  std::iota(indices.begin(), indices.end(), 0);
  if (!already_sorted) {
    std::stable_sort(indices.begin(), indices.end(),
                     [&](size_t a, size_t b) { return x[a] < x[b]; });
  }

  size_t start = 0;
  for (size_t i = 1; i <= n; ++i) {
    if (i == n || std::abs(x[indices[i]] - x[indices[i - 1]]) > r) {
      clusters.emplace_back(indices.begin() + start, indices.begin() + i);
      start = i;
    }
  }
  return clusters;
}

}  // namespace origami
