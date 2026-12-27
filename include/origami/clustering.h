// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_CLUSTERING_H_
#define ORIGAMI_CLUSTERING_H_

#include <cstddef>
#include <span>
#include <vector>

namespace origami {

// One-dimensional friends-of-friends clustering (riptide's cluster1d()): two
// points are in the same cluster if they are within a distance r of each other.
// Returns clusters as lists of indices into x. If already_sorted, x must be
// monotonic (increasing or decreasing).
std::vector<std::vector<size_t>> Cluster1d(std::span<const double> x, double r,
                                           bool already_sorted = false);

}  // namespace origami

#endif  // ORIGAMI_CLUSTERING_H_
