// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_RUNNING_MEDIAN_H_
#define ORIGAMI_RUNNING_MEDIAN_H_

#include <cstddef>
#include <span>
#include <vector>

namespace origami {

// Exact running median with an odd window width < data.size(). Both ends of the
// data are padded with their edge values, as in riptide. out must hold
// data.size() elements.
//
// Unlike riptide (copy + quickselect per sample, O(width) with a large
// constant), the window is kept sorted and updated with a binary search and a
// single memmove.
void RunningMedian(std::span<const float> data, size_t width,
                   std::span<float> out);

// Approximate running median for large windows (riptide's fast_running_median):
// average the data by blocks of int(width / min_points) samples, take the exact
// running median with a window of min_points samples, and linearly interpolate
// back to full resolution. min_points must be odd.
std::vector<double> FastRunningMedian(std::span<const float> data, size_t width,
                                      size_t min_points);

}  // namespace origami

#endif  // ORIGAMI_RUNNING_MEDIAN_H_
