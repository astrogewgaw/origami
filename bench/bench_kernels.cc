// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

// In-process timings of origami's kernels, for comparison with riptide's
// (bench_riptide.py).
//
//   origami_bench <kernel> <input.npy> <tsamp> <repeats> [threads]
//
// kernel is one of: ffa (input is a 2D array), periodogram, running_median,
// search. Prints one JSON object: {"kernel": ..., "times": [seconds, ...]}.
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

#include "origami/config.h"
#include "origami/ffa.h"
#include "origami/io/npy.h"
#include "origami/periodogram.h"
#include "origami/pipeline.h"
#include "origami/running_median.h"

namespace {
// Config A's search ranges (riptide's tests/pipeline_config_A.yml)
origami::Config ConfigA() {
  origami::Config c;
  origami::SearchRange medium, slow;
  medium.ffa_search = {0.5, 4.0, 480, 520, 0.2, 1.5};
  medium.find_peaks.smin = 7.0;
  slow.ffa_search = {4.0, 120.0, 960, 1040, 0.2, 1.5};
  slow.find_peaks.smin = 7.0;
  c.ranges = {medium, slow};
  return c;
}
}  // namespace

int main(int argc, char* argv[]) {
  if (argc < 5) {
    std::fprintf(stderr,
                 "usage: %s <kernel> <input.npy> <tsamp> <repeats> [threads]\n",
                 argv[0]);
    return 1;
  }
  const std::string kernel = argv[1];
  const origami::npy::Array arr = origami::npy::Load(argv[2]);
  const double tsamp = std::stod(argv[3]);
  const int repeats = std::stoi(argv[4]);
  const int threads = argc > 5 ? std::stoi(argv[5]) : 1;
  const std::vector<float> input = arr.As<float>();
  const origami::Config cfg = ConfigA();

  // Output buffers are allocated once, outside the timed region
  std::vector<float> temp(input.size()), out(input.size());

  std::vector<double> times;
  for (int r = 0; r < repeats; ++r) {
    std::vector<float> data = input;
    const auto t0 = std::chrono::steady_clock::now();
    if (kernel == "ffa") {
      const size_t m = arr.shape.at(0), p = arr.shape.at(1);
      origami::FfaTransform(data.data(), m, p, temp.data(), out.data());
    } else if (kernel == "periodogram") {
      for (const auto& rng : cfg.ranges) {
        origami::ComputePeriodogram(data, tsamp, rng.ffa_search, threads);
      }
    } else if (kernel == "running_median") {
      origami::RunningMedian(data, 101, out);
    } else if (kernel == "search") {
      origami::SearchTimeSeries(data, tsamp, 0.0, cfg, threads);
    } else {
      std::fprintf(stderr, "unknown kernel %s\n", kernel.c_str());
      return 1;
    }
    times.push_back(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count());
  }
  std::printf("{\"kernel\": \"%s\", \"times\": [", kernel.c_str());
  for (size_t i = 0; i < times.size(); ++i) {
    std::printf(i ? ", %.9f" : "%.9f", times[i]);
  }
  std::printf("]}\n");
  return 0;
}
