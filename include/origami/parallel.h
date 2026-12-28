// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_PARALLEL_H_
#define ORIGAMI_PARALLEL_H_

// origami's only use of OpenMP: all parallel loops go through ParallelFor().

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>

namespace origami {

// Exceptions must not escape an OpenMP parallel region (that calls
// std::terminate). Run the body of each iteration through Run(), and call
// Rethrow() after the region: it rethrows the first exception thrown by any
// iteration. Bodies run after an exception are skipped.
class ExceptionCollector {
 public:
  template <typename F>
  void Run(F&& body) noexcept {
    if (failed_) return;
    try {
      body();
    } catch (...) {
      failed_ = true;
      std::scoped_lock lock(mutex_);
      if (!first_) first_ = std::current_exception();
    }
  }

  void Rethrow() const {
    if (first_) std::rethrow_exception(first_);
  }

 private:
  std::atomic<bool> failed_ = false;
  std::mutex mutex_;
  std::exception_ptr first_;
};

// Calls body(i) for every i in [0, n), on up to num_threads threads, in no
// particular order. Once an iteration throws, those that have not started are
// skipped, and the first exception is rethrown.
template <typename Body>
void ParallelFor(size_t n, int num_threads, const Body& body) {
  ExceptionCollector errors;
  const int team = std::max(1, num_threads);
#pragma omp parallel for num_threads(team) schedule(dynamic)
  for (size_t i = 0; i < n; ++i) {
    errors.Run([&] { body(i); });
  }
  errors.Rethrow();
}

// Allows ParallelFor() calls to be nested up to 'levels' deep; deeper ones run
// serially.
inline void SetMaxParallelLevels(int levels) {
  omp_set_max_active_levels(levels);
}

}  // namespace origami

#endif  // ORIGAMI_PARALLEL_H_
