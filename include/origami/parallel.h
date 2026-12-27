#ifndef ORIGAMI_PARALLEL_H_
#define ORIGAMI_PARALLEL_H_

// origami's only use of OpenMP: all parallel loops go through ParallelFor().

#include <omp.h>

#include <cstddef>
#include <exception>
#include <mutex>

namespace origami {

// Exceptions must not escape an OpenMP parallel region (that calls std::terminate). Run the
// body of each iteration through Run(), and call Rethrow() after the region: it rethrows the
// first exception thrown by any iteration.
class ExceptionCollector {
 public:
  template <typename F>
  void Run(F&& body) noexcept {
    try {
      body();
    } catch (...) {
      std::lock_guard lock(mutex_);
      if (!first_) first_ = std::current_exception();
    }
  }

  void Rethrow() const {
    if (first_) std::rethrow_exception(first_);
  }

 private:
  std::mutex mutex_;
  std::exception_ptr first_;
};

// Calls body(i) for every i in [0, n), on up to num_threads threads, in no particular order.
// Every iteration runs even if another one throws; the first exception is then rethrown.
template <typename Body>
void ParallelFor(size_t n, int num_threads, const Body& body) {
  ExceptionCollector errors;
#pragma omp parallel for num_threads(num_threads) schedule(dynamic) if (num_threads > 1)
  for (size_t i = 0; i < n; ++i) {
    errors.Run([&] { body(i); });
  }
  errors.Rethrow();
}

// Allows ParallelFor() calls to be nested up to 'levels' deep; deeper ones run serially.
inline void SetMaxParallelLevels(int levels) {
  omp_set_max_active_levels(levels);
}

}  // namespace origami

#endif  // ORIGAMI_PARALLEL_H_
