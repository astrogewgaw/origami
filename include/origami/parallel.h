#ifndef ORIGAMI_PARALLEL_H_
#define ORIGAMI_PARALLEL_H_

#include <exception>
#include <mutex>

namespace og {

  /*
   * Exceptions must not escape an OpenMP parallel region (that calls std::terminate). Run the
   * body of each iteration through run(), and call rethrow() after the region: it rethrows the
   * first exception thrown by any iteration.
   */
  class ExceptionCollector {
  public:
    template <typename F> void run(F&& body) noexcept {
      try {
        body();
      } catch (...) {
        std::lock_guard lock(mutex);
        if (!first) first = std::current_exception();
      }
    }
    void rethrow() const {
      if (first) std::rethrow_exception(first);
    }

  private:
    std::mutex mutex;
    std::exception_ptr first;
  };

}  // namespace og

#endif  // ORIGAMI_PARALLEL_H_
