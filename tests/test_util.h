#ifndef ORIGAMI_TESTS_TEST_UTIL_H_
#define ORIGAMI_TESTS_TEST_UTIL_H_

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>
#include <vector>

#include "origami/io/npy.h"

namespace test {

  inline std::string data(const std::string& rel) {
    return std::string(ORIGAMI_TEST_DATA) + "/" + rel;
  }

  inline og::npy::Array load_ref(const std::string& name) {
    return og::npy::load(data("reference/" + name + ".npy"));
  }

  /* Element-wise |a - b| <= atol + rtol * |b|; reports the first mismatch. */
  template <typename A, typename B>
  void require_close(const A& a, const B& b, double rtol = 1e-4, double atol = 1e-5) {
    REQUIRE(a.size() == b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
      const double x = a[i], y = b[i];
      if (!(std::abs(x - y) <= atol + rtol * std::abs(y))) {
        INFO("index " << i << ": got " << x << ", expected " << y);
        REQUIRE(false);
      }
    }
  }

}  // namespace test

#endif  // ORIGAMI_TESTS_TEST_UTIL_H_
