#include "origami/clustering.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace og {

  std::vector<std::vector<std::size_t>> cluster1d(std::span<const double> x, double r,
                                                  bool already_sorted) {
    std::vector<std::vector<std::size_t>> clusters;
    const std::size_t n = x.size();
    if (n == 0) return clusters;

    std::vector<std::size_t> indices(n);
    std::iota(indices.begin(), indices.end(), 0);
    if (!already_sorted)
      std::stable_sort(indices.begin(), indices.end(),
                       [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });

    std::size_t start = 0;
    for (std::size_t i = 1; i <= n; ++i) {
      if (i == n || std::abs(x[indices[i]] - x[indices[i - 1]]) > r) {
        clusters.emplace_back(indices.begin() + start, indices.begin() + i);
        start = i;
      }
    }
    return clusters;
  }

}  // namespace og
