#ifndef ORIGAMI_CLUSTERING_H_
#define ORIGAMI_CLUSTERING_H_

#include <cstddef>
#include <span>
#include <vector>

namespace og {

  /*
   * One-dimensional friends-of-friends clustering (riptide's cluster1d()): two points are in
   * the same cluster if they are within a distance r of each other. Returns clusters as lists
   * of indices into x. If already_sorted, x must be monotonic (increasing or decreasing).
   */
  std::vector<std::vector<std::size_t>> cluster1d(std::span<const double> x, double r,
                                                  bool already_sorted = false);

}  // namespace og

#endif  // ORIGAMI_CLUSTERING_H_
