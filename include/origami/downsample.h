#ifndef ORIGAMI_DOWNSAMPLE_H_
#define ORIGAMI_DOWNSAMPLE_H_

#include <cstddef>

namespace og {

  /* Number of output samples after downsampling n samples by a real factor f. */
  std::size_t downsampled_size(std::size_t n, double f);

  /* Variance of unit-variance white noise after downsampling n samples by factor f. */
  double downsampled_variance(std::size_t n, double f);

  /*
   * Downsample by a real-valued factor 1 < f <= size, adding together consecutive samples
   * and fractions of samples (riptide's algorithm). out must hold downsampled_size(size, f)
   * floats. Throws std::invalid_argument for an invalid factor.
   */
  void downsample(const float* __restrict__ in, std::size_t size, double f,
                  float* __restrict__ out);

}  // namespace og

#endif  // ORIGAMI_DOWNSAMPLE_H_
