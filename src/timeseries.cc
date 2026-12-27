#include "origami/timeseries.h"

#include <cmath>

#include "origami/running_median.h"

namespace og {

  void deredden(std::span<float> data, double tsamp, double width, std::size_t minpts) {
    // Round half to even, as Python does
    const auto width_samples = static_cast<std::size_t>(std::nearbyint(width / tsamp));
    const std::vector<double> rmed = fast_running_median(data, width_samples, minpts);
    for (std::size_t i = 0; i < data.size(); ++i) data[i] = static_cast<float>(data[i] - rmed[i]);
  }

  void normalise(std::span<float> data) {
    const std::size_t n = data.size();
    double mean = 0.0;
    for (const float x : data) mean += x;
    mean /= n;
    double var = 0.0;
    for (const float x : data) {
      const double d = x - mean;
      var += d * d;
    }
    var /= n;
    const double norm = std::sqrt(var);
    for (auto& x : data) x = static_cast<float>((x - mean) / norm);
  }

}  // namespace og
