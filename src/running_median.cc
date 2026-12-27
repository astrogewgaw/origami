#include "origami/running_median.h"

#include <algorithm>
#include <cstring>
#include <stdexcept>

namespace og {

  namespace {
    /* Sorted window of fixed capacity, plus a ring buffer remembering insertion order. */
    class SortedWindow {
    public:
      explicit SortedWindow(std::size_t width) : width(width), ring(width), sorted() {
        sorted.reserve(width);
      }

      /* Push a value, evicting the oldest one once the window is full. */
      void push(float val) {
        if (sorted.size() == width) {
          const float old = ring[pos];
          auto it = std::lower_bound(sorted.begin(), sorted.end(), old);
          auto ins = std::lower_bound(sorted.begin(), sorted.end(), val);
          // Remove 'old' and insert 'val' with a single shift of the elements between them
          if (ins <= it) {
            std::move_backward(ins, it, it + 1);
            *ins = val;
          } else {
            std::move(it + 1, ins, it);
            *(ins - 1) = val;
          }
        } else {
          sorted.insert(std::lower_bound(sorted.begin(), sorted.end(), val), val);
        }
        ring[pos] = val;
        pos = (pos + 1 == width) ? 0 : pos + 1;
      }

      float median() const { return sorted[width / 2]; }

    private:
      std::size_t width;
      std::size_t pos = 0;
      std::vector<float> ring;
      std::vector<float> sorted;
    };
  }  // namespace

  void running_median(std::span<const float> data, std::size_t width, std::span<float> out) {
    const std::size_t size = data.size();
    if (!(width % 2)) throw std::invalid_argument("width must be an odd number");
    if (!(width < size)) throw std::invalid_argument("width must be < size");

    const std::size_t half = width / 2;
    SortedWindow win(width);
    // Pad the start: half + 1 copies of data[0], then data[1..half-1]
    for (std::size_t i = 0; i < half + 1; ++i) win.push(data[0]);
    for (std::size_t i = 1; i < half; ++i) win.push(data[i]);
    // Pushing data[i] completes the window centred on data[i - half]
    for (std::size_t i = half; i < size; ++i) {
      win.push(data[i]);
      out[i - half] = win.median();
    }
    // Pad the end with copies of the last element
    for (std::size_t i = 0; i < half; ++i) {
      win.push(data[size - 1]);
      out[size - half + i] = win.median();
    }
  }

  std::vector<double> fast_running_median(std::span<const float> data, std::size_t width,
                                          std::size_t min_points) {
    if (!(min_points % 2)) throw std::invalid_argument("min_points must be an odd number");
    const std::size_t size = data.size();
    const auto factor = static_cast<std::size_t>(std::max(1.0, width / double(min_points)));

    std::vector<double> result(size);
    if (factor == 1) {
      std::vector<float> rmed(size);
      running_median(data, width, rmed);
      std::copy(rmed.begin(), rmed.end(), result.begin());
      return result;
    }

    // Block-average by 'factor', dropping the incomplete trailing block
    const std::size_t nlo = size / factor;
    if (!(min_points < nlo)) throw std::invalid_argument("data too short for the running median");
    std::vector<float> lores(nlo);
    for (std::size_t i = 0; i < nlo; ++i) {
      double acc = 0.0;
      const float* x = data.data() + i * factor;
      for (std::size_t j = 0; j < factor; ++j) acc += x[j];
      lores[i] = static_cast<float>(acc / factor);
    }
    std::vector<float> rmed_lores(nlo);
    running_median(lores, min_points, rmed_lores);

    // Linear interpolation (numpy.interp semantics) at x_lo[k] = k * factor + (factor - 1) / 2
    const double x0 = 0.5 * (factor - 1.0);
    const double xlast = (nlo - 1.0) * factor + x0;
    for (std::size_t i = 0; i < size; ++i) {
      const double x = static_cast<double>(i);
      if (x <= x0) {
        result[i] = rmed_lores[0];
      } else if (x >= xlast) {
        result[i] = rmed_lores[nlo - 1];
      } else {
        const auto k = static_cast<std::size_t>((x - x0) / factor);
        const double xk = k * double(factor) + x0;
        const double t = (x - xk) / double(factor);
        const double y0 = rmed_lores[k];
        const double y1 = rmed_lores[k + 1];
        result[i] = y0 + t * (y1 - y0);
      }
    }
    return result;
  }

}  // namespace og
