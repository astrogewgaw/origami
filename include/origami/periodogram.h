#ifndef ORIGAMI_PERIODOGRAM_H_
#define ORIGAMI_PERIODOGRAM_H_

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace og {

  /* Parameters of an FFA search over one period range (riptide's ffa_search()). */
  struct SearchParams {
    double period_min = 1.0;
    double period_max = 30.0;
    std::size_t bins_min = 240;
    std::size_t bins_max = 260;
    double ducy_max = 0.20;
    double wtsp = 1.5;
  };

  /* Raw output of the FFA search of one time series. */
  struct Periodogram {
    std::vector<std::size_t> widths;  // boxcar width trials, in phase bins
    std::vector<double> periods;      // trial periods, in seconds
    std::vector<std::uint32_t> foldbins;
    std::vector<float> snrs;  // shape (periods.size(), widths.size()), row-major
    double tobs = 0.0;
    double dm = 0.0;

    std::size_t size() const { return periods.size(); }
    float snr(std::size_t ip, std::size_t iw) const { return snrs[ip * widths.size() + iw]; }
  };

  /* Total number of trial periods of the periodogram. Throws on invalid arguments. */
  std::size_t periodogram_length(std::size_t size, double tsamp, const SearchParams& params);

  /*
   * FFA periodogram of a time series normalised to zero mean and unit variance. This is
   * riptide's periodogram() with identical outputs. With nthreads > 1, the trial numbers of
   * phase bins within each downsampling level are processed in parallel.
   */
  Periodogram periodogram(std::span<const float> data, double tsamp, const SearchParams& params,
                          int nthreads = 1);

}  // namespace og

#endif  // ORIGAMI_PERIODOGRAM_H_
