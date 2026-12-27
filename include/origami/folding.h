#ifndef ORIGAMI_FOLDING_H_
#define ORIGAMI_FOLDING_H_

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace og {

  /* Folded data: a (rows x bins) row-major array of sub-integrations. */
  struct Folded {
    std::size_t rows = 0;
    std::size_t bins = 0;
    std::vector<float> data;

    /* Sum of all sub-integrations. */
    std::vector<float> profile() const;
  };

  /*
   * Fold a time series at the given period (seconds) into 'bins' phase bins, as riptide's
   * fold(): the data are downsampled so that one sample is one phase bin, normalised by
   * (m * factor)^-0.5 where m is the number of full periods, then grouped into 'subints'
   * sub-integrations (all m periods if subints is empty). Throws std::invalid_argument if
   * the data cannot be folded with those parameters.
   */
  Folded fold(std::span<const float> data, double tsamp, double period, std::size_t bins,
              std::optional<std::size_t> subints);

}  // namespace og

#endif  // ORIGAMI_FOLDING_H_
