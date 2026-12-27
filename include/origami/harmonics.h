#ifndef ORIGAMI_HARMONICS_H_
#define ORIGAMI_HARMONICS_H_

#include <cstdint>
#include <optional>
#include <vector>

#include "origami/peaks.h"

namespace og {

  /* Dispersion constant in s MHz^2 cm^3 / pc (Manchester & Taylor 1977). */
  inline constexpr double kDispersionConstant = 1.0 / 2.41e-4;

  struct Fraction {
    std::int64_t num = 0;
    std::int64_t den = 1;
    double value() const { return static_cast<double>(num) / static_cast<double>(den); }
  };

  /* The closest fraction to x with a denominator at most max_den, as Python's
   * Fraction(x).limit_denominator(max_den). x must be finite and > 0. */
  Fraction limit_denominator(double x, std::int64_t max_den);

  struct HarmonicParams {
    std::int64_t denom_max = 100;
    double phase_distance_max = 1.0;
    double dm_distance_max = 3.0;
    double snr_distance_max = 3.0;
  };

  struct HarmonicTest {
    bool related = false;
    Fraction fraction;  // H.freq / F.freq
  };

  /*
   * Test whether H is plausibly a harmonic of the fundamental F (riptide's htest()).
   * fmin and fmax are the edges of the observing band in MHz.
   */
  HarmonicTest htest(const Peak& F, const Peak& H, double tobs, double fmin, double fmax,
                     const HarmonicParams& params);

  /* A cluster of peaks across DM trials, with its harmonic flagging results. */
  struct PeakCluster {
    std::vector<Peak> peaks;
    std::size_t rank = 0;
    std::optional<std::size_t> parent;  // index of the fundamental cluster, if a harmonic
    Fraction hfrac;

    /* The highest S/N peak (the first one in case of ties). */
    const Peak& centre() const;
    bool is_harmonic() const { return parent.has_value(); }
  };

  /*
   * Rank clusters by decreasing S/N of their centres and flag harmonics, as riptide's
   * Pipeline.flag_harmonics(). Cluster order is preserved; ranks and parents are set.
   */
  void flag_harmonics(std::vector<PeakCluster>& clusters, double tobs, double fmin, double fmax,
                      const HarmonicParams& params);

}  // namespace og

#endif  // ORIGAMI_HARMONICS_H_
