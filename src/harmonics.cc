#include "origami/harmonics.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace og {

  using i128 = __int128;

  Fraction limit_denominator(double x, std::int64_t max_den) {
    if (!(std::isfinite(x) && x > 0)) throw std::invalid_argument("x must be finite and > 0");
    if (max_den < 1) throw std::invalid_argument("max_den must be >= 1");

    // Exact rational value of the double: mant * 2^exp
    int exp = 0;
    const double frac = std::frexp(x, &exp);
    auto mant = static_cast<std::int64_t>(std::ldexp(frac, 53));
    exp -= 53;
    i128 n = mant, d = 1;
    if (exp >= 0) {
      if (exp > 60) throw std::invalid_argument("x too large");
      n <<= exp;
    } else {
      int e = -exp;
      while (e > 0 && (n & 1) == 0) {
        n >>= 1;
        --e;
      }
      if (e > 120) throw std::invalid_argument("x too small");
      d = i128(1) << e;
    }
    const i128 N = n, D = d;
    if (D <= max_den) return {static_cast<std::int64_t>(N), static_cast<std::int64_t>(D)};

    i128 p0 = 0, q0 = 1, p1 = 1, q1 = 0;
    while (true) {
      const i128 a = n / d;
      const i128 q2 = q0 + a * q1;
      if (q2 > max_den) break;
      const i128 p2 = p0 + a * p1;
      p0 = p1;
      q0 = q1;
      p1 = p2;
      q1 = q2;
      const i128 r = n - a * d;
      n = d;
      d = r;
    }
    const i128 k = (max_den - q0) / q1;
    // Pick p1/q1 if 2 * d * (q0 + k * q1) <= D (CPython's criterion), else the other bound
    if (2 * d * (q0 + k * q1) <= D)
      return {static_cast<std::int64_t>(p1), static_cast<std::int64_t>(q1)};
    return {static_cast<std::int64_t>(p0 + k * p1), static_cast<std::int64_t>(q0 + k * q1)};
  }

  HarmonicTest htest(const Peak& F, const Peak& H, double tobs, double fmin, double fmax,
                     const HarmonicParams& params) {
    if (!(fmax > fmin)) throw std::invalid_argument("fmax must be > fmin");
    if (!(tobs > 0.0)) throw std::invalid_argument("tobs must be > 0");
    auto width = [](const Peak& X) { return X.ducy / X.freq; };

    // Stable sort by frequency: on equal frequencies, F is the slow one
    const bool h_is_slow = H.freq < F.freq;
    const Peak& slow = h_is_slow ? H : F;
    const Peak& fast = h_is_slow ? F : H;

    Fraction fraction = limit_denominator(fast.freq / slow.freq, params.denom_max);
    const double phase_absdiff_turns = std::abs(fraction.value() * slow.freq - fast.freq) * tobs;
    const double phase_distance = phase_absdiff_turns / fast.ducy;
    if (h_is_slow) fraction = {fraction.den, fraction.num};

    const double dm_absdiff = std::abs(F.dm - H.dm);
    const double dm_delay_absdiff
        = dm_absdiff * kDispersionConstant * std::abs(std::pow(fmin, -2) - std::pow(fmax, -2));
    const double dm_distance = dm_delay_absdiff / std::min(width(F), width(H));

    const double harmonic_snr_expected
        = F.snr / std::pow(static_cast<double>(fraction.num * fraction.den), 0.5);
    const double snr_distance = std::abs(H.snr - harmonic_snr_expected);

    HarmonicTest out;
    out.related = phase_distance <= params.phase_distance_max
                  && dm_distance <= params.dm_distance_max
                  && snr_distance <= params.snr_distance_max;
    out.fraction = fraction;
    return out;
  }

  const Peak& PeakCluster::centre() const {
    return *std::max_element(peaks.begin(), peaks.end(),
                             [](const Peak& a, const Peak& b) { return a.snr < b.snr; });
  }

  void flag_harmonics(std::vector<PeakCluster>& clusters, double tobs, double fmin, double fmax,
                      const HarmonicParams& params) {
    std::vector<std::size_t> order(clusters.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return clusters[a].centre().snr > clusters[b].centre().snr;
    });
    for (std::size_t rank = 0; rank < order.size(); ++rank) clusters[order[rank]].rank = rank;

    for (std::size_t i = 0; i < order.size(); ++i) {
      for (std::size_t j = i + 1; j < order.size(); ++j) {
        PeakCluster& F = clusters[order[i]];
        PeakCluster& H = clusters[order[j]];
        if (F.is_harmonic() || H.is_harmonic()) continue;
        const HarmonicTest t = htest(F.centre(), H.centre(), tobs, fmin, fmax, params);
        if (t.related) {
          H.parent = order[i];
          H.hfrac = t.fraction;
        }
      }
    }
  }

}  // namespace og
