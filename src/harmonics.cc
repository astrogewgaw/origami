// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/harmonics.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "origami/peaks.h"
#include "origami/port.h"

namespace origami {

Fraction LimitDenominator(double x, int64_t max_den) {
  if (!(std::isfinite(x) && x > 0)) {
    throw std::invalid_argument("x must be finite and > 0");
  }
  if (max_den < 1) throw std::invalid_argument("max_den must be >= 1");

  // Exact rational value of the double: mant * 2^exp
  int exp = 0;
  const double frac = std::frexp(x, &exp);
  auto mant = static_cast<int64_t>(std::ldexp(frac, 53));
  exp -= 53;
  int128 n = mant, d = 1;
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
    d = static_cast<int128>(1) << e;
  }
  const int128 num = n;
  const int128 den = d;
  if (den <= max_den) {
    return {static_cast<int64_t>(num), static_cast<int64_t>(den)};
  }

  int128 p0 = 0, q0 = 1, p1 = 1, q1 = 0;
  while (true) {
    const int128 a = n / d;
    const int128 q2 = q0 + a * q1;
    if (q2 > max_den) break;
    const int128 p2 = p0 + a * p1;
    p0 = p1;
    q0 = q1;
    p1 = p2;
    q1 = q2;
    const int128 r = n - a * d;
    n = d;
    d = r;
  }
  const int128 k = (max_den - q0) / q1;
  // Pick p1/q1 if 2 * d * (q0 + k * q1) <= den (CPython's criterion), else the
  // other bound
  if (2 * d * (q0 + k * q1) <= den) {
    return {static_cast<int64_t>(p1), static_cast<int64_t>(q1)};
  }
  return {static_cast<int64_t>(p0 + k * p1), static_cast<int64_t>(q0 + k * q1)};
}

namespace {
// Difference between the dispersion delays of two peaks across the band, in
// units of the narrower pulse width.
double DmDistance(const Peak& a, const Peak& b, double fmin, double fmax) {
  const double delay = std::abs(a.dm - b.dm) * kDispersionConstant *
                       std::abs(1.0 / (fmin * fmin) - 1.0 / (fmax * fmax));
  return delay / std::min(a.ducy / a.freq, b.ducy / b.freq);
}
}  // namespace

HarmonicTest TestHarmonic(const Peak& fund, const Peak& harm, double tobs,
                          double fmin, double fmax,
                          const HarmonicParams& params) {
  if (!(fmax > fmin)) throw std::invalid_argument("fmax must be > fmin");
  if (!(tobs > 0.0)) throw std::invalid_argument("tobs must be > 0");

  // Stable sort by frequency: on equal frequencies, fund is the slow one
  const bool h_is_slow = harm.freq < fund.freq;
  const Peak& slow = h_is_slow ? harm : fund;
  const Peak& fast = h_is_slow ? fund : harm;

  Fraction fraction = LimitDenominator(fast.freq / slow.freq, params.denom_max);
  const double phase_absdiff_turns =
      std::abs(fraction.value() * slow.freq - fast.freq) * tobs;
  const double phase_distance = phase_absdiff_turns / fast.ducy;
  if (h_is_slow) fraction = {fraction.den, fraction.num};

  const double harmonic_snr_expected =
      fund.snr /
      std::pow(static_cast<double>(fraction.num * fraction.den), 0.5);
  const double snr_distance = std::abs(harm.snr - harmonic_snr_expected);

  HarmonicTest out;
  out.related = phase_distance <= params.phase_distance_max &&
                DmDistance(fund, harm, fmin, fmax) <= params.dm_distance_max &&
                snr_distance <= params.snr_distance_max;
  out.fraction = fraction;
  return out;
}

const Peak& PeakCluster::Centre() const {
  return *std::max_element(
      peaks.begin(), peaks.end(),
      [](const Peak& a, const Peak& b) { return a.snr < b.snr; });
}

void FlagHarmonics(std::vector<PeakCluster>& clusters, double tobs, double fmin,
                   double fmax, const HarmonicParams& params) {
  // Found once per cluster: Centre() scans all of its peaks
  std::vector<Peak> centres;
  centres.reserve(clusters.size());
  for (const auto& cl : clusters) centres.push_back(cl.Centre());

  std::vector<size_t> order(clusters.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return centres[a].snr > centres[b].snr;
  });
  for (size_t rank = 0; rank < order.size(); ++rank) {
    clusters[order[rank]].rank = rank;
  }
  if (!params.enable) return;

  for (size_t i = 0; i < order.size(); ++i) {
    if (clusters[order[i]].is_harmonic()) continue;
    const Peak& fund = centres[order[i]];
    for (size_t j = i + 1; j < order.size(); ++j) {
      PeakCluster& harm = clusters[order[j]];
      const Peak& centre = centres[order[j]];
      // The DM test rejects most pairs, and is much cheaper than the full one
      if (harm.is_harmonic() ||
          !(DmDistance(fund, centre, fmin, fmax) <= params.dm_distance_max)) {
        continue;
      }
      const HarmonicTest t =
          TestHarmonic(fund, centre, tobs, fmin, fmax, params);
      if (t.related) {
        harm.parent = order[i];
        harm.hfrac = t.fraction;
      }
    }
  }
}

}  // namespace origami
