#include "origami/peaks.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "origami/clustering.h"

namespace og {

  namespace {
    /*
     * numpy.percentile with linear interpolation. Partially reorders v: the percentiles are
     * found with nth_element, in increasing order of q, each on the part of v above the last.
     */
    void percentiles(std::vector<double>& v, std::initializer_list<double> qs, double* out) {
      auto first = v.begin();
      for (const double q : qs) {
        const double pos = q / 100.0 * (v.size() - 1.0);
        const auto lo = static_cast<std::size_t>(std::floor(pos));
        const double t = pos - lo;
        auto it = v.begin() + lo;
        std::nth_element(first, it, v.end());
        double val = *it;
        if (t > 0 && lo + 1 < v.size()) val += t * (*std::min_element(it + 1, v.end()) - *it);
        *out++ = val;
        first = it;
      }
    }

    /* Segmentation of the periodogram in segments spanning segwidth / T in frequency. */
    struct Segments {
      std::size_t m = 0;       // number of segments
      std::size_t p = 0;       // points per segment
      std::vector<double> fc;  // median frequency of each segment
    };

    Segments make_segments(const std::vector<double>& f, double T, double segwidth) {
      Segments seg;
      const double w = segwidth / T;
      seg.m = static_cast<std::size_t>(std::ceil(std::abs(f.back() - f.front()) / w));
      if (seg.m == 0) return seg;
      seg.p = f.size() / seg.m;
      if (seg.p == 0) return seg;
      std::vector<double> buf(seg.p);
      for (std::size_t iseg = 0; iseg < seg.m; ++iseg) {
        std::copy_n(f.begin() + iseg * seg.p, seg.p, buf.begin());
        double med;
        percentiles(buf, {50.0}, &med);
        seg.fc.push_back(med);
      }
      return seg;
    }

    /*
     * Least-squares polynomial fit of degree deg (coefficients in decreasing powers, like
     * numpy.polyfit), via Householder QR on the column-scaled Vandermonde matrix.
     */
    std::vector<double> polyfit(const std::vector<double>& x, const std::vector<double>& y,
                                std::size_t deg) {
      const std::size_t n = x.size();
      const std::size_t k = deg + 1;
      std::vector<double> A(n * k);  // row-major n x k, column j holds x^(deg - j)
      for (std::size_t i = 0; i < n; ++i) {
        double v = 1.0;
        for (std::size_t j = 0; j < k; ++j) {
          A[i * k + (deg - j)] = v;
          v *= x[i];
        }
      }
      std::vector<double> scale(k);
      for (std::size_t j = 0; j < k; ++j) {
        double ss = 0.0;
        for (std::size_t i = 0; i < n; ++i) ss += A[i * k + j] * A[i * k + j];
        scale[j] = ss > 0 ? std::sqrt(ss) : 1.0;
        for (std::size_t i = 0; i < n; ++i) A[i * k + j] /= scale[j];
      }
      std::vector<double> b(y);
      for (std::size_t j = 0; j < k; ++j) {
        double norm = 0.0;
        for (std::size_t i = j; i < n; ++i) norm += A[i * k + j] * A[i * k + j];
        norm = std::sqrt(norm);
        if (norm == 0.0) continue;
        const double alpha = A[j * k + j] > 0 ? -norm : norm;
        std::vector<double> v(n - j);
        for (std::size_t i = j; i < n; ++i) v[i - j] = A[i * k + j];
        v[0] -= alpha;
        double vnorm2 = 0.0;
        for (const double vi : v) vnorm2 += vi * vi;
        if (vnorm2 == 0.0) continue;
        for (std::size_t c = j; c < k; ++c) {
          double dot = 0.0;
          for (std::size_t i = j; i < n; ++i) dot += v[i - j] * A[i * k + c];
          const double fct = 2.0 * dot / vnorm2;
          for (std::size_t i = j; i < n; ++i) A[i * k + c] -= fct * v[i - j];
        }
        double dot = 0.0;
        for (std::size_t i = j; i < n; ++i) dot += v[i - j] * b[i];
        const double fct = 2.0 * dot / vnorm2;
        for (std::size_t i = j; i < n; ++i) b[i] -= fct * v[i - j];
      }
      std::vector<double> c(k, 0.0);
      for (std::size_t jj = k; jj-- > 0;) {
        double acc = b[jj];
        for (std::size_t c2 = jj + 1; c2 < k; ++c2) acc -= A[jj * k + c2] * c[c2];
        c[jj] = A[jj * k + jj] != 0.0 ? acc / A[jj * k + jj] : 0.0;
      }
      for (std::size_t j = 0; j < k; ++j) c[j] /= scale[j];
      return c;
    }

    double polyval(const std::vector<double>& c, double x) {
      double acc = 0.0;
      for (const double ci : c) acc = acc * x + ci;
      return acc;
    }

    /* Indices of the peak centres for a single width trial. */
    std::vector<std::size_t> find_peaks_single(const std::vector<double>& f,
                                               const std::vector<double>& logf,
                                               const std::vector<double>& s, const Segments& seg,
                                               double T, const PeakParams& p) {
      std::vector<double> poly;
      if (seg.p > 0 && seg.fc.size() >= p.minseg) {
        std::vector<double> logfc(seg.m), sc(seg.m), buf(seg.p);
        for (std::size_t i = 0; i < seg.m; ++i) {
          std::copy_n(s.begin() + i * seg.p, seg.p, buf.begin());
          double q[3];
          percentiles(buf, {25.0, 50.0, 75.0}, q);
          logfc[i] = std::log(seg.fc[i]);
          sc[i] = q[1] + p.nstd * (q[2] - q[0]) / 1.349;
        }
        poly = polyfit(logfc, sc, static_cast<std::size_t>(p.polydeg));
      } else {
        poly = {p.smin};
      }

      std::vector<std::size_t> indices;
      std::vector<double> fsel;
      for (std::size_t i = 0; i < f.size(); ++i) {
        if (s[i] > p.smin && s[i] > polyval(poly, logf[i])) {
          indices.push_back(i);
          fsel.push_back(f[i]);
        }
      }

      std::vector<std::size_t> peak_indices;
      for (const auto& cl : cluster1d(fsel, p.clrad / T)) {
        std::size_t best = indices[cl[0]];
        for (const std::size_t j : cl)
          if (s[indices[j]] > s[best]) best = indices[j];
        peak_indices.push_back(best);
      }
      return peak_indices;
    }
  }  // namespace

  std::vector<Peak> find_peaks(const Periodogram& pgram, const PeakParams& params) {
    std::vector<Peak> peaks;
    const std::size_t np = pgram.size();
    if (np == 0) return peaks;
    std::vector<double> f(np), logf(np), s(np);
    for (std::size_t i = 0; i < np; ++i) {
      f[i] = 1.0 / pgram.periods[i];
      logf[i] = std::log(f[i]);
    }
    // Segments and their median frequencies do not depend on the width trial
    const Segments seg = make_segments(f, pgram.tobs, params.segwidth);

    for (std::size_t iw = 0; iw < pgram.widths.size(); ++iw) {
      for (std::size_t i = 0; i < np; ++i) s[i] = pgram.snr(i, iw);
      for (const std::size_t ip : find_peaks_single(f, logf, s, seg, pgram.tobs, params)) {
        Peak pk;
        pk.freq = f[ip];
        pk.period = 1.0 / f[ip];
        pk.width = pgram.widths[iw];
        pk.ducy = static_cast<double>(pk.width) / pgram.foldbins[ip];
        pk.iw = iw;
        pk.ip = ip;
        pk.snr = s[ip];
        pk.dm = pgram.dm;
        peaks.push_back(pk);
      }
    }
    std::stable_sort(peaks.begin(), peaks.end(),
                     [](const Peak& a, const Peak& b) { return a.snr > b.snr; });
    return peaks;
  }

}  // namespace og
