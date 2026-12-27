#include "origami/periodogram.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "origami/blocks.h"
#include "origami/downsample.h"
#include "origami/ffa.h"
#include "origami/parallel.h"
#include "origami/snratio.h"

namespace origami {

  namespace {
    void Check(bool condition, const std::string& msg) {
      if (!condition) throw std::invalid_argument(msg);
    }

    void CheckArguments(double tsamp, const SearchParams& p) {
      Check(tsamp > 0, "tsamp must be > 0");
      Check(p.period_min > 0, "period_min must be > 0");
      Check(p.period_max > p.period_min, "period_max must be > period_min");
      Check(p.bins_min > 1, "bins_min must be > 1");
      Check(p.bins_max >= p.bins_min, "bins_max must be >= bins_min");
      Check(p.period_min >= tsamp * p.bins_min, "must have: period_min >= tsamp * bins_min");
    }

    // First FFA shift whose trial period is >= pmax (in samples): the number of rows of a
    // transform worth evaluating.
    size_t CeilShift(size_t rows, size_t cols, double pmax) {
      return static_cast<size_t>(std::ceil(cols * (rows - 1.0) * (1.0 - cols / pmax)));
    }

    // One FFA transform to perform: a number of bins at a given downsampling level.
    struct Trial {
      size_t bins;
      size_t rows;
      size_t rows_eval;
      size_t offset;  // index of its first trial period in the output
    };

    // One downsampling level and its FFA transforms.
    struct Level {
      double f;
      double tau;
      size_t n;
      std::vector<Trial> trials;
    };

    // Plan the whole search; returns the levels and the total number of trial periods.
    std::vector<Level> PlanSearch(size_t size, double tsamp, const SearchParams& p,
                            size_t& length) {
      CheckArguments(tsamp, p);
      const double ds_ini = p.period_min / (tsamp * p.bins_min);
      const double ds_geo = (p.bins_max + 1.0) / p.bins_min;
      const auto nds = static_cast<size_t>(
          std::ceil(std::log(p.period_max / p.period_min) / std::log(ds_geo)));

      std::vector<Level> levels;
      length = 0;
      for (size_t ids = 0; ids < nds; ++ids) {
        Level lvl;
        lvl.f = ds_ini * std::pow(ds_geo, static_cast<double>(ids));
        lvl.tau = lvl.f * tsamp;
        const double period_max_samples = p.period_max / lvl.tau;
        lvl.n = DownsampledSize(size, lvl.f);
        const size_t bstop
            = std::min({p.bins_max, lvl.n, static_cast<size_t>(period_max_samples)});
        for (size_t bins = p.bins_min; bins <= bstop; ++bins) {
          const size_t rows = lvl.n / bins;
          const double period_ceil = std::min(period_max_samples, bins + 1.0);
          const size_t rows_eval = std::min(rows, CeilShift(rows, bins, period_ceil));
          lvl.trials.push_back({bins, rows, rows_eval, length});
          length += rows_eval;
        }
        levels.push_back(std::move(lvl));
      }
      return levels;
    }

    // Per-thread buffers, grown as needed and reused across calls.
    struct Workspace {
      std::vector<float> ffabuf, ffaout, scratch;
      void Reserve(size_t n, size_t nscratch) {
        if (ffabuf.size() < n) {
          ffabuf.resize(n);
          ffaout.resize(n);
        }
        if (scratch.size() < nscratch) scratch.resize(nscratch);
      }
    };
    thread_local Workspace tls_workspace;
  }  // namespace

  size_t PeriodogramLength(size_t size, double tsamp, const SearchParams& params) {
    size_t length = 0;
    PlanSearch(size, tsamp, params, length);
    return length;
  }

  Periodogram ComputePeriodogram(std::span<const float> data, double tsamp, const SearchParams& params,
                          int nthreads) {
    const size_t size = data.size();
    size_t length = 0;
    const std::vector<Level> levels = PlanSearch(size, tsamp, params, length);

    Periodogram pg;
    pg.widths = WidthTrials(params.bins_min, params.ducy_max, params.wtsp);
    pg.periods.resize(length);
    pg.foldbins.resize(length);
    pg.snrs.resize(length * pg.widths.size());
    pg.tobs = size * tsamp;
    const size_t nw = pg.widths.size();
    const std::span<const size_t> widths(pg.widths);

    std::vector<float> dsbuf;
    for (const Level& lvl : levels) {
      // Downsample() requires f > 1, but searching at the original resolution is allowed
      const float* input = data.data();
      if (lvl.f != 1.0) {
        dsbuf.resize(lvl.n);
        Downsample(data.data(), size, lvl.f, dsbuf.data());
        input = dsbuf.data();
      }
      const double dsvar = DownsampledVariance(size, lvl.f);
      const auto ntrials = static_cast<ptrdiff_t>(lvl.trials.size());

      ExceptionCollector errors;
#pragma omp parallel for num_threads(nthreads) schedule(dynamic) if (nthreads > 1)
      for (ptrdiff_t it = 0; it < ntrials; ++it)
        errors.Run([&] {
          const Trial& tr = lvl.trials[it];
          Workspace& ws = tls_workspace;
          ws.Reserve(tr.rows * tr.bins, SnRatioScratchSize(tr.bins, widths));

          const auto stdnoise = static_cast<float>(std::sqrt(tr.rows * dsvar));
          FfaTransform(input, tr.rows, tr.bins, ws.ffabuf.data(), ws.ffaout.data());
          SnRatioBlock(pg.snrs.data() + tr.offset * nw,
                   ConstBlock(ws.ffaout.data(), tr.rows_eval, tr.bins), widths, stdnoise,
                   ws.scratch.data());
          for (size_t s = 0; s < tr.rows_eval; ++s) {
            pg.periods[tr.offset + s]
                = lvl.tau * tr.bins * tr.bins / (tr.bins - s / (tr.rows - 1.0));
            pg.foldbins[tr.offset + s] = static_cast<uint32_t>(tr.bins);
          }
        });
      errors.Rethrow();
    }
    return pg;
  }

}  // namespace origami
