// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/source.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "origami/config.h"
#include "origami/coords.h"
#include "origami/dedisp.h"
#include "origami/dmselect.h"
#include "origami/io/presto.h"
#include "origami/io/sigproc.h"
#include "origami/logging.h"
#include "origami/parallel.h"
#include "origami/timeseries.h"
#include "priwo/presto/inf.h"
#include "priwo/sigproc/hdr.h"
#include "spdlog/spdlog.h"

namespace origami {

namespace {

namespace fs = std::filesystem;

double Median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Galactic DM |sin b| cap on the maximum DM, if configured.
double ApplyDmSinbCap(double dm_end, const Config& config, const Metadata& md) {
  if (!config.dmselect.dmsinb_max) return dm_end;
  if (!md.has_coords) {
    throw std::runtime_error("dmsinb_max requires sky coordinates");
  }
  const double gb = GalacticLatitude(md.ra_deg, md.dec_deg);
  const double cap = *config.dmselect.dmsinb_max /
                     std::abs(std::sin(gb * std::numbers::pi / 180.0));
  spdlog::info(
      "Applying DM|sin b| cap of {:.4f}: at b = {:.2f} deg this means a max DM "
      "of {:.4f}",
      *config.dmselect.dmsinb_max, gb, cap);
  return std::min(dm_end, cap);
}

// How to share threads between a loop over items and the work on each item.
struct ThreadSplit {
  int outer;
  int inner;
};

ThreadSplit SplitThreads(int nthreads, size_t nitems) {
  const int outer =
      static_cast<int>(std::max<size_t>(1, std::min<size_t>(nthreads, nitems)));
  return {outer, std::max(1, nthreads / outer)};
}

// Dedispersed time series files: PRESTO .inf/.dat, or SIGPROC .tim.
class FilesSource : public Source {
 public:
  FilesSource(const std::vector<std::string>& files, const std::string& format,
              const Config& config)
      : is_presto_(format == "presto") {
    std::vector<double> tsamps;
    for (const auto& f : files) {
      if (is_presto_) {
        const auto inf = priwo::presto::readinf(f);
        metas_.push_back(presto::GetMetadata(inf, f));
        tsamps.push_back(inf.dt);
      } else {
        const auto hdr = priwo::sigproc::readhdr(f);
        metas_.push_back(sigproc::GetMetadata(hdr, f));
        tsamps.push_back(sigproc::SamplingTime(hdr, f));
      }
    }
    if (metas_.empty()) throw std::runtime_error("no input files");
    tsamp_max_ = *std::max_element(tsamps.begin(), tsamps.end());

    for (const auto& md : metas_) {
      if (md.ra_deg != metas_[0].ra_deg || md.dec_deg != metas_[0].dec_deg) {
        throw std::runtime_error(
            "coordinates are NOT identical across all time series");
      }
    }
    const auto [lowest, highest] = std::minmax_element(
        metas_.begin(), metas_.end(),
        [](const Metadata& a, const Metadata& b) { return a.dm < b.dm; });
    const double dm_start = config.dmselect.min.value_or(lowest->dm);
    const double dm_end = ApplyDmSinbCap(
        config.dmselect.max.value_or(highest->dm), config, metas_[0]);
    spdlog::info("Selecting DM trials in the range {:.4f} to {:.4f}", dm_start,
                 dm_end);

    SetBand(config);
    std::vector<double> tobs;
    for (size_t i = 0; i < metas_.size(); ++i) {
      // Later files with the same DM override earlier ones, as a Python dict
      // would
      by_dm_[metas_[i].dm] = i;
      tobs.push_back(metas_[i].tobs);
    }
    tobs_median_ = Median(tobs);
    std::vector<double> all_dms;
    all_dms.reserve(by_dm_.size());
    for (const auto& [dm, i] : by_dm_) all_dms.push_back(dm);
    dms_ = SelectDms(all_dms, dm_start, dm_end, fmin_, fmax_, nchans_,
                     config.MinPulseWidth());
    spdlog::info("Selected {} DM trials for processing", dms_.size());
    // Find unreadable files now, rather than hours into the search
    for (const double dm : dms_) {
      const std::string& f = metas_[by_dm_.at(dm)].fname;
      if (is_presto_) {
        presto::CheckData(priwo::presto::readinf(f), f);
      } else {
        sigproc::CheckTimeSeries(priwo::sigproc::readhdr(f), f);
      }
    }
  }

  const std::vector<double>& dms() const override { return dms_; }
  double tobs_median() const override { return tobs_median_; }
  double fmin() const override { return fmin_; }
  double fmax() const override { return fmax_; }
  // Coarsest sampling time of all the files, in seconds.
  double tsamp_max() const { return tsamp_max_; }

  void ForEach(const Callback& fn, int nthreads) override {
    const ThreadSplit split = SplitThreads(nthreads, dms_.size());
    ParallelFor(dms_.size(), split.outer, [&](size_t i) {
      TimeSeries ts = LoadOne(dms_[i]);
      fn(i, ts.data, ts.tsamp, split.inner);
    });
  }

  void Load(const std::vector<double>& dms, const LoadCallback& fn,
            int nthreads) override {
    const ThreadSplit split = SplitThreads(nthreads, dms.size());
    ParallelFor(dms.size(), split.outer, [&](size_t i) {
      TimeSeries ts = LoadOne(dms[i]);
      fn(i, ts, split.inner);
    });
  }

 private:
  // Sets the band parameters: inferred from the files if possible, else from
  // the config.
  void SetBand(const Config& config) {
    const Metadata& first = metas_[0];
    const bool inferred =
        std::all_of(metas_.begin(), metas_.end(), [&](const Metadata& m) {
          return m.has_band && m.fmin == first.fmin && m.fmax == first.fmax &&
                 m.nchans == first.nchans;
        });
    if (inferred) {
      fmin_ = first.fmin;
      fmax_ = first.fmax;
      nchans_ = first.nchans;
      spdlog::info(
          "Inferred observing band parameters from input files: fmin = {:.3f}, "
          "fmax = {:.3f}, nchans = {}",
          fmin_, fmax_, nchans_);
      return;
    }
    if (!config.data.fmin || !config.data.fmax || !config.data.nchans) {
      throw std::runtime_error(
          "cannot infer the observing band from the input files: you "
          "MUST specify data.fmin, data.fmax and data.nchans");
    }
    fmin_ = *config.data.fmin;
    fmax_ = *config.data.fmax;
    nchans_ = *config.data.nchans;
  }

  TimeSeries LoadOne(double dm) const {
    const std::string& f = metas_[by_dm_.at(dm)].fname;
    return is_presto_ ? presto::Load(f) : sigproc::LoadTimeSeries(f);
  }

  bool is_presto_;
  std::vector<Metadata> metas_;
  std::map<double, size_t> by_dm_;  // index in metas_ of every available DM
  std::vector<double> dms_;
  double tsamp_max_ = 0.0;
  double tobs_median_ = 0.0;
  double fmin_ = 0.0;
  double fmax_ = 0.0;
  size_t nchans_ = 0;
};

// A SIGPROC filterbank, dedispersed with dmt in batches of DM trials.
class FilterbankSource : public Source {
 public:
  FilterbankSource(const std::string& fname, const Config& config)
      : reader_(fname), meta_(reader_.metadata()) {
    if (!meta_.has_band) {
      throw std::runtime_error(fname + ": missing fch1/foff in the header");
    }

    // Largest integer time scrunch compatible with the requested phase
    // resolutions
    double tres = std::numeric_limits<double>::max();
    for (const auto& r : config.ranges) {
      tres = std::min(tres,
                      r.ffa_search.period_min /
                          std::max(r.ffa_search.bins_min, r.candidates.bins));
    }
    tscrunch_ = config.dedispersion.tscrunch;
    if (tscrunch_ == 0) {
      tscrunch_ =
          std::max<size_t>(1, static_cast<size_t>(tres / reader_.tsamp()));
    }
    tsamp_ = reader_.tsamp() * tscrunch_;
    spdlog::info(
        "Filterbank: {} channels, {:.3f} to {:.3f} MHz, {} samples of {:.3e} "
        "s; "
        "time scrunch factor {} -> {:.3e} s",
        reader_.nchans(), meta_.fmin, meta_.fmax, reader_.nsamp(),
        reader_.tsamp(), tscrunch_, tsamp_);

    const double dm_start = config.dmselect.min.value_or(0.0);
    if (!config.dmselect.max) {
      throw std::runtime_error("dmselect.max is required for filterbank input");
    }
    const double dm_end = ApplyDmSinbCap(*config.dmselect.max, config, meta_);
    requested_dms_ =
        GenerateDmGrid(meta_.fmin, meta_.fmax, reader_.nchans(), tsamp_,
                       config.MinPulseWidth(), config.dedispersion.max_snr_loss,
                       dm_start, dm_end);
    spdlog::info("DM grid: {} trials from {:.3f} to {:.3f}",
                 requested_dms_.size(), requested_dms_.front(),
                 requested_dms_.back());

    // Finding the actual (rounded) DMs now, with a probe run on a small DM
    // batch, would be costly; instead, they are taken from each batch as it is
    // dedispersed.
    const size_t nds = reader_.nsamp() / tscrunch_;
    const auto bytes_per_dm = static_cast<double>(nds * sizeof(float));
    max_memory_ = static_cast<size_t>(config.dedispersion.max_memory_gb *
                                      static_cast<double>(1u << 30));
    // Dedisperse() uses the rest of the budget
    batch_size_ = std::max<size_t>(
        1, static_cast<size_t>(max_memory_ * 3.0 / 8.0 / bytes_per_dm));
    spdlog::info("Dedispersing in batches of up to {} DM trials", batch_size_);
    tobs_ = nds * tsamp_;
  }

  // Known only once ForEach() has dedispersed the data.
  const std::vector<double>& dms() const override { return dms_; }
  double tobs_median() const override { return tobs_; }
  double fmin() const override { return meta_.fmin; }
  double fmax() const override { return meta_.fmax; }
  // Sampling time after time scrunching, in seconds.
  double tsamp() const { return tsamp_; }

  void ForEach(const Callback& fn, int nthreads) override {
    dms_.clear();
    for (size_t start = 0; start < requested_dms_.size();
         start += batch_size_) {
      const size_t end = std::min(requested_dms_.size(), start + batch_size_);
      const std::vector<double> batch(requested_dms_.begin() + start,
                                      requested_dms_.begin() + end);
      DedispersedBlock block;
      {
        ScopedTimer timer("dedispersion");
        block = Dedisperse(reader_, tscrunch_, batch, nthreads, max_memory_);
      }
      tobs_ = block.nsamp * block.tsamp;
      const size_t base = dms_.size();
      // Drop DMs already produced by a previous batch (identical after
      // rounding)
      std::vector<size_t> rows;
      for (size_t i = 0; i < block.dms.size(); ++i) {
        if (dms_.empty() || block.dms[i] > dms_.back()) {
          dms_.push_back(block.dms[i]);
          rows.push_back(i);
        }
      }
      const ThreadSplit split = SplitThreads(nthreads, rows.size());
      ParallelFor(rows.size(), split.outer, [&](size_t i) {
        fn(base + i, std::span<float>(block.Row(rows[i]), block.nsamp),
           block.tsamp, split.inner);
      });
    }
  }

  void Load(const std::vector<double>& dms, const LoadCallback& fn,
            int nthreads) override {
    for (size_t start = 0; start < dms.size(); start += batch_size_) {
      const size_t end = std::min(dms.size(), start + batch_size_);
      const std::vector<double> batch(dms.begin() + start, dms.begin() + end);
      const DedispersedBlock block =
          Dedisperse(reader_, tscrunch_, batch, nthreads, max_memory_);
      const ThreadSplit split = SplitThreads(nthreads, batch.size());
      ParallelFor(batch.size(), split.outer, [&](size_t i) {
        const double dm = batch[i];
        // Pick the row with the closest DM
        size_t best = 0;
        for (size_t r = 1; r < block.dms.size(); ++r) {
          if (std::abs(block.dms[r] - dm) < std::abs(block.dms[best] - dm)) {
            best = r;
          }
        }
        TimeSeries ts;
        ts.data.assign(block.Row(best), block.Row(best) + block.nsamp);
        ts.tsamp = block.tsamp;
        ts.meta = meta_;
        ts.meta.dm = dm;
        ts.meta.tobs = ts.length();
        fn(start + i, ts, split.inner);
      });
    }
  }

 private:
  sigproc::FilterbankReader reader_;
  Metadata meta_;
  size_t tscrunch_ = 1;
  size_t batch_size_ = 1;
  size_t max_memory_ = 0;  // bytes
  double tsamp_ = 0.0;
  double tobs_ = 0.0;  // of the dedispersed data, once ForEach() has run
  std::vector<double> requested_dms_;
  std::vector<double> dms_;
};

// The format of the input files: "presto", "sigproc" or "filterbank".
std::string InferFormat(const std::string& fname, const Config& config) {
  std::string format = config.data.format;
  if (format.empty()) {
    const std::string ext = fs::path(fname).extension().string();
    if (ext == ".inf") {
      format = "presto";
    } else if (ext == ".fil") {
      format = "filterbank";
    } else {
      format = "sigproc";
    }
  }
  if (format == "sigproc" &&
      sigproc::NumChannels(priwo::sigproc::readhdr(fname), fname) > 1) {
    format = "filterbank";
  }
  return format;
}

}  // namespace

std::unique_ptr<Source> OpenSource(const std::vector<std::string>& files,
                                   const Config& config) {
  if (files.empty()) throw std::runtime_error("no input files");
  const std::string format = InferFormat(files[0], config);
  spdlog::info("Input format: {}, {} file(s)", format, files.size());

  if (format == "filterbank") {
    if (files.size() != 1) {
      throw std::runtime_error("only one filterbank file can be searched");
    }
    auto source = std::make_unique<FilterbankSource>(files[0], config);
    config.ValidateForInput(source->tsamp());
    return source;
  }
  auto source = std::make_unique<FilesSource>(files, format, config);
  spdlog::info(
      "Max sampling time = {:.6e} s, checking pipeline config parameter values",
      source->tsamp_max());
  config.ValidateForInput(source->tsamp_max());
  return source;
}

}  // namespace origami
