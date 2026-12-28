// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/pipeline.h"

#include <algorithm>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <format>
#include <map>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "origami/candidate.h"
#include "origami/clustering.h"
#include "origami/config.h"
#include "origami/folding.h"
#include "origami/harmonics.h"
#include "origami/io/output.h"
#include "origami/logging.h"
#include "origami/parallel.h"
#include "origami/peaks.h"
#include "origami/periodogram.h"
#include "origami/source.h"
#include "origami/timeseries.h"
#include "spdlog/spdlog.h"

namespace fs = std::filesystem;

namespace origami {

namespace {
// Throws if a directory holds results, which would mix with those of a new
// search.
void CheckNoResults(const std::string& outdir) {
  if (!fs::is_directory(outdir)) return;
  for (const auto& entry : fs::directory_iterator(outdir)) {
    const std::string name = entry.path().filename().string();
    if (name == "peaks.csv" || name == "clusters.csv" ||
        name == "candidates.csv" ||
        (name.starts_with("candidate_") && name.ends_with(".json"))) {
      throw std::runtime_error(std::format(
          "the output directory {} already holds results ({}): remove them, or "
          "choose another directory",
          outdir, name));
    }
  }
}
}  // namespace

std::vector<Peak> SearchTimeSeries(std::span<float> data, double tsamp,
                                   double dm, const Config& config,
                                   int nthreads) {
  // Pre-processing is common to all ranges
  Deredden(data, tsamp, config.dereddening.rmed_width,
           config.dereddening.rmed_minpts);
  Normalise(data);
  std::vector<Peak> peaks;
  for (const SearchRange& rng : config.ranges) {
    Periodogram pg = ComputePeriodogram(data, tsamp, rng.ffa_search, nthreads);
    pg.dm = dm;
    const auto found = FindPeaks(pg, rng.find_peaks);
    peaks.insert(peaks.end(), found.begin(), found.end());
  }
  return peaks;
}

Pipeline::Pipeline(Config config, int nthreads)
    : config_(std::move(config)), nthreads_(std::max(1, nthreads)) {}

void Pipeline::Prepare(const std::vector<std::string>& files) {
  ScopedTimer timer("prepare");
  spdlog::info("Preparing pipeline");
  source_ = OpenSource(files, config_);
  // One level for the loops over DM trials, one for the periodogram of each
  SetMaxParallelLevels(2);
  spdlog::info("Pipeline ready");
}

void Pipeline::Search() {
  ScopedTimer timer("search");
  spdlog::info("Running search");
  std::vector<std::vector<Peak>> per_dm;
  std::mutex mtx;
  source_->ForEach(
      [&](size_t idx, std::span<float> data, double tsamp, int inner) {
        const double dm = source_->dms()[idx];
        std::vector<Peak> found;
        try {
          found = SearchTimeSeries(data, tsamp, dm, config_, inner);
        } catch (const std::exception& err) {
          throw std::runtime_error(
              std::format("cannot search DM = {:.3f}: {}", dm, err.what()));
        }
        spdlog::debug("Done searching DM = {:.3f}, peaks found: {}", dm,
                      found.size());
        std::scoped_lock lock(mtx);
        if (per_dm.size() <= idx) per_dm.resize(idx + 1);
        per_dm[idx] = std::move(found);
      },
      nthreads_);
  peaks_.clear();
  for (auto& v : per_dm) peaks_.insert(peaks_.end(), v.begin(), v.end());
  std::stable_sort(
      peaks_.begin(), peaks_.end(),
      [](const Peak& a, const Peak& b) { return a.period < b.period; });
  spdlog::info("Total peaks found: {}", peaks_.size());
}

void Pipeline::ClusterPeaks() {
  if (peaks_.empty()) {
    spdlog::info("No peaks found: skipping clustering");
    return;
  }
  const double clrad = config_.clustering.radius / source_->tobs_median();
  std::vector<double> freqs;
  freqs.reserve(peaks_.size());
  for (const auto& p : peaks_) freqs.push_back(p.freq);
  for (const auto& ids : Cluster1d(freqs, clrad, /*already_sorted=*/true)) {
    PeakCluster cl;
    for (const size_t i : ids) cl.peaks.push_back(peaks_[i]);
    clusters_.push_back(std::move(cl));
  }
  spdlog::info("Total clusters found: {}", clusters_.size());
}

void Pipeline::FlagHarmonics() {
  if (clusters_.empty()) return;
  origami::FlagHarmonics(clusters_, source_->tobs_median(), source_->fmin(),
                         source_->fmax(), config_.harmonic_flagging);
  const auto nh = std::count_if(clusters_.begin(), clusters_.end(),
                                [](const auto& c) { return c.is_harmonic(); });
  spdlog::info("Harmonics flagged: {}", nh);
  spdlog::info("Fundamental clusters: {}", clusters_.size() - nh);
}

void Pipeline::ApplyCandidateFilters() {
  const auto& f = config_.candidate_filters;
  filtered_.clear();
  for (size_t i = 0; i < clusters_.size(); ++i) {
    const Peak& c = clusters_[i].Centre();
    if (f.dm_min && !(c.dm >= *f.dm_min)) continue;
    if (f.snr_min && !(c.snr >= *f.snr_min)) continue;
    if (f.remove_harmonics && clusters_[i].is_harmonic()) continue;
    filtered_.push_back(i);
  }
  if (f.max_number) {
    std::stable_sort(
        filtered_.begin(), filtered_.end(), [&](size_t a, size_t b) {
          return clusters_[a].Centre().snr > clusters_[b].Centre().snr;
        });
    if (filtered_.size() > *f.max_number) {
      spdlog::warn(
          "Number of clusters remaining ({}) exceeds the maximum number of "
          "candidates ({}); the faintest will not be saved",
          filtered_.size(), *f.max_number);
      filtered_.resize(*f.max_number);
    }
  }
  spdlog::info("Candidate filters applied. Clusters remaining: {}",
               filtered_.size());
}

void Pipeline::BuildCandidates() {
  ScopedTimer timer("build_candidates");
  std::vector<size_t> order = filtered_;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return clusters_[a].Centre().snr > clusters_[b].Centre().snr;
  });
  if (order.empty()) {
    spdlog::info("No clusters: no candidates to build");
    return;
  }
  // Group by DM, so that every time series is loaded once
  std::map<double, std::vector<size_t>> by_dm;  // indices in order
  for (size_t k = 0; k < order.size(); ++k) {
    by_dm[clusters_[order[k]].Centre().dm].push_back(k);
  }
  std::vector<double> dms;
  std::vector<std::vector<size_t>> groups;
  for (auto& [dm, group] : by_dm) {
    dms.push_back(dm);
    groups.push_back(std::move(group));
  }

  std::vector<std::optional<Candidate>> built(order.size());
  auto build = [&](size_t i, TimeSeries& ts, int inner) {
    Deredden(ts.data, ts.tsamp, config_.dereddening.rmed_width,
             config_.dereddening.rmed_minpts);
    Normalise(ts.data);
    ParallelFor(groups[i].size(), inner, [&](size_t g) {
      const size_t k = groups[i][g];
      const PeakCluster& cl = clusters_[order[k]];
      const Peak& centre = cl.Centre();
      try {
        const SearchRange& rng = config_.FindSearchRange(centre.period);
        std::optional<size_t> subints = rng.candidates.subints;
        if (subints && *subints * centre.period >= ts.length()) subints.reset();
        Candidate cand;
        cand.params = centre;
        cand.tsmeta = ts.meta;
        cand.peaks = cl.peaks;
        cand.subints = Fold(ts.data, ts.tsamp, centre.period,
                            rng.candidates.bins, subints);
        built[k] = std::move(cand);
      } catch (const std::exception& err) {
        spdlog::error(
            "Failed to build candidate at P = {:.9f} s, DM = {:.3f}: {}",
            centre.period, centre.dm, err.what());
      }
    });
  };
  source_->Load(dms, build, nthreads_);
  for (auto& c : built) {
    if (c) candidates_.push_back(std::move(*c));
  }
  std::stable_sort(candidates_.begin(), candidates_.end(),
                   [](const Candidate& a, const Candidate& b) {
                     return a.params.snr > b.params.snr;
                   });
  spdlog::info("Total candidates: {}", candidates_.size());
}

void Pipeline::SaveCandidates(const std::string& outdir) const {
  const fs::path dir(outdir);
  output::WriteCandidatesCsv((dir / "candidates.csv").string(), candidates_);
  ParallelFor(candidates_.size(), nthreads_, [&](size_t i) {
    const std::string name = std::format("candidate_{:04}.json", i);
    output::WriteCandidateJson((dir / name).string(), candidates_[i]);
  });
  spdlog::info("Data products written to {}", outdir);
}

void Pipeline::Process(const std::vector<std::string>& files,
                       const std::string& outdir) {
  ScopedTimer timer("pipeline");
  CheckNoResults(outdir);
  Prepare(files);
  const fs::path dir(outdir);
  fs::create_directories(dir);
  Search();
  // Saved at once, so that a later failure does not lose the search
  output::WritePeaksCsv((dir / "peaks.csv").string(), peaks_);
  ClusterPeaks();
  FlagHarmonics();
  output::WriteClustersCsv((dir / "clusters.csv").string(), clusters_);
  // Filters apply *after* harmonic flagging
  ApplyCandidateFilters();
  BuildCandidates();
  SaveCandidates(outdir);
}

}  // namespace origami
