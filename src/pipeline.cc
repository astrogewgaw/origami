#include "origami/pipeline.h"

#include <omp.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

#include "origami/clustering.h"
#include "origami/coords.h"
#include "origami/dedisp.h"
#include "origami/dmselect.h"
#include "origami/folding.h"
#include "origami/io/output.h"
#include "origami/io/presto.h"
#include "origami/io/sigproc.h"
#include "origami/logging.h"
#include "origami/parallel.h"
#include "origami/periodogram.h"

namespace fs = std::filesystem;

namespace og {

  std::vector<Peak> search_timeseries(std::span<float> data, double tsamp, double dm,
                                      const Config& config, int nthreads) {
    // Pre-processing is common to all ranges
    deredden(data, tsamp, config.dereddening.rmed_width, config.dereddening.rmed_minpts);
    normalise(data);
    std::vector<Peak> peaks;
    for (const SearchRange& rng : config.ranges) {
      Periodogram pg = periodogram(data, tsamp, rng.ffa_search, nthreads);
      pg.dm = dm;
      const auto found = find_peaks(pg, rng.find_peaks);
      peaks.insert(peaks.end(), found.begin(), found.end());
    }
    return peaks;
  }

  namespace {
    double median(std::vector<double> v) {
      std::sort(v.begin(), v.end());
      const std::size_t n = v.size();
      return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    }

    /* Galactic DM |sin b| cap on the maximum DM, if configured. */
    double apply_dmsinb_cap(double dm_end, const Config& config, const Metadata& md) {
      if (!config.dmselect.dmsinb_max) return dm_end;
      if (!md.has_coords) throw std::runtime_error("dmsinb_max requires sky coordinates");
      const double gb = galactic_latitude(md.ra_deg, md.dec_deg);
      const double cap = *config.dmselect.dmsinb_max / std::abs(std::sin(gb * M_PI / 180.0));
      spdlog::info(
          "Applying DM|sin b| cap of {:.4f}: at b = {:.2f} deg this means a max DM of "
          "{:.4f}",
          *config.dmselect.dmsinb_max, gb, cap);
      return std::min(dm_end, cap);
    }

    /* Thread split: outer loop over n items, inner threads for each item. */
    std::pair<int, int> split_threads(int nthreads, std::size_t nitems) {
      const int outer
          = static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(nthreads, nitems)));
      return {outer, std::max(1, nthreads / outer)};
    }
  }  // namespace

  /* ------------------------------------------------------------------------------------ */

  class Source {
  public:
    virtual ~Source() = default;
    /* Selected DM trials, in increasing order. */
    virtual const std::vector<double>& dms() const = 0;
    virtual double tobs_median() const = 0;
    virtual double fmin() const = 0;
    virtual double fmax() const = 0;
    /* Calls fn(index, data, tsamp, inner_threads) for every selected DM, in parallel. */
    using Callback = std::function<void(std::size_t, std::span<float>, double, int)>;
    virtual void for_each(const Callback& fn, int nthreads) = 0;
    /* Load the (raw) time series of the given selected DMs. */
    virtual std::vector<TimeSeries> load(const std::vector<double>& dms, int nthreads) = 0;
  };

  /* Dedispersed time series files: PRESTO .inf/.dat, or SIGPROC .tim. */
  class FilesSource : public Source {
  public:
    FilesSource(const std::vector<std::string>& files, const std::string& format,
                const Config& config)
        : format(format) {
      for (const auto& f : files) {
        if (format == "presto") {
          const auto inf = priwo::presto::readinf(f);
          metas.push_back(presto::metadata(inf, f));
          tsamps.push_back(inf.dt);
        } else {
          const auto hdr = priwo::sigproc::readhdr(f);
          metas.push_back(sigproc::metadata(hdr, f));
          tsamps.push_back(sigproc::sampling_time(hdr, f));
        }
      }
      if (metas.empty()) throw std::runtime_error("no input files");

      double dm_start = config.dmselect.min.value_or(
          std::min_element(metas.begin(), metas.end(), [](auto& a, auto& b) {
            return a.dm < b.dm;
          })->dm);
      double dm_end = config.dmselect.max.value_or(
          std::max_element(metas.begin(), metas.end(), [](auto& a, auto& b) {
            return a.dm < b.dm;
          })->dm);
      for (const auto& md : metas)
        if (md.ra_deg != metas[0].ra_deg || md.dec_deg != metas[0].dec_deg)
          throw std::runtime_error("coordinates are NOT identical across all time series");
      dm_end = apply_dmsinb_cap(dm_end, config, metas[0]);
      spdlog::info("Selecting DM trials in the range {:.4f} to {:.4f}", dm_start, dm_end);

      // Band parameters: inferred from the files if possible, else from the config
      bool inferred = std::all_of(metas.begin(), metas.end(), [](auto& m) { return m.has_band; });
      if (inferred) {
        for (const auto& m : metas)
          if (m.fmin != metas[0].fmin || m.fmax != metas[0].fmax || m.nchans != metas[0].nchans)
            inferred = false;
      }
      if (inferred) {
        fmin_ = metas[0].fmin;
        fmax_ = metas[0].fmax;
        nchans = metas[0].nchans;
        spdlog::info(
            "Inferred observing band parameters from input files: fmin = {:.3f}, "
            "fmax = {:.3f}, nchans = {}",
            fmin_, fmax_, nchans);
      } else {
        if (!config.data.fmin || !config.data.fmax || !config.data.nchans)
          throw std::runtime_error(
              "cannot infer the observing band from the input files: you "
              "MUST specify data.fmin, data.fmax and data.nchans");
        fmin_ = *config.data.fmin;
        fmax_ = *config.data.fmax;
        nchans = *config.data.nchans;
      }

      std::vector<double> all_dms;
      for (std::size_t i = 0; i < metas.size(); ++i) {
        // Later files with the same DM override earlier ones, as a Python dict would
        by_dm[metas[i].dm] = i;
      }
      for (const auto& [dm, i] : by_dm) all_dms.push_back(dm);
      selected = select_dms(all_dms, dm_start, dm_end, fmin_, fmax_, nchans, config.wmin());
      spdlog::info("Selected {} DM trials for processing", selected.size());

      std::vector<double> tobs;
      for (const auto& m : metas) tobs.push_back(m.tobs);
      tobs_med = median(tobs);
      tsamp_max = *std::max_element(tsamps.begin(), tsamps.end());
    }

    const std::vector<double>& dms() const override { return selected; }
    double tobs_median() const override { return tobs_med; }
    double fmin() const override { return fmin_; }
    double fmax() const override { return fmax_; }

    TimeSeries load_one(double dm) const {
      const std::string& f = metas[by_dm.at(dm)].fname;
      TimeSeries ts = format == "presto" ? presto::load(f) : sigproc::load_timeseries(f);
      ts.meta.fname = f;
      return ts;
    }

    void for_each(const Callback& fn, int nthreads) override {
      const auto split = split_threads(nthreads, selected.size());
      const int outer = split.first, inner = split.second;
      const auto n = static_cast<std::ptrdiff_t>(selected.size());
      ExceptionCollector errors;
#pragma omp parallel for num_threads(outer) schedule(dynamic)
      for (std::ptrdiff_t i = 0; i < n; ++i)
        errors.run([&] {
          TimeSeries ts = load_one(selected[i]);
          fn(static_cast<std::size_t>(i), ts.data, ts.tsamp, inner);
        });
      errors.rethrow();
    }

    std::vector<TimeSeries> load(const std::vector<double>& dms, int) override {
      std::vector<TimeSeries> out;
      for (const double dm : dms) out.push_back(load_one(dm));
      return out;
    }

    double tsamp_max = 0.0;

  private:
    std::string format;
    std::vector<Metadata> metas;
    std::vector<double> tsamps;
    std::map<double, std::size_t> by_dm;
    std::vector<double> selected;
    double fmin_ = 0, fmax_ = 0, tobs_med = 0;
    std::size_t nchans = 0;
  };

  /* A SIGPROC filterbank, dedispersed with dmt in batches of DM trials. */
  class FilterbankSource : public Source {
  public:
    FilterbankSource(const std::string& fname, const Config& config)
        : reader(fname), config(config) {
      meta = reader.metadata();
      if (!meta.has_band) throw std::runtime_error(fname + ": missing fch1/foff in the header");

      // Largest integer time scrunch compatible with the requested phase resolutions
      double tres = std::numeric_limits<double>::max();
      for (const auto& r : config.ranges)
        tres = std::min(
            tres, r.ffa_search.period_min / std::max(r.ffa_search.bins_min, r.candidates.bins));
      tscrunch = config.dedispersion.tscrunch;
      if (tscrunch == 0)
        tscrunch = std::max<std::size_t>(1, static_cast<std::size_t>(tres / reader.tsamp()));
      tsamp = reader.tsamp() * tscrunch;
      spdlog::info(
          "Filterbank: {} channels, {:.3f} to {:.3f} MHz, {} samples of {:.3e} s; "
          "time scrunch factor {} -> {:.3e} s",
          reader.nchans(), meta.fmin, meta.fmax, reader.nsamp(), reader.tsamp(), tscrunch, tsamp);

      const double dm_start = config.dmselect.min.value_or(0.0);
      if (!config.dmselect.max)
        throw std::runtime_error("dmselect.max is required for filterbank input");
      const double dm_end = apply_dmsinb_cap(*config.dmselect.max, config, meta);
      const auto grid = dm_grid(meta.fmin, meta.fmax, reader.nchans(), tsamp, config.wmin(),
                                config.dedispersion.max_snr_loss, dm_start, dm_end);
      requested.assign(grid.begin(), grid.end());
      spdlog::info("DM grid: {} trials from {:.3f} to {:.3f}", requested.size(), requested.front(),
                   requested.back());

      // Determine the actual (rounded) DMs with a probe run on a small DM batch would be
      // costly; instead, the final DMs are taken from each batch as it is dedispersed.
      const double nds = static_cast<double>(reader.nsamp() / tscrunch);
      const double bytes_per_dm = nds * sizeof(float);
      batch = std::max<std::size_t>(1, static_cast<std::size_t>(config.dedispersion.max_memory_gb
                                                                * (1u << 30) / bytes_per_dm));
      spdlog::info("Dedispersing in batches of up to {} DM trials", batch);
      tobs = nds * tsamp;
    }

    const std::vector<double>& dms() const override { return final_dms; }
    double tobs_median() const override { return tobs_actual > 0 ? tobs_actual : tobs; }
    double fmin() const override { return meta.fmin; }
    double fmax() const override { return meta.fmax; }
    double tsamp_value() const { return tsamp; }

    void for_each(const Callback& fn, int nthreads) override {
      final_dms.clear();
      for (std::size_t b0 = 0; b0 < requested.size(); b0 += batch) {
        const std::vector<double> sub(requested.begin() + b0,
                                      requested.begin() + std::min(requested.size(), b0 + batch));
        DedispersedBlock blk;
        {
          log::Timer t("dedispersion");
          blk = dedisperse(reader, tscrunch, sub, nthreads);
        }
        tobs_actual = blk.nsamp * blk.tsamp;
        const std::size_t base = final_dms.size();
        // Drop DMs already produced by a previous batch (identical after rounding)
        std::vector<std::size_t> rows;
        for (std::size_t i = 0; i < blk.dms.size(); ++i)
          if (final_dms.empty() || blk.dms[i] > final_dms.back()) {
            final_dms.push_back(blk.dms[i]);
            rows.push_back(i);
          }
        const auto split = split_threads(nthreads, rows.size());
        const int outer = split.first, inner = split.second;
        const auto n = static_cast<std::ptrdiff_t>(rows.size());
        ExceptionCollector errors;
#pragma omp parallel for num_threads(outer) schedule(dynamic)
        for (std::ptrdiff_t i = 0; i < n; ++i)
          errors.run([&] {
            fn(base + i, std::span<float>(blk.row(rows[i]), blk.nsamp), blk.tsamp, inner);
          });
        errors.rethrow();
      }
    }

    std::vector<TimeSeries> load(const std::vector<double>& dms, int nthreads) override {
      const DedispersedBlock blk = dedisperse(reader, tscrunch, dms, nthreads);
      std::vector<TimeSeries> out;
      for (const double dm : dms) {
        // Pick the row with the closest DM
        std::size_t best = 0;
        for (std::size_t i = 1; i < blk.dms.size(); ++i)
          if (std::abs(blk.dms[i] - dm) < std::abs(blk.dms[best] - dm)) best = i;
        TimeSeries ts;
        ts.data.assign(blk.row(best), blk.row(best) + blk.nsamp);
        ts.tsamp = blk.tsamp;
        ts.meta = meta;
        ts.meta.dm = dm;
        ts.meta.tobs = ts.length();
        out.push_back(std::move(ts));
      }
      return out;
    }

  private:
    sigproc::FilterbankReader reader;
    const Config& config;
    Metadata meta;
    std::size_t tscrunch = 1, batch = 1;
    double tsamp = 0, tobs = 0, tobs_actual = 0;
    std::vector<double> requested, final_dms;
  };

  /* ------------------------------------------------------------------------------------ */

  Pipeline::Pipeline(Config config, int nthreads)
      : config_(std::move(config)), nthreads_(std::max(1, nthreads)) {}
  Pipeline::~Pipeline() = default;

  void Pipeline::prepare(const std::vector<std::string>& files) {
    log::Timer t("prepare");
    spdlog::info("Preparing pipeline");
    if (files.empty()) throw std::runtime_error("no input files");
    std::string format = config_.data.format;
    if (format.empty()) {
      const std::string ext = fs::path(files[0]).extension().string();
      format = ext == ".inf" ? "presto" : ext == ".fil" ? "filterbank" : "sigproc";
    }
    if (format == "sigproc"
        && sigproc::num_channels(priwo::sigproc::readhdr(files[0]), files[0]) > 1)
      format = "filterbank";
    spdlog::info("Input format: {}, {} file(s)", format, files.size());

    if (format == "filterbank") {
      if (files.size() != 1) throw std::runtime_error("only one filterbank file can be searched");
      auto src = std::make_unique<FilterbankSource>(files[0], config_);
      config_.validate_for_input(src->tsamp_value());
      source_ = std::move(src);
    } else {
      auto src = std::make_unique<FilesSource>(files, format, config_);
      spdlog::info("Max sampling time = {:.6e} s, checking pipeline config parameter values",
                   src->tsamp_max);
      config_.validate_for_input(src->tsamp_max);
      source_ = std::move(src);
    }
    omp_set_max_active_levels(2);
    spdlog::info("Pipeline ready");
  }

  void Pipeline::search() {
    log::Timer t("search");
    spdlog::info("Running search");
    std::vector<std::vector<Peak>> per_dm;
    std::mutex mtx;
    source_->for_each(
        [&](std::size_t idx, std::span<float> data, double tsamp, int inner) {
          const double dm = source_->dms()[idx];
          auto found = search_timeseries(data, tsamp, dm, config_, inner);
          spdlog::debug("Done searching DM = {:.3f}, peaks found: {}", dm, found.size());
          std::lock_guard lock(mtx);
          if (per_dm.size() <= idx) per_dm.resize(idx + 1);
          per_dm[idx] = std::move(found);
        },
        nthreads_);
    peaks_.clear();
    for (auto& v : per_dm) peaks_.insert(peaks_.end(), v.begin(), v.end());
    std::stable_sort(peaks_.begin(), peaks_.end(),
                     [](const Peak& a, const Peak& b) { return a.period < b.period; });
    spdlog::info("Total peaks found: {}", peaks_.size());
  }

  void Pipeline::cluster_peaks() {
    if (peaks_.empty()) {
      spdlog::info("No peaks found: skipping clustering");
      return;
    }
    const double clrad = config_.clustering.radius / source_->tobs_median();
    std::vector<double> freqs;
    for (const auto& p : peaks_) freqs.push_back(p.freq);
    for (const auto& ids : cluster1d(freqs, clrad, /*already_sorted=*/true)) {
      PeakCluster cl;
      for (const std::size_t i : ids) cl.peaks.push_back(peaks_[i]);
      clusters_.push_back(std::move(cl));
    }
    spdlog::info("Total clusters found: {}", clusters_.size());
  }

  void Pipeline::flag_harmonics() {
    if (clusters_.empty()) return;
    og::flag_harmonics(clusters_, source_->tobs_median(), source_->fmin(), source_->fmax(),
                       config_.harmonic_flagging);
    const auto nh = std::count_if(clusters_.begin(), clusters_.end(),
                                  [](const auto& c) { return c.is_harmonic(); });
    spdlog::info("Harmonics flagged: {}", nh);
    spdlog::info("Fundamental clusters: {}", clusters_.size() - nh);
  }

  void Pipeline::apply_candidate_filters() {
    const auto& f = config_.candidate_filters;
    filtered_.clear();
    for (std::size_t i = 0; i < clusters_.size(); ++i) {
      const Peak& c = clusters_[i].centre();
      if (f.dm_min && !(c.dm >= *f.dm_min)) continue;
      if (f.snr_min && !(c.snr >= *f.snr_min)) continue;
      if (f.remove_harmonics && clusters_[i].is_harmonic()) continue;
      filtered_.push_back(i);
    }
    if (f.max_number) {
      std::stable_sort(filtered_.begin(), filtered_.end(), [&](std::size_t a, std::size_t b) {
        return clusters_[a].centre().snr > clusters_[b].centre().snr;
      });
      if (filtered_.size() > *f.max_number) {
        spdlog::warn(
            "Number of clusters remaining ({}) exceeds the maximum number of "
            "candidates ({}); the faintest will not be saved",
            filtered_.size(), *f.max_number);
        filtered_.resize(*f.max_number);
      }
    }
    spdlog::info("Candidate filters applied. Clusters remaining: {}", filtered_.size());
  }

  void Pipeline::build_candidates() {
    log::Timer t("build_candidates");
    std::vector<std::size_t> order = filtered_;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return clusters_[a].centre().snr > clusters_[b].centre().snr;
    });
    if (order.empty()) {
      spdlog::info("No clusters: no candidates to build");
      return;
    }
    // Group by DM, so that every time series is loaded once
    std::vector<double> dms;
    for (const std::size_t i : order) {
      const double dm = clusters_[i].centre().dm;
      if (std::find(dms.begin(), dms.end(), dm) == dms.end()) dms.push_back(dm);
    }
    std::vector<TimeSeries> series = source_->load(dms, nthreads_);
    const auto nser = static_cast<std::ptrdiff_t>(series.size());
    ExceptionCollector errors;
#pragma omp parallel for num_threads(nthreads_) schedule(dynamic)
    for (std::ptrdiff_t i = 0; i < nser; ++i)
      errors.run([&] {
        deredden(series[i].data, series[i].tsamp, config_.dereddening.rmed_width,
                 config_.dereddening.rmed_minpts);
        normalise(series[i].data);
      });
    errors.rethrow();

    std::vector<std::optional<Candidate>> built(order.size());
    const auto ncand = static_cast<std::ptrdiff_t>(order.size());
#pragma omp parallel for num_threads(nthreads_) schedule(dynamic)
    for (std::ptrdiff_t k = 0; k < ncand; ++k) {
      const PeakCluster& cl = clusters_[order[k]];
      const Peak& centre = cl.centre();
      const auto it = std::find(dms.begin(), dms.end(), centre.dm);
      const TimeSeries& ts = series[it - dms.begin()];
      try {
        const SearchRange& rng = config_.search_range(centre.period);
        std::optional<std::size_t> subints = rng.candidates.subints;
        if (subints && *subints * centre.period >= ts.length()) subints.reset();
        Candidate cand;
        cand.params = centre;
        cand.tsmeta = ts.meta;
        cand.peaks = cl.peaks;
        cand.subints = fold(ts.data, ts.tsamp, centre.period, rng.candidates.bins, subints);
        built[k] = std::move(cand);
      } catch (const std::exception& err) {
        spdlog::error("Failed to build candidate at P = {:.9f} s, DM = {:.3f}: {}", centre.period,
                      centre.dm, err.what());
      }
    }
    for (auto& c : built)
      if (c) candidates_.push_back(std::move(*c));
    std::stable_sort(
        candidates_.begin(), candidates_.end(),
        [](const Candidate& a, const Candidate& b) { return a.params.snr > b.params.snr; });
    spdlog::info("Total candidates: {}", candidates_.size());
  }

  void Pipeline::save_products(const std::string& outdir) const {
    if (peaks_.empty()) {
      spdlog::info("No peaks found: no data products to save");
      return;
    }
    fs::create_directories(outdir);
    const fs::path dir(outdir);
    output::write_peaks_csv((dir / "peaks.csv").string(), peaks_);
    if (!clusters_.empty()) output::write_clusters_csv((dir / "clusters.csv").string(), clusters_);
    if (!candidates_.empty())
      output::write_candidates_csv((dir / "candidates.csv").string(), candidates_);
    const auto n = static_cast<std::ptrdiff_t>(candidates_.size());
    ExceptionCollector errors;
#pragma omp parallel for num_threads(nthreads_)
    for (std::ptrdiff_t i = 0; i < n; ++i)
      errors.run([&] {
        char name[64];
        std::snprintf(name, sizeof(name), "candidate_%04td.json", i);
        output::write_candidate_json((dir / name).string(), candidates_[i]);
      });
    errors.rethrow();
    spdlog::info("Data products written to {}", outdir);
  }

  void Pipeline::process(const std::vector<std::string>& files, const std::string& outdir) {
    log::Timer t("pipeline");
    prepare(files);
    search();
    cluster_peaks();
    flag_harmonics();
    // Filters apply *after* harmonic flagging
    apply_candidate_filters();
    build_candidates();
    save_products(outdir);
  }

}  // namespace og
