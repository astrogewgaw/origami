#ifndef ORIGAMI_CONFIG_H_
#define ORIGAMI_CONFIG_H_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "origami/harmonics.h"
#include "origami/peaks.h"
#include "origami/periodogram.h"

namespace og {

  /* Mirrors riptide's pipeline configuration; TOML has no null, so absent keys mean None. */
  struct DataConfig {
    std::string format;  // "presto", "sigproc" or "filterbank"; empty = infer from extension
    std::optional<double> fmin, fmax;
    std::optional<std::size_t> nchans;
  };

  struct DMSelectConfig {
    std::optional<double> min, max, dmsinb_max;
  };

  /* Filterbank input only: how to build the DM trials with dmt. */
  struct DedispersionConfig {
    std::size_t tscrunch = 0;    // integer time scrunch factor; 0 = largest allowed
    double max_snr_loss = 0.05;  // dmt DM grid: S/N loss between DM trials
    double max_memory_gb = 8.0;  // memory budget for the dedispersed time series
  };

  struct DereddeningConfig {
    double rmed_width = 5.0;
    std::size_t rmed_minpts = 101;
  };

  struct CandidateConfig {
    std::size_t bins = 0;
    std::optional<std::size_t> subints = 32;
  };

  struct SearchRange {
    std::string name;
    SearchParams ffa_search;
    std::size_t fpmin = 8;  // accepted for compatibility; unused, as in riptide
    PeakParams find_peaks;
    CandidateConfig candidates;
  };

  struct ClusteringConfig {
    double radius = 0.2;
  };

  struct CandidateFilters {
    std::optional<double> dm_min, snr_min;
    bool remove_harmonics = false;
    std::optional<std::size_t> max_number;
  };

  struct Config {
    std::size_t processes = 1;
    DataConfig data;
    DMSelectConfig dmselect;
    DedispersionConfig dedispersion;
    DereddeningConfig dereddening;
    std::vector<SearchRange> ranges;
    ClusteringConfig clustering;
    HarmonicParams harmonic_flagging;
    CandidateFilters candidate_filters;

    /* Minimum pulse width searched for, in seconds: min(period_min / bins_min). */
    double wmin() const;
    /* The search range a candidate period falls into (riptide's get_search_range()). */
    const SearchRange& search_range(double period) const;
    /* Check resolution constraints against the coarsest input sampling time. */
    void validate_for_input(double tsamp_max) const;
  };

  /* Load and validate a TOML configuration file. Throws std::runtime_error on errors. */
  Config load_config(const std::string& fname);

}  // namespace og

#endif  // ORIGAMI_CONFIG_H_
