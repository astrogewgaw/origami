// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/config.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "spdlog/spdlog.h"
#include "toml++/toml.hpp"

namespace origami {

namespace {
[[noreturn]] void Fail(const std::string& msg) {
  throw std::runtime_error("config: " + msg);
}

// Forbid unknown keys, as riptide's pydantic models do (extra="forbid").
void CheckKeys(const toml::table& t, const std::string& where,
               const std::set<std::string>& allowed) {
  for (const auto& [k, v] : t) {
    if (!allowed.count(std::string(k.str()))) {
      Fail(std::format("unknown key '{}' in [{}]", k.str(), where));
    }
  }
}

const toml::table* Subtable(const toml::table& t, const std::string& key,
                            bool required, const std::string& where) {
  const auto* node = t.get(key);
  if (!node) {
    if (required) {
      Fail(
          std::format("missing [{}{}]", where.empty() ? "" : where + ".", key));
    }
    return nullptr;
  }
  const auto* sub = node->as_table();
  if (!sub) Fail(std::format("'{}' must be a table", key));
  return sub;
}

std::optional<double> OptDouble(const toml::table& t, const std::string& key) {
  const auto* node = t.get(key);
  if (!node) return std::nullopt;
  if (const auto v = node->value<double>()) return v;
  Fail(std::format("'{}' must be a number", key));
}

std::optional<size_t> OptSize(const toml::table& t, const std::string& key) {
  const auto* node = t.get(key);
  if (!node) return std::nullopt;
  const auto v = node->value<int64_t>();
  if (!v || *v <= 0) Fail(std::format("'{}' must be a positive integer", key));
  return static_cast<size_t>(*v);
}

void Get(const toml::table& t, const std::string& key, double& out,
         bool positive = true) {
  if (auto v = OptDouble(t, key)) {
    if (positive && !(*v > 0)) Fail(std::format("'{}' must be > 0", key));
    out = *v;
  }
}

void Get(const toml::table& t, const std::string& key, size_t& out) {
  if (auto v = OptSize(t, key)) out = *v;
}

void Get(const toml::table& t, const std::string& key, bool& out) {
  const auto* node = t.get(key);
  if (!node) return;
  if (!node->is_boolean()) Fail(std::format("'{}' must be a boolean", key));
  out = node->as_boolean()->get();
}

double RequireDouble(const toml::table& t, const std::string& key,
                     const std::string& where) {
  const auto v = OptDouble(t, key);
  if (!v) Fail(std::format("missing '{}' in [{}]", key, where));
  if (!(*v > 0)) Fail(std::format("'{}' must be > 0", key));
  return *v;
}

size_t RequireSize(const toml::table& t, const std::string& key,
                   const std::string& where) {
  const auto v = OptSize(t, key);
  if (!v) Fail(std::format("missing '{}' in [{}]", key, where));
  return *v;
}

SearchRange ParseRange(const toml::table& t, size_t index) {
  const std::string where = std::format("ranges[{}]", index);
  CheckKeys(t, where, {"name", "ffa_search", "find_peaks", "candidates"});
  SearchRange r;
  if (auto name = t["name"].value<std::string>()) {
    r.name = *name;
  } else {
    Fail(std::format("missing 'name' in [{}]", where));
  }

  const toml::table* fs = Subtable(t, "ffa_search", true, where);
  const std::string wfs = where + ".ffa_search";
  CheckKeys(*fs, wfs,
            {"period_min", "period_max", "bins_min", "bins_max", "wtsp",
             "ducy_max", "half_precision"});
  r.ffa_search.period_min = RequireDouble(*fs, "period_min", wfs);
  r.ffa_search.period_max = RequireDouble(*fs, "period_max", wfs);
  r.ffa_search.bins_min = RequireSize(*fs, "bins_min", wfs);
  r.ffa_search.bins_max = RequireSize(*fs, "bins_max", wfs);
  Get(*fs, "wtsp", r.ffa_search.wtsp);
  Get(*fs, "ducy_max", r.ffa_search.ducy_max);
  Get(*fs, "half_precision", r.ffa_search.half_precision);
  if (!(r.ffa_search.wtsp > 1)) Fail("wtsp must be > 1");
  if (!(r.ffa_search.ducy_max < 1)) Fail("ducy_max must be < 1");
  if (r.ffa_search.period_max <= r.ffa_search.period_min) {
    Fail("period_max must be greater than period_min");
  }
  if (r.ffa_search.bins_max < r.ffa_search.bins_min) {
    Fail("bins_max must be greater than or equal to bins_min");
  }

  if (const toml::table* fp = Subtable(t, "find_peaks", false, where)) {
    CheckKeys(*fp, where + ".find_peaks",
              {"smin", "segwidth", "nstd", "minseg", "polydeg", "clrad"});
    Get(*fp, "smin", r.find_peaks.smin);
    Get(*fp, "segwidth", r.find_peaks.segwidth);
    Get(*fp, "nstd", r.find_peaks.nstd);
    Get(*fp, "minseg", r.find_peaks.minseg);
    Get(*fp, "polydeg", r.find_peaks.polydeg);
    Get(*fp, "clrad", r.find_peaks.clrad);
  }

  const toml::table* cd = Subtable(t, "candidates", true, where);
  CheckKeys(*cd, where + ".candidates", {"bins", "subints"});
  r.candidates.bins = RequireSize(*cd, "bins", where + ".candidates");
  // subints absent means 32; subints = 0 means "as many as fit in the data"
  if (const auto* node = cd->get("subints")) {
    const auto v = node->value<int64_t>();
    if (!v || *v < 0) Fail("subints must be a non-negative integer");
    r.candidates.subints = *v == 0 ? std::nullopt : std::optional<size_t>(*v);
  }
  return r;
}
}  // namespace

double Config::MinPulseWidth() const {
  double w =
      ranges.front().ffa_search.period_min / ranges.front().ffa_search.bins_min;
  for (const auto& r : ranges) {
    w = std::min(w, r.ffa_search.period_min / r.ffa_search.bins_min);
  }
  return w;
}

const SearchRange& Config::FindSearchRange(double period) const {
  std::vector<const SearchRange*> sorted;
  sorted.reserve(ranges.size());
  for (const auto& r : ranges) sorted.push_back(&r);
  std::stable_sort(sorted.begin(), sorted.end(),
                   [](const auto* a, const auto* b) {
                     return a->ffa_search.period_max < b->ffa_search.period_max;
                   });
  double pmin_global = sorted.front()->ffa_search.period_min;
  double pmax_global = sorted.front()->ffa_search.period_max;
  for (const auto* r : sorted) {
    pmin_global = std::min(pmin_global, r->ffa_search.period_min);
    pmax_global = std::max(pmax_global, r->ffa_search.period_max);
  }
  if (period < pmin_global) {
    spdlog::warn(
        "Given period={:.9f} is shorter than the minimum search period={:.9f}",
        period, pmin_global);
    return *sorted.front();
  }
  if (period >= pmax_global) return *sorted.back();
  for (const auto* r : sorted) {
    if (r->ffa_search.period_min <= period &&
        period < r->ffa_search.period_max) {
      return *r;
    }
  }
  return *sorted.back();
}

void Config::ValidateForInput(double tsamp_max) const {
  for (const auto& r : ranges) {
    const auto& s = r.ffa_search;
    if (s.bins_min * tsamp_max > s.period_min) {
      Fail(
          std::format("search range {:.3e} to {:.3e} seconds: requested phase "
                      "resolution is "
                      "too high w.r.t. coarsest input time series (tsamp = "
                      "{:.3e} seconds). "
                      "Use smaller bins_min or larger period_min.",
                      s.period_min, s.period_max, tsamp_max));
    }
    if (r.candidates.bins * tsamp_max > s.period_min) {
      Fail(std::format(
          "search range {:.3e} to {:.3e} seconds: cannot fold candidates with "
          "such high resolution ({} bins). The coarsest input time series "
          "({:.3e} "
          "seconds) does not allow it",
          s.period_min, s.period_max, r.candidates.bins, tsamp_max));
    }
  }
}

Config LoadConfig(const std::string& fname) {
  toml::table root;
  try {
    root = toml::parse_file(fname);
  } catch (const toml::parse_error& err) {
    Fail(std::format("{}: {}", fname, err.description()));
  }
  CheckKeys(root, "",
            {"processes", "data", "dmselect", "dedispersion", "dereddening",
             "ranges", "clustering", "harmonic_flagging", "candidate_filters"});
  Config c;
  Get(root, "processes", c.processes);

  if (const auto* t = Subtable(root, "data", false, "")) {
    CheckKeys(*t, "data", {"format", "fmin", "fmax", "nchans"});
    if (const auto* node = t->get("format")) {
      c.data.format = node->value_or(std::string());
      if (c.data.format != "presto" && c.data.format != "sigproc" &&
          c.data.format != "filterbank") {
        Fail("data.format must be one of: presto, sigproc, filterbank");
      }
    }
    c.data.fmin = OptDouble(*t, "fmin");
    c.data.fmax = OptDouble(*t, "fmax");
    c.data.nchans = OptSize(*t, "nchans");
  }
  if (const auto* t = Subtable(root, "dmselect", false, "")) {
    CheckKeys(*t, "dmselect", {"min", "max", "dmsinb_max"});
    c.dmselect.min = OptDouble(*t, "min");
    c.dmselect.max = OptDouble(*t, "max");
    c.dmselect.dmsinb_max = OptDouble(*t, "dmsinb_max");
  }
  if (const auto* t = Subtable(root, "dedispersion", false, "")) {
    CheckKeys(*t, "dedispersion",
              {"tscrunch", "max_snr_loss", "max_memory_gb"});
    // tscrunch = 0 means: the largest factor allowed by the search ranges
    if (const auto* node = t->get("tscrunch")) {
      const auto v = node->value<int64_t>();
      if (!v || *v < 0) Fail("tscrunch must be a non-negative integer");
      c.dedispersion.tscrunch = static_cast<size_t>(*v);
    }
    Get(*t, "max_snr_loss", c.dedispersion.max_snr_loss);
    Get(*t, "max_memory_gb", c.dedispersion.max_memory_gb);
  }
  if (const auto* t = Subtable(root, "dereddening", false, "")) {
    CheckKeys(*t, "dereddening", {"rmed_width", "rmed_minpts"});
    Get(*t, "rmed_width", c.dereddening.rmed_width);
    Get(*t, "rmed_minpts", c.dereddening.rmed_minpts);
  }

  const auto* ranges = root["ranges"].as_array();
  if (!ranges || ranges->empty()) {
    Fail("at least one [[ranges]] entry is required");
  }
  for (size_t i = 0; i < ranges->size(); ++i) {
    const auto* t = (*ranges)[i].as_table();
    if (!t) Fail("each [[ranges]] entry must be a table");
    c.ranges.push_back(ParseRange(*t, i));
  }
  for (size_t i = 1; i < c.ranges.size(); ++i) {
    if (c.ranges[i - 1].ffa_search.period_max !=
        c.ranges[i].ffa_search.period_min) {
      Fail(std::format("search ranges must be ordered and contiguous: {} != {}",
                       c.ranges[i - 1].ffa_search.period_max,
                       c.ranges[i].ffa_search.period_min));
    }
  }

  if (const auto* t = Subtable(root, "clustering", false, "")) {
    CheckKeys(*t, "clustering", {"radius"});
    Get(*t, "radius", c.clustering.radius);
  }
  if (const auto* t = Subtable(root, "harmonic_flagging", false, "")) {
    CheckKeys(*t, "harmonic_flagging",
              {"enable", "denom_max", "phase_distance_max", "dm_distance_max",
               "snr_distance_max"});
    Get(*t, "enable", c.harmonic_flagging.enable);
    size_t denom = c.harmonic_flagging.denom_max;
    Get(*t, "denom_max", denom);
    c.harmonic_flagging.denom_max = static_cast<int64_t>(denom);
    Get(*t, "phase_distance_max", c.harmonic_flagging.phase_distance_max);
    Get(*t, "dm_distance_max", c.harmonic_flagging.dm_distance_max);
    Get(*t, "snr_distance_max", c.harmonic_flagging.snr_distance_max);
  }
  if (const auto* t = Subtable(root, "candidate_filters", false, "")) {
    CheckKeys(*t, "candidate_filters",
              {"dm_min", "snr_min", "remove_harmonics", "max_number"});
    c.candidate_filters.dm_min = OptDouble(*t, "dm_min");
    c.candidate_filters.snr_min = OptDouble(*t, "snr_min");
    Get(*t, "remove_harmonics", c.candidate_filters.remove_harmonics);
    c.candidate_filters.max_number = OptSize(*t, "max_number");
  }
  return c;
}

}  // namespace origami
