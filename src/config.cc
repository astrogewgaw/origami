#include "origami/config.h"

#include <spdlog/spdlog.h>

#include <algorithm>
#include <format>
#include <set>
#include <stdexcept>
#include <toml++/toml.hpp>

namespace og {

  namespace {
    [[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("config: " + msg); }

    /* Forbid unknown keys, as riptide's pydantic models do (extra="forbid"). */
    void check_keys(const toml::table& t, const std::string& where,
                    const std::set<std::string>& allowed) {
      for (const auto& [k, v] : t)
        if (!allowed.count(std::string(k.str())))
          fail(std::format("unknown key '{}' in [{}]", k.str(), where));
    }

    const toml::table* subtable(const toml::table& t, const std::string& key, bool required,
                                const std::string& where) {
      const auto* node = t.get(key);
      if (!node) {
        if (required) fail(std::format("missing [{}{}]", where.empty() ? "" : where + ".", key));
        return nullptr;
      }
      const auto* sub = node->as_table();
      if (!sub) fail(std::format("'{}' must be a table", key));
      return sub;
    }

    std::optional<double> opt_double(const toml::table& t, const std::string& key) {
      const auto* node = t.get(key);
      if (!node) return std::nullopt;
      if (auto v = node->value<double>()) return *v;
      fail(std::format("'{}' must be a number", key));
    }

    std::optional<std::size_t> opt_size(const toml::table& t, const std::string& key) {
      const auto* node = t.get(key);
      if (!node) return std::nullopt;
      const auto v = node->value<std::int64_t>();
      if (!v || *v <= 0) fail(std::format("'{}' must be a positive integer", key));
      return static_cast<std::size_t>(*v);
    }

    void get(const toml::table& t, const std::string& key, double& out, bool positive = true) {
      if (auto v = opt_double(t, key)) {
        if (positive && !(*v > 0)) fail(std::format("'{}' must be > 0", key));
        out = *v;
      }
    }

    void get(const toml::table& t, const std::string& key, std::size_t& out) {
      if (auto v = opt_size(t, key)) out = *v;
    }

    double require_double(const toml::table& t, const std::string& key, const std::string& where) {
      const auto v = opt_double(t, key);
      if (!v) fail(std::format("missing '{}' in [{}]", key, where));
      if (!(*v > 0)) fail(std::format("'{}' must be > 0", key));
      return *v;
    }

    std::size_t require_size(const toml::table& t, const std::string& key,
                             const std::string& where) {
      const auto v = opt_size(t, key);
      if (!v) fail(std::format("missing '{}' in [{}]", key, where));
      return *v;
    }

    SearchRange parse_range(const toml::table& t, std::size_t index) {
      const std::string where = std::format("ranges[{}]", index);
      check_keys(t, where, {"name", "ffa_search", "find_peaks", "candidates"});
      SearchRange r;
      if (auto name = t["name"].value<std::string>())
        r.name = *name;
      else
        fail(std::format("missing 'name' in [{}]", where));

      const toml::table* fs = subtable(t, "ffa_search", true, where);
      const std::string wfs = where + ".ffa_search";
      check_keys(*fs, wfs,
                 {"period_min", "period_max", "bins_min", "bins_max", "fpmin", "wtsp", "ducy_max"});
      r.ffa_search.period_min = require_double(*fs, "period_min", wfs);
      r.ffa_search.period_max = require_double(*fs, "period_max", wfs);
      r.ffa_search.bins_min = require_size(*fs, "bins_min", wfs);
      r.ffa_search.bins_max = require_size(*fs, "bins_max", wfs);
      get(*fs, "fpmin", r.fpmin);
      get(*fs, "wtsp", r.ffa_search.wtsp);
      get(*fs, "ducy_max", r.ffa_search.ducy_max);
      if (!(r.ffa_search.wtsp > 1)) fail("wtsp must be > 1");
      if (!(r.ffa_search.ducy_max < 1)) fail("ducy_max must be < 1");
      if (r.ffa_search.period_max <= r.ffa_search.period_min)
        fail("period_max must be greater than period_min");
      if (r.ffa_search.bins_max < r.ffa_search.bins_min)
        fail("bins_max must be greater than or equal to bins_min");

      if (const toml::table* fp = subtable(t, "find_peaks", false, where)) {
        check_keys(*fp, where + ".find_peaks",
                   {"smin", "segwidth", "nstd", "minseg", "polydeg", "clrad"});
        get(*fp, "smin", r.find_peaks.smin);
        get(*fp, "segwidth", r.find_peaks.segwidth);
        get(*fp, "nstd", r.find_peaks.nstd);
        get(*fp, "minseg", r.find_peaks.minseg);
        get(*fp, "polydeg", r.find_peaks.polydeg);
        get(*fp, "clrad", r.find_peaks.clrad);
      }

      const toml::table* cd = subtable(t, "candidates", true, where);
      check_keys(*cd, where + ".candidates", {"bins", "subints"});
      r.candidates.bins = require_size(*cd, "bins", where + ".candidates");
      // subints absent means 32; subints = 0 means "as many as fit in the data"
      if (const auto* node = cd->get("subints")) {
        const auto v = node->value<std::int64_t>();
        if (!v || *v < 0) fail("subints must be a non-negative integer");
        r.candidates.subints = *v == 0 ? std::nullopt : std::optional<std::size_t>(*v);
      }
      return r;
    }
  }  // namespace

  double Config::wmin() const {
    double w = ranges.front().ffa_search.period_min / ranges.front().ffa_search.bins_min;
    for (const auto& r : ranges) w = std::min(w, r.ffa_search.period_min / r.ffa_search.bins_min);
    return w;
  }

  const SearchRange& Config::search_range(double period) const {
    std::vector<const SearchRange*> sorted;
    for (const auto& r : ranges) sorted.push_back(&r);
    std::stable_sort(sorted.begin(), sorted.end(), [](const auto* a, const auto* b) {
      return a->ffa_search.period_max < b->ffa_search.period_max;
    });
    double pmin_global = sorted.front()->ffa_search.period_min;
    double pmax_global = sorted.front()->ffa_search.period_max;
    for (const auto* r : sorted) {
      pmin_global = std::min(pmin_global, r->ffa_search.period_min);
      pmax_global = std::max(pmax_global, r->ffa_search.period_max);
    }
    if (period < pmin_global) {
      spdlog::warn("Given period={:.9f} is shorter than the minimum search period={:.9f}", period,
                   pmin_global);
      return *sorted.front();
    }
    if (period >= pmax_global) return *sorted.back();
    for (const auto* r : sorted)
      if (r->ffa_search.period_min <= period && period < r->ffa_search.period_max) return *r;
    return *sorted.back();
  }

  void Config::validate_for_input(double tsamp_max) const {
    for (const auto& r : ranges) {
      const auto& s = r.ffa_search;
      if (s.bins_min * tsamp_max > s.period_min)
        fail(
            std::format("search range {:.3e} to {:.3e} seconds: requested phase resolution is "
                        "too high w.r.t. coarsest input time series (tsamp = {:.3e} seconds). "
                        "Use smaller bins_min or larger period_min.",
                        s.period_min, s.period_max, tsamp_max));
      if (r.candidates.bins * tsamp_max > s.period_min)
        fail(
            std::format("search range {:.3e} to {:.3e} seconds: cannot fold candidates with "
                        "such high resolution ({} bins). The coarsest input time series ({:.3e} "
                        "seconds) does not allow it",
                        s.period_min, s.period_max, r.candidates.bins, tsamp_max));
    }
  }

  Config load_config(const std::string& fname) {
    toml::table root;
    try {
      root = toml::parse_file(fname);
    } catch (const toml::parse_error& err) {
      fail(std::format("{}: {}", fname, err.description()));
    }
    check_keys(root, "",
               {"processes", "data", "dmselect", "dedispersion", "dereddening", "ranges",
                "clustering", "harmonic_flagging", "candidate_filters"});
    Config c;
    get(root, "processes", c.processes);

    if (const auto* t = subtable(root, "data", false, "")) {
      check_keys(*t, "data", {"format", "fmin", "fmax", "nchans"});
      if (auto f = (*t)["format"].value<std::string>()) c.data.format = *f;
      if (!c.data.format.empty() && c.data.format != "presto" && c.data.format != "sigproc"
          && c.data.format != "filterbank")
        fail("data.format must be one of: presto, sigproc, filterbank");
      c.data.fmin = opt_double(*t, "fmin");
      c.data.fmax = opt_double(*t, "fmax");
      c.data.nchans = opt_size(*t, "nchans");
    }
    if (const auto* t = subtable(root, "dmselect", false, "")) {
      check_keys(*t, "dmselect", {"min", "max", "dmsinb_max"});
      c.dmselect.min = opt_double(*t, "min");
      c.dmselect.max = opt_double(*t, "max");
      c.dmselect.dmsinb_max = opt_double(*t, "dmsinb_max");
    }
    if (const auto* t = subtable(root, "dedispersion", false, "")) {
      check_keys(*t, "dedispersion", {"tscrunch", "max_snr_loss", "max_memory_gb"});
      // tscrunch = 0 means: the largest factor allowed by the search ranges
      if (const auto* node = t->get("tscrunch")) {
        const auto v = node->value<std::int64_t>();
        if (!v || *v < 0) fail("tscrunch must be a non-negative integer");
        c.dedispersion.tscrunch = static_cast<std::size_t>(*v);
      }
      get(*t, "max_snr_loss", c.dedispersion.max_snr_loss);
      get(*t, "max_memory_gb", c.dedispersion.max_memory_gb);
    }
    if (const auto* t = subtable(root, "dereddening", false, "")) {
      check_keys(*t, "dereddening", {"rmed_width", "rmed_minpts"});
      get(*t, "rmed_width", c.dereddening.rmed_width);
      get(*t, "rmed_minpts", c.dereddening.rmed_minpts);
    }

    const auto* ranges = root["ranges"].as_array();
    if (!ranges || ranges->empty()) fail("at least one [[ranges]] entry is required");
    for (std::size_t i = 0; i < ranges->size(); ++i) {
      const auto* t = (*ranges)[i].as_table();
      if (!t) fail("each [[ranges]] entry must be a table");
      c.ranges.push_back(parse_range(*t, i));
    }
    for (std::size_t i = 1; i < c.ranges.size(); ++i)
      if (c.ranges[i - 1].ffa_search.period_max != c.ranges[i].ffa_search.period_min)
        fail(std::format("search ranges must be ordered and contiguous: {} != {}",
                         c.ranges[i - 1].ffa_search.period_max, c.ranges[i].ffa_search.period_min));

    if (const auto* t = subtable(root, "clustering", false, "")) {
      check_keys(*t, "clustering", {"radius"});
      get(*t, "radius", c.clustering.radius);
    }
    if (const auto* t = subtable(root, "harmonic_flagging", false, "")) {
      check_keys(*t, "harmonic_flagging",
                 {"denom_max", "phase_distance_max", "dm_distance_max", "snr_distance_max"});
      std::size_t denom = c.harmonic_flagging.denom_max;
      get(*t, "denom_max", denom);
      c.harmonic_flagging.denom_max = static_cast<std::int64_t>(denom);
      get(*t, "phase_distance_max", c.harmonic_flagging.phase_distance_max);
      get(*t, "dm_distance_max", c.harmonic_flagging.dm_distance_max);
      get(*t, "snr_distance_max", c.harmonic_flagging.snr_distance_max);
    }
    if (const auto* t = subtable(root, "candidate_filters", false, "")) {
      check_keys(*t, "candidate_filters", {"dm_min", "snr_min", "remove_harmonics", "max_number"});
      c.candidate_filters.dm_min = opt_double(*t, "dm_min");
      c.candidate_filters.snr_min = opt_double(*t, "snr_min");
      if (const auto* node = t->get("remove_harmonics")) {
        const auto v = node->value<bool>();
        if (!v) fail("remove_harmonics must be a boolean");
        c.candidate_filters.remove_harmonics = *v;
      }
      c.candidate_filters.max_number = opt_size(*t, "max_number");
    }
    return c;
  }

}  // namespace og
