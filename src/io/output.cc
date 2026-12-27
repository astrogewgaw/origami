#include "origami/io/output.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <memory>
#include <nlohmann/json.hpp>
#include <numeric>
#include <stdexcept>

namespace og::output {

  namespace {
    struct FileCloser {
      void operator()(std::FILE* f) const { std::fclose(f); }
    };
    using File = std::unique_ptr<std::FILE, FileCloser>;

    File open(const std::string& fname) {
      File f(std::fopen(fname.c_str(), "w"));
      if (!f) throw std::runtime_error("cannot open " + fname + " for writing");
      return f;
    }

    void write_peak_row(std::FILE* f, const Peak& p) {
      std::fprintf(f, "%.9f,%.9f,%.9f,%zu,%.9f,%.9f\n", p.period, p.freq, p.dm, p.width, p.ducy,
                   p.snr);
    }

    nlohmann::json peak_json(const Peak& p) {
      return {{"period", p.period}, {"freq", p.freq}, {"dm", p.dm},
              {"width", p.width},   {"ducy", p.ducy}, {"snr", p.snr}};
    }
  }  // namespace

  void write_peaks_csv(const std::string& fname, const std::vector<Peak>& peaks) {
    File f = open(fname);
    std::fprintf(f.get(), "period,freq,dm,width,ducy,snr\n");
    for (const auto& p : peaks) write_peak_row(f.get(), p);
  }

  void write_clusters_csv(const std::string& fname, const std::vector<PeakCluster>& clusters) {
    std::vector<std::size_t> order(clusters.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return clusters[a].centre().snr > clusters[b].centre().snr;
    });
    File f = open(fname);
    std::fprintf(f.get(),
                 "rank,period,dm,snr,ducy,freq,npeaks,hfrac_num,hfrac_denom,fundamental_rank\n");
    for (const std::size_t i : order) {
      const PeakCluster& cl = clusters[i];
      const Peak& c = cl.centre();
      const bool h = cl.is_harmonic();
      std::fprintf(
          f.get(), "%zu,%.9f,%.9f,%.9f,%.9f,%.9f,%zu,%lld,%lld,%zu\n", cl.rank, c.period, c.dm,
          c.snr, c.ducy, c.freq, cl.peaks.size(), h ? static_cast<long long>(cl.hfrac.num) : 0LL,
          h ? static_cast<long long>(cl.hfrac.den) : 0LL, h ? clusters[*cl.parent].rank : cl.rank);
    }
  }

  void write_candidates_csv(const std::string& fname, const std::vector<Candidate>& cands) {
    File f = open(fname);
    std::fprintf(f.get(), "period,freq,dm,width,ducy,snr\n");
    for (const auto& c : cands) write_peak_row(f.get(), c.params);
  }

  void write_candidate_json(const std::string& fname, const Candidate& cand) {
    nlohmann::json j;
    j["params"] = peak_json(cand.params);
    const Metadata& m = cand.tsmeta;
    j["tsmeta"] = {{"fname", m.fname},
                   {"source_name", m.source_name},
                   {"dm", m.dm},
                   {"mjd", m.mjd},
                   {"tobs", m.tobs}};
    if (m.has_coords) {
      j["tsmeta"]["rajd"] = m.ra_deg;
      j["tsmeta"]["decjd"] = m.dec_deg;
    }
    if (m.has_band) {
      j["tsmeta"]["fmin"] = m.fmin;
      j["tsmeta"]["fmax"] = m.fmax;
      j["tsmeta"]["nchans"] = m.nchans;
    }
    j["peaks"] = nlohmann::json::array();
    for (const auto& p : cand.peaks) j["peaks"].push_back(peak_json(p));
    const Folded& s = cand.subints;
    nlohmann::json rows = nlohmann::json::array();
    for (std::size_t r = 0; r < s.rows; ++r)
      rows.push_back(
          std::vector<float>(s.data.begin() + r * s.bins, s.data.begin() + (r + 1) * s.bins));
    j["subints"] = {{"shape", {s.rows, s.bins}}, {"data", rows}};
    j["profile"] = s.profile();

    std::ofstream f(fname);
    if (!f) throw std::runtime_error("cannot open " + fname + " for writing");
    f << j.dump(4) << '\n';
  }

}  // namespace og::output
