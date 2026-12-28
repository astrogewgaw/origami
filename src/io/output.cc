// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/io/output.h"

#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "nlohmann/json.hpp"
#include "origami/candidate.h"
#include "origami/folding.h"
#include "origami/harmonics.h"
#include "origami/peaks.h"
#include "origami/timeseries.h"

namespace origami::output {

namespace {
struct FileCloser {
  void operator()(std::FILE* f) const { std::fclose(f); }
};
using File = std::unique_ptr<std::FILE, FileCloser>;

File OpenForWriting(const std::string& fname) {
  File f(std::fopen(fname.c_str(), "w"));
  if (!f) throw std::runtime_error("cannot open " + fname + " for writing");
  return f;
}

// Closes a file, and throws if any write to it failed (e.g. on a full disk).
void Close(File f, const std::string& fname) {
  const bool failed = std::ferror(f.get()) != 0;
  if (std::fclose(f.release()) != 0 || failed) {
    throw std::runtime_error("cannot write " + fname);
  }
}

void WritePeakRow(std::FILE* f, const Peak& p) {
  std::fprintf(f, "%.9f,%.9f,%.9f,%zu,%.9f,%.9f\n", p.period, p.freq, p.dm,
               p.width, p.ducy, p.snr);
}

nlohmann::json PeakJson(const Peak& p) {
  return {{"period", p.period}, {"freq", p.freq}, {"dm", p.dm},
          {"width", p.width},   {"ducy", p.ducy}, {"snr", p.snr}};
}
}  // namespace

void WritePeaksCsv(const std::string& fname, const std::vector<Peak>& peaks) {
  File f = OpenForWriting(fname);
  std::fprintf(f.get(), "period,freq,dm,width,ducy,snr\n");
  for (const auto& p : peaks) WritePeakRow(f.get(), p);
  Close(std::move(f), fname);
}

void WriteClustersCsv(const std::string& fname,
                      const std::vector<PeakCluster>& clusters) {
  std::vector<size_t> order(clusters.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return clusters[a].Centre().snr > clusters[b].Centre().snr;
  });
  File f = OpenForWriting(fname);
  std::fprintf(f.get(),
               "rank,period,dm,snr,ducy,freq,npeaks,hfrac_num,hfrac_denom,"
               "fundamental_rank\n");
  for (const size_t i : order) {
    const PeakCluster& cl = clusters[i];
    const Peak& c = cl.Centre();
    std::fprintf(f.get(),
                 "%zu,%.9f,%.9f,%.9f,%.9f,%.9f,%zu,%" PRId64 ",%" PRId64
                 ",%zu\n",
                 cl.rank, c.period, c.dm, c.snr, c.ducy, c.freq,
                 cl.peaks.size(), cl.parent ? cl.hfrac.num : int64_t{0},
                 cl.parent ? cl.hfrac.den : int64_t{0},
                 cl.parent ? clusters[*cl.parent].rank : cl.rank);
  }
  Close(std::move(f), fname);
}

void WriteCandidatesCsv(const std::string& fname,
                        const std::vector<Candidate>& cands) {
  File f = OpenForWriting(fname);
  std::fprintf(f.get(), "period,freq,dm,width,ducy,snr\n");
  for (const auto& c : cands) WritePeakRow(f.get(), c.params);
  Close(std::move(f), fname);
}

void WriteCandidateJson(const std::string& fname, const Candidate& cand) {
  nlohmann::json j;
  j["params"] = PeakJson(cand.params);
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
  for (const auto& p : cand.peaks) j["peaks"].push_back(PeakJson(p));
  const Folded& s = cand.subints;
  nlohmann::json rows = nlohmann::json::array();
  for (size_t r = 0; r < s.rows; ++r) {
    rows.push_back(std::vector<float>(s.data.begin() + r * s.bins,
                                      s.data.begin() + (r + 1) * s.bins));
  }
  j["subints"] = {{"shape", {s.rows, s.bins}}, {"data", rows}};
  j["profile"] = s.Profile();

  std::ofstream f(fname);
  if (!f) throw std::runtime_error("cannot open " + fname + " for writing");
  f << j.dump(4) << '\n';
  f.close();
  if (!f) throw std::runtime_error("cannot write " + fname);
}

}  // namespace origami::output
