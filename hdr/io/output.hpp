#ifndef ORIGAMI_IO_OUTPUT_HPP
#define ORIGAMI_IO_OUTPUT_HPP

#include <string>
#include <vector>

#include "candidate.hpp"
#include "harmonics.hpp"
#include "peaks.hpp"

namespace og::output {

  /* peaks.csv: period, freq, dm, width, ducy, snr (same columns as riptide). */
  void write_peaks_csv(const std::string& fname, const std::vector<Peak>& peaks);

  /* clusters.csv, sorted by decreasing S/N (same columns as riptide). */
  void write_clusters_csv(const std::string& fname, const std::vector<PeakCluster>& clusters);

  /* candidates.csv: the parameters of every candidate. */
  void write_candidates_csv(const std::string& fname, const std::vector<Candidate>& cands);

  /* candidate_NNNN.json: parameters, metadata, peaks, sub-integrations and profile. */
  void write_candidate_json(const std::string& fname, const Candidate& cand);

}  // namespace og::output

#endif
