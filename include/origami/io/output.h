#ifndef ORIGAMI_IO_OUTPUT_H_
#define ORIGAMI_IO_OUTPUT_H_

#include <string>
#include <vector>

#include "origami/candidate.h"
#include "origami/harmonics.h"
#include "origami/peaks.h"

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

#endif  // ORIGAMI_IO_OUTPUT_H_
