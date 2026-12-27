// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_IO_OUTPUT_H_
#define ORIGAMI_IO_OUTPUT_H_

#include <string>
#include <vector>

#include "origami/candidate.h"
#include "origami/harmonics.h"
#include "origami/peaks.h"

namespace origami::output {

// peaks.csv: period, freq, dm, width, ducy, snr (same columns as riptide).
void WritePeaksCsv(const std::string& fname, const std::vector<Peak>& peaks);

// clusters.csv, sorted by decreasing S/N (same columns as riptide).
void WriteClustersCsv(const std::string& fname,
                      const std::vector<PeakCluster>& clusters);

// candidates.csv: the parameters of every candidate.
void WriteCandidatesCsv(const std::string& fname,
                        const std::vector<Candidate>& cands);

// candidate_NNNN.json: parameters, metadata, peaks, sub-integrations and
// profile.
void WriteCandidateJson(const std::string& fname, const Candidate& cand);

}  // namespace origami::output

#endif  // ORIGAMI_IO_OUTPUT_H_
