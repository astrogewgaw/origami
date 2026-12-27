#ifndef ORIGAMI_PIPELINE_H_
#define ORIGAMI_PIPELINE_H_

#include <memory>
#include <string>
#include <vector>

#include "origami/candidate.h"
#include "origami/config.h"
#include "origami/harmonics.h"
#include "origami/peaks.h"
#include "origami/timeseries.h"

namespace origami {

  // Search the time series with every search range: deredden, normalise, FFA, peaks.
  std::vector<Peak> SearchTimeSeries(std::span<float> data, double tsamp, double dm,
                                      const Config& config, int nthreads = 1);

  // Source of dedispersed time series: either files, or a dedispersed filterbank.
  class Source;

  // The end-to-end pipeline, following riptide's: search all selected DM trials, cluster the
  // peaks across DMs, flag harmonics, apply the candidate filters, fold candidates, and save
  // the data products.
  class Pipeline {
  public:
    Pipeline(Config config, int nthreads);
    ~Pipeline();

    void Process(const std::vector<std::string>& files, const std::string& outdir);

    const std::vector<Peak>& peaks() const { return peaks_; }
    const std::vector<PeakCluster>& clusters() const { return clusters_; }
    const std::vector<Candidate>& candidates() const { return candidates_; }

  private:
    void Prepare(const std::vector<std::string>& files);
    void Search();
    void ClusterPeaks();
    void FlagHarmonics();
    void ApplyCandidateFilters();
    void BuildCandidates();
    void SaveProducts(const std::string& outdir) const;

    Config config_;
    int nthreads_;
    std::unique_ptr<Source> source_;
    std::vector<Peak> peaks_;
    std::vector<PeakCluster> clusters_;
    std::vector<size_t> filtered_;  // indices of the clusters that pass the filters
    std::vector<Candidate> candidates_;
  };

}  // namespace origami

#endif  // ORIGAMI_PIPELINE_H_
