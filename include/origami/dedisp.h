#ifndef ORIGAMI_DEDISP_H_
#define ORIGAMI_DEDISP_H_

#include <cstddef>
#include <vector>

#include "origami/io/sigproc.h"

namespace og {

  /*
   * Trial DMs between dm_min and dm_max from dmt's S/N-loss rule, for a band [fmin, fmax]
   * (MHz) of nchans channels sampled every tsamp seconds, and pulses of pulse_width seconds.
   */
  std::vector<double> dm_grid(double fmin, double fmax, std::size_t nchans, double tsamp,
                              double pulse_width, double max_snr_loss, double dm_min,
                              double dm_max);

  /* Dedispersed time series: one row of nsamp samples per DM trial. */
  struct DedispersedBlock {
    std::vector<double> dms;  // actual DMs of the rows (dmt rounds DMs to integer delays)
    std::vector<float> data;  // row-major, dms.size() x nsamp
    std::size_t nsamp = 0;
    double tsamp = 0.0;

    const float* row(std::size_t i) const { return data.data() + i * nsamp; }
    float* row(std::size_t i) { return data.data() + i * nsamp; }
  };

  /*
   * Dedisperse a whole filterbank at the given DMs with dmt's FDMT, after summing 'tscrunch'
   * consecutive time samples. The file is streamed through the transform in blocks; the
   * leading samples without complete support across the band are discarded. Rows that dmt
   * rounds to the same delay are returned once.
   */
  DedispersedBlock dedisperse(sigproc::FilterbankReader& reader, std::size_t tscrunch,
                              const std::vector<double>& dms, int nthreads);

}  // namespace og

#endif  // ORIGAMI_DEDISP_H_
