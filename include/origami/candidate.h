#ifndef ORIGAMI_CANDIDATE_H_
#define ORIGAMI_CANDIDATE_H_

#include <vector>

#include "origami/folding.h"
#include "origami/peaks.h"
#include "origami/timeseries.h"

namespace og {

  /* Final data product: a folded signal and the peaks it was built from. */
  struct Candidate {
    Peak params;              // the highest S/N peak of its cluster
    Metadata tsmeta;          // metadata of the DM trial it was folded from
    std::vector<Peak> peaks;  // all the peaks of its cluster
    Folded subints;           // folded sub-integrations
  };

}  // namespace og

#endif  // ORIGAMI_CANDIDATE_H_
