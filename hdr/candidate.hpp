#ifndef ORIGAMI_CANDIDATE_HPP
#define ORIGAMI_CANDIDATE_HPP

#include <vector>

#include "folding.hpp"
#include "peaks.hpp"
#include "timeseries.hpp"

namespace og {

  /* Final data product: a folded signal and the peaks it was built from. */
  struct Candidate {
    Peak params;              // the highest S/N peak of its cluster
    Metadata tsmeta;          // metadata of the DM trial it was folded from
    std::vector<Peak> peaks;  // all the peaks of its cluster
    Folded subints;           // folded sub-integrations
  };

}  // namespace og

#endif
