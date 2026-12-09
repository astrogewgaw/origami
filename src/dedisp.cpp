#include "dedisp.hpp"

#include <spdlog/spdlog.h>

#include <algorithm>
#include <cstring>
#include <dmt/algorithms/fdmt.hpp>
#include <dmt/common/backend.hpp>
#include <dmt/common/dm_grids.hpp>
#include <dmt/common/plans.hpp>
#include <span>
#include <stdexcept>

namespace og {

  std::vector<double> dm_grid(double fmin, double fmax, std::size_t nchans, double tsamp,
                              double pulse_width, double max_snr_loss, double dm_min,
                              double dm_max) {
    dmt::plans::DMGridConfig cfg;
    cfg.f_min = fmin;
    cfg.f_max = fmax;
    cfg.nchans = nchans;
    cfg.tsamp = tsamp;
    cfg.pulse_width = pulse_width;
    cfg.max_snr_loss = max_snr_loss;
    return dmt::plans::generate_dm_grid(cfg, dm_min, dm_max);
  }

  DedispersedBlock dedisperse(sigproc::FilterbankReader& reader, std::size_t tscrunch,
                              const std::vector<double>& dms, int nthreads) {
    const auto& hdr = reader.header();
    const std::size_t nchans = reader.nchans();
    const std::size_t nds = reader.nsamp() / tscrunch;
    const double tsamp = hdr.tsamp() * tscrunch;
    const auto fmin = static_cast<float>(hdr.fmin());
    const auto fmax = static_cast<float>(hdr.fmax());
    if (dms.empty()) throw std::invalid_argument("no DM trials to dedisperse");

    // Block length: large enough to amortise the transform's history, bounded for memory
    const std::size_t block = std::min<std::size_t>(nds, std::size_t{1} << 17);
    std::vector<float> fdms(dms.begin(), dms.end());
    dmt::algorithms::FDMT fdmt(fmin, fmax, nchans, block, static_cast<float>(tsamp), fdms,
                               /*use_box_smearing=*/true, "valid", dmt::Exec::cpu(nthreads));
    const auto& plan = fdmt.get_plan();
    const std::size_t ndms = plan.get_dmt_ndms();
    const std::size_t startup = plan.get_startup_samples();
    if (startup >= nds)
      throw std::invalid_argument("the data are shorter than the largest dispersion delay");
    const std::vector<float> final_dms = plan.get_dm_grid_final();

    // Keep the first row of every distinct final DM
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < ndms; ++i)
      if (keep.empty() || final_dms[i] != final_dms[keep.back()]) keep.push_back(i);
    if (keep.size() < ndms)
      spdlog::debug("dmt rounded {} DM trials to identical delays", ndms - keep.size());

    DedispersedBlock out;
    out.tsamp = tsamp;
    out.nsamp = nds - startup;
    for (const std::size_t i : keep) out.dms.push_back(final_dms[i]);
    out.data.resize(out.dms.size() * out.nsamp);

    std::vector<float> waterfall(nchans * block);
    std::vector<float> dmt_out(plan.get_dmt_size());
    const std::size_t nblocks = (nds + block - 1) / block;
    for (std::size_t ib = 0; ib < nblocks; ++ib) {
      const std::size_t t0 = ib * block;
      const std::size_t n = std::min(block, nds - t0);
      if (n < block) {
        // The tail block: read into a temporary buffer, then lay out with zero padding
        std::vector<float> tail(nchans * n);
        reader.read(t0 * tscrunch, n, tscrunch, tail.data());
        std::fill(waterfall.begin(), waterfall.end(), 0.0f);
        for (std::size_t c = 0; c < nchans; ++c)
          std::memcpy(waterfall.data() + c * block, tail.data() + c * n, n * sizeof(float));
        fdmt.execute_tail(std::span<const float>(waterfall), n, std::span<float>(dmt_out));
      } else {
        reader.read(t0 * tscrunch, block, tscrunch, waterfall.data());
        fdmt.execute(std::span<const float>(waterfall), std::span<float>(dmt_out));
      }
      // Copy the valid part of this block: global output samples >= startup
      const std::size_t first = t0 < startup ? std::min(startup - t0, n) : 0;
      if (first == n) continue;
      for (std::size_t k = 0; k < keep.size(); ++k) {
        const float* src = dmt_out.data() + keep[k] * block + first;
        float* dst = out.row(k) + (t0 + first - startup);
        std::memcpy(dst, src, (n - first) * sizeof(float));
      }
    }
    return out;
  }

}  // namespace og
