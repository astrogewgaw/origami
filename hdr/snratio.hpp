#ifndef SNRATIO_HPP
#define SNRATIO_HPP

#include <cstddef>

void snratio(float* __restrict__ snrs, const float* __restrict__ X, std::size_t N,
             const std::size_t* widths, const std::size_t nwidths, float stdnoise);

#endif
