#include <algorithm>
#include <cmath>
#include <cstddef>

#include "blocks.hpp"

namespace og {

  float diffmax(const float* __restrict__ X, const float* __restrict__ Y, std::size_t N) {
    float D = X[0] - Y[0];
    for (std::size_t ii = 1; ii < N; ++ii) {
      const float d = X[ii] - Y[ii];
      if (d > D) D = d;
    }
    return D;
  }

  void cpsum(float* __restrict__ Y, const float* __restrict__ X, std::size_t N, std::size_t nsum) {
    double acc = 0;
    const std::size_t J = std::min(N, nsum);
    for (std::size_t jj = 0; jj < J; ++jj) {
      acc += X[jj];
      Y[jj] = acc;
    }
    if (nsum <= N) return;
    const float sumx = acc;
    const std::size_t Q = nsum / N;
    const std::size_t R = nsum % N;
    for (std::size_t ii = 1; ii < Q; ++ii) {
      for (size_t jj = 0; jj < N; ++jj) (Y + ii * N)[jj] = Y[jj] + (ii * sumx);
    }
    for (size_t jj = 0; jj < N; ++jj) (Y + Q * N)[jj] = Y[jj] + (Q * sumx);
  }

  void snratio(float* __restrict__ snrs, const float* __restrict__ X, std::size_t N,
               const std::size_t* widths, const std::size_t nwidths, float stdnoise) {
    const std::size_t wmax = *std::max_element(widths, widths + nwidths);

    float CPS[N + wmax];
    cpsum(CPS, X, N, N + wmax);
    const float sum = CPS[N - 1];
    for (std::size_t ix = 0; ix < nwidths; ++ix) {
      const std::size_t W = widths[ix];
      const float H = std::sqrt((N - W) / float(N * W));
      const float B = W / float(N - W) * H;
      const float D = diffmax(CPS + W, CPS, N);
      const float snr = ((H + B) * D - B * sum) / stdnoise;
      snrs[ix] = snr;
    }
  }

  void snrblock(float* __restrict__ snrs, ConstBlock block, const std::size_t* widths,
                std::size_t nwidths, float stdnoise) {
    for (std::size_t ii = 0; ii < block.rows; ++ii) {
      snratio(snrs, block.torow(ii), block.cols, widths, nwidths, stdnoise);
      snrs += nwidths;
    }
  }
}  // namespace og
