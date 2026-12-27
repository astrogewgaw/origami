#ifndef ORIGAMI_IO_SIGPROC_H_
#define ORIGAMI_IO_SIGPROC_H_

#include <priwo/sigproc/hdr.h>

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

#include "origami/timeseries.h"

namespace og::sigproc {

  // Quantities derived from a SIGPROC header parsed by priwo. They throw an error naming the
  // file 'fname' if the header lacks a key they need.

  // Number of channels; 1 if the header does not say.
  std::size_t num_channels(const priwo::sigproc::Header& hdr, const std::string& fname);
  // Sampling time in seconds.
  double sampling_time(const priwo::sigproc::Header& hdr, const std::string& fname);
  // Number of whole time samples, from the size of the file.
  std::size_t num_samples(const priwo::sigproc::Header& hdr, const std::string& fname);
  // Metadata of a SIGPROC file. Band parameters are set for filterbanks only.
  Metadata metadata(const priwo::sigproc::Header& hdr, const std::string& fname);

  // Loads a SIGPROC dedispersed time series (.tim): 8-bit data, whose signedness must be given
  // by the 'signed' key, or 32-bit float data. Throws for multi-channel data.
  TimeSeries load_timeseries(const std::string& fname);

  // Reads blocks of a SIGPROC filterbank as channel-major float32 arrays, ordered by
  // ascending frequency (row 0 = lowest channel), optionally summing 'tscrunch' consecutive
  // time samples together. Unlike priwo's readfil(), it never holds the whole file in memory.
  class FilterbankReader {
  public:
    explicit FilterbankReader(const std::string& fname);

    const priwo::sigproc::Header& header() const { return hdr_; }
    const Metadata& metadata() const { return meta_; }
    std::size_t nchans() const { return nchans_; }
    // Number of raw time samples in the file.
    std::size_t nsamp() const { return nsamp_; }
    // Raw sampling time, in seconds.
    double tsamp() const { return tsamp_; }
    // Bytes per raw time sample (all channels).
    std::size_t bytes_per_sample() const { return bytes_per_sample_; }

    // Reads 'nout' output samples starting at raw sample 'start', each the sum of 'tscrunch'
    // raw samples. out must hold nchans() * nout floats; channel c occupies
    // out[c * nout, (c + 1) * nout). Throws if the requested range exceeds the file.
    void read(std::size_t start, std::size_t nout, std::size_t tscrunch, float* out);

    // Unpacks 'nsamp' raw time samples to float, time-major (nsamp x nchans), file order.
    void unpack(const std::uint8_t* raw, std::size_t nsamp, float* out);

  private:
    std::string fname_;
    priwo::sigproc::Header hdr_;
    Metadata meta_;
    std::ifstream file_;
    std::size_t nchans_ = 0;
    std::size_t nsamp_ = 0;
    std::size_t nbits_ = 0;
    std::size_t bytes_per_sample_ = 0;
    double tsamp_ = 0.0;
    bool is_signed_ = false;
    bool descending_ = false;  // foff < 0: file channel 0 is the highest frequency
    std::vector<std::uint8_t> raw_;
    std::vector<std::uint8_t> samples_;  // sub-byte samples, one per byte
    std::vector<float> unpacked_;
  };

}  // namespace og::sigproc

#endif  // ORIGAMI_IO_SIGPROC_H_
