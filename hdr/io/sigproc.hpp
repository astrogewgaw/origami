#ifndef ORIGAMI_IO_SIGPROC_HPP
#define ORIGAMI_IO_SIGPROC_HPP

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <string>
#include <variant>
#include <vector>

#include "timeseries.hpp"

namespace og::sigproc {

  using Value = std::variant<std::int32_t, double, std::string, bool>;

  /* A SIGPROC header: its {key: value} attributes and its size in bytes. */
  struct Header {
    std::string fname;
    std::map<std::string, Value> attrs;
    std::size_t bytesize = 0;

    bool has(const std::string& key) const { return attrs.count(key) > 0; }
    int get_int(const std::string& key) const;
    double get_double(const std::string& key) const;
    std::string get_string(const std::string& key) const;
    bool get_bool(const std::string& key) const;

    std::size_t nchans() const { return has("nchans") ? get_int("nchans") : 1; }
    std::size_t nbits() const { return get_int("nbits"); }
    std::size_t nifs() const { return has("nifs") ? get_int("nifs") : 1; }
    double tsamp() const { return get_double("tsamp"); }
    /* Bytes per time sample (all channels). */
    std::size_t bytes_per_sample() const { return nchans() * nbits() / 8; }
    /* Number of time samples, from the file size. */
    std::size_t nsamp() const;
    double tobs() const { return nsamp() * tsamp(); }
    /* Band edges in MHz, from fch1, foff and nchans. */
    double fmin() const;
    double fmax() const;
  };

  /* Read the header of a SIGPROC file. Throws on unknown keys or a malformed header. */
  Header read_header(const std::string& fname);

  /* Metadata of a SIGPROC file. Band parameters are set for filterbanks only. */
  Metadata metadata(const Header& hdr);

  /*
   * Load a SIGPROC dedispersed time series (.tim): 8-bit data, whose signedness must be given
   * by the 'signed' key, or 32-bit float data. Throws for multi-channel data.
   */
  TimeSeries load_timeseries(const std::string& fname);

  /*
   * Reads blocks of a SIGPROC filterbank as channel-major float32 arrays, ordered by
   * ascending frequency (row 0 = lowest channel), optionally summing 'tscrunch' consecutive
   * time samples together. Sub-byte samples are unpacked least significant bits first.
   */
  class FilterbankReader {
  public:
    explicit FilterbankReader(const std::string& fname);

    const Header& header() const { return hdr; }
    std::size_t nchans() const { return hdr.nchans(); }
    /* Number of raw time samples in the file. */
    std::size_t nsamp() const { return hdr.nsamp(); }

    /*
     * Read 'nout' output samples starting at raw sample 'start', each the sum of 'tscrunch'
     * raw samples. out must hold nchans() * nout floats; channel c occupies
     * out[c * nout, (c + 1) * nout). Throws if the requested range exceeds the file.
     */
    void read(std::size_t start, std::size_t nout, std::size_t tscrunch, float* out);

    /* Unpack 'nsamp' raw time samples to float, time-major (nsamp x nchans), file order. */
    void unpack(const unsigned char* raw, std::size_t nsamp, float* out) const;

  private:
    Header hdr;
    std::ifstream file;
    bool is_signed = false;
    bool descending = false;  // foff < 0: file channel 0 is the highest frequency
    std::vector<unsigned char> raw;
    std::vector<float> unpacked;
  };

}  // namespace og::sigproc

#endif
