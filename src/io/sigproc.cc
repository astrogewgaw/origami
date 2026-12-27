#include "origami/io/sigproc.h"

#include <priwo/bits.h>
#include <priwo/sigproc/tim.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <utility>

#include "origami/coords.h"

namespace og::sigproc {

  namespace {
    using priwo::sigproc::Header;

    // The value of a header key, which must be present.
    template <typename T>
    const T& require(const std::optional<T>& value, const char* key, const std::string& fname) {
      if (!value)
        throw std::runtime_error(fname + ": SIGPROC header has no key '" + key + "'");
      return *value;
    }

    std::size_t num_bits(const Header& hdr, const std::string& fname) {
      const int nbits = require(hdr.nbits, "nbits", fname);
      if (nbits < 1)
        throw std::invalid_argument(fname + ": invalid nbits = " + std::to_string(nbits));
      return static_cast<std::size_t>(nbits);
    }

    // Converts n native-endian samples of type T to float.
    template <typename T> void convert(const std::uint8_t* src, std::size_t n, float* out) {
      for (std::size_t i = 0; i < n; ++i) {
        T v;
        std::memcpy(&v, src + i * sizeof(T), sizeof(T));
        out[i] = static_cast<float>(v);
      }
    }
  }  // namespace

  std::size_t num_channels(const Header& hdr, const std::string& fname) {
    const int nchans = hdr.nchans.value_or(1);
    if (nchans < 1)
      throw std::invalid_argument(fname + ": invalid nchans = " + std::to_string(nchans));
    return static_cast<std::size_t>(nchans);
  }

  double sampling_time(const Header& hdr, const std::string& fname) {
    return require(hdr.tsamp, "tsamp", fname);
  }

  std::size_t num_samples(const Header& hdr, const std::string& fname) {
    const std::size_t bits = num_channels(hdr, fname) * num_bits(hdr, fname);
    return (std::filesystem::file_size(fname) - hdr.size) * 8 / bits;
  }

  Metadata metadata(const Header& hdr, const std::string& fname) {
    Metadata md;
    md.fname = std::filesystem::absolute(fname).string();
    md.source_name = hdr.source_name.value_or("");
    md.dm = hdr.refdm.value_or(0.0);
    md.mjd = hdr.tstart.value_or(0.0);
    md.tobs = num_samples(hdr, fname) * sampling_time(hdr, fname);
    if (hdr.src_raj && hdr.src_dej) {
      md.ra_deg = parse_sigproc_coord(*hdr.src_raj) * 15.0;
      md.dec_deg = parse_sigproc_coord(*hdr.src_dej);
      md.has_coords = true;
    }
    const std::size_t nchans = num_channels(hdr, fname);
    if (nchans > 1 && hdr.fch1 && hdr.foff) {
      // The band edges lie half a channel beyond the centres of the outermost channels
      const double fch1 = *hdr.fch1;
      const double foff = *hdr.foff;
      const double flast = fch1 + (nchans - 1.0) * foff;
      md.fmin = std::min(fch1, flast) - std::abs(foff) / 2.0;
      md.fmax = std::max(fch1, flast) + std::abs(foff) / 2.0;
      md.nchans = nchans;
      md.has_band = true;
    }
    return md;
  }

  TimeSeries load_timeseries(const std::string& fname) {
    // These are riptide's rules; priwo itself reads all of these data
    const Header hdr = priwo::sigproc::readhdr(fname);
    const std::size_t nchans = num_channels(hdr, fname);
    if (nchans > 1)
      throw std::invalid_argument(fname + " contains multi-channel data (nchans = "
                                  + std::to_string(nchans)
                                  + "), instead of a dedispersed time series");
    const std::size_t nbits = num_bits(hdr, fname);
    if (nbits != 8 && nbits != 32)
      throw std::invalid_argument("only 8-bit and 32-bit SIGPROC time series are supported; "
                                  + fname + " contains " + std::to_string(nbits) + "-bit data");
    if (nbits == 8 && !hdr.signedints)
      throw std::invalid_argument(fname + ": SIGPROC header says this is 8-bit data, but does not "
                                  "specify its signedness via the 'signed' key");

    TimeSeries ts;
    ts.data = priwo::sigproc::readtim<float>(fname).data;
    ts.tsamp = sampling_time(hdr, fname);
    ts.meta = metadata(hdr, fname);
    return ts;
  }

  FilterbankReader::FilterbankReader(const std::string& fname)
      : fname_(fname),
        hdr_(priwo::sigproc::readhdr(fname)),
        meta_(sigproc::metadata(hdr_, fname)),
        file_(fname, std::ios::binary),
        nchans_(num_channels(hdr_, fname)),
        nsamp_(num_samples(hdr_, fname)),
        nbits_(num_bits(hdr_, fname)),
        bytes_per_sample_(nchans_ * nbits_ / 8),
        tsamp_(sampling_time(hdr_, fname)),
        is_signed_(hdr_.signedints.value_or(false)),
        descending_(require(hdr_.foff, "foff", fname) < 0) {
    if (nbits_ != 1 && nbits_ != 2 && nbits_ != 4 && nbits_ != 8 && nbits_ != 16 && nbits_ != 32)
      throw std::invalid_argument(fname + ": unsupported nbits = " + std::to_string(nbits_));
    if (hdr_.nifs.value_or(1) != 1)
      throw std::invalid_argument(fname + ": only single-IF (total intensity) data are supported");
    if ((nchans_ * nbits_) % 8 != 0)
      throw std::invalid_argument(fname
                                  + ": a time sample does not occupy a whole number of bytes");
    const bool is_little = hdr_.endian == priwo::Endian::little;
    if (is_little != (std::endian::native == std::endian::little))
      throw std::invalid_argument(fname + ": byte-swapped filterbanks are not supported");
  }

  void FilterbankReader::unpack(const std::uint8_t* raw, std::size_t nsamp, float* out) {
    const std::size_t n = nsamp * nchans_;
    switch (nbits_) {
      case 1:
      case 2:
      case 4:
        samples_.resize(n);
        priwo::unpack(raw, samples_.data(), nsamp * bytes_per_sample_, nbits_);
        convert<std::uint8_t>(samples_.data(), n, out);
        break;
      case 8:
        is_signed_ ? convert<std::int8_t>(raw, n, out) : convert<std::uint8_t>(raw, n, out);
        break;
      case 16:
        is_signed_ ? convert<std::int16_t>(raw, n, out) : convert<std::uint16_t>(raw, n, out);
        break;
      default:  // 32 bits: the constructor rejects anything else
        std::memcpy(out, raw, n * sizeof(float));
        break;
    }
  }

  void FilterbankReader::read(std::size_t start, std::size_t nout, std::size_t tscrunch,
                              float* out) {
    if (tscrunch == 0) throw std::invalid_argument("tscrunch must be >= 1");
    if (start + nout * tscrunch > nsamp_)
      throw std::out_of_range("requested samples exceed the length of " + fname_);
    std::fill(out, out + nchans_ * nout, 0.0f);

    // Read whole scrunched samples, in chunks of about 32 MiB of raw data
    const std::size_t chunk_out
        = std::max<std::size_t>(1, (32u << 20) / (bytes_per_sample_ * tscrunch));
    file_.clear();
    file_.seekg(static_cast<std::streamoff>(hdr_.size + start * bytes_per_sample_));
    for (std::size_t o0 = 0; o0 < nout; o0 += chunk_out) {
      const std::size_t nchunk = std::min(chunk_out, nout - o0);
      const std::size_t nraw = nchunk * tscrunch;
      raw_.resize(nraw * bytes_per_sample_);
      unpacked_.resize(nraw * nchans_);
      file_.read(reinterpret_cast<char*>(raw_.data()), static_cast<std::streamsize>(raw_.size()));
      if (!file_) throw std::runtime_error(fname_ + ": truncated data");
      unpack(raw_.data(), nraw, unpacked_.data());
      for (std::size_t k = 0; k < nchunk; ++k) {
        for (std::size_t j = 0; j < tscrunch; ++j) {
          const float* row = unpacked_.data() + (k * tscrunch + j) * nchans_;
          for (std::size_t c = 0; c < nchans_; ++c) {
            const std::size_t dst = descending_ ? nchans_ - 1 - c : c;
            out[dst * nout + o0 + k] += row[c];
          }
        }
      }
    }
  }

}  // namespace og::sigproc
