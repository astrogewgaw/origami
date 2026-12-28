// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/io/sigproc.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <ios>
#include <optional>
#include <stdexcept>
#include <string>

#include "origami/coords.h"
#include "origami/timeseries.h"
#include "priwo/bits.h"
#include "priwo/sigproc/hdr.h"
#include "priwo/sigproc/tim.h"

namespace origami::sigproc {

namespace {
using priwo::sigproc::Header;

// The value of a header key, which must be present.
template <typename T>
const T& Require(const std::optional<T>& value, const char* key,
                 const std::string& fname) {
  if (!value) {
    throw std::runtime_error(fname + ": SIGPROC header has no key '" + key +
                             "'");
  }
  return *value;
}

size_t NumBits(const Header& hdr, const std::string& fname) {
  const int nbits = Require(hdr.nbits, "nbits", fname);
  if (nbits < 1) {
    throw std::invalid_argument(fname +
                                ": invalid nbits = " + std::to_string(nbits));
  }
  return static_cast<size_t>(nbits);
}

// Converts n native-endian samples of type T to float.
template <typename T>
void Convert(const uint8_t* src, size_t n, float* out) {
  for (size_t i = 0; i < n; ++i) {
    T v;
    std::memcpy(&v, src + i * sizeof(T), sizeof(T));
    out[i] = static_cast<float>(v);
  }
}

// Read() transposes the data in tiles, each summed in a small buffer before it
// is copied out. Writing to the output directly is up to 60x slower: its rows
// are usually a power of two samples apart, so that the same sample of every
// channel competes for the same few cache lines.
constexpr size_t kTileChannels = 16;
constexpr size_t kTileSamples = 64;
using Tile = std::array<float, kTileChannels * kTileSamples>;

// Transposes nc <= kTileChannels channels of nk <= kTileSamples output samples,
// each the sum of 'tscrunch' consecutive rows of 'stride' floats. Channel c of
// the result starts at element c * kTileSamples.
Tile TransposeTile(const float* rows, size_t stride, size_t nc, size_t nk,
                   size_t tscrunch) {
  Tile tile{};
  for (size_t k = 0; k < nk; ++k) {
    for (size_t j = 0; j < tscrunch; ++j) {
      const float* row = rows + (k * tscrunch + j) * stride;
      for (size_t c = 0; c < nc; ++c) tile[c * kTileSamples + k] += row[c];
    }
  }
  return tile;
}
}  // namespace

size_t NumChannels(const Header& hdr, const std::string& fname) {
  const int nchans = hdr.nchans.value_or(1);
  if (nchans < 1) {
    throw std::invalid_argument(fname +
                                ": invalid nchans = " + std::to_string(nchans));
  }
  return static_cast<size_t>(nchans);
}

double SamplingTime(const Header& hdr, const std::string& fname) {
  return Require(hdr.tsamp, "tsamp", fname);
}

size_t NumSamples(const Header& hdr, const std::string& fname) {
  const size_t bits = NumChannels(hdr, fname) * NumBits(hdr, fname);
  return (std::filesystem::file_size(fname) - hdr.size) * 8 / bits;
}

Metadata GetMetadata(const Header& hdr, const std::string& fname) {
  Metadata md;
  md.fname = std::filesystem::absolute(fname).string();
  md.source_name = hdr.source_name.value_or("");
  md.dm = hdr.refdm.value_or(0.0);
  md.mjd = hdr.tstart.value_or(0.0);
  md.tobs = NumSamples(hdr, fname) * SamplingTime(hdr, fname);
  if (hdr.src_raj && hdr.src_dej) {
    md.ra_deg = ParseSigprocCoord(*hdr.src_raj) * 15.0;
    md.dec_deg = ParseSigprocCoord(*hdr.src_dej);
    md.has_coords = true;
  }
  const size_t nchans = NumChannels(hdr, fname);
  if (nchans > 1 && hdr.fch1 && hdr.foff) {
    // The band edges lie half a channel beyond the centres of the outermost
    // channels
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

void CheckTimeSeries(const Header& hdr, const std::string& fname) {
  // These are riptide's rules; priwo itself reads all of these data
  const size_t nchans = NumChannels(hdr, fname);
  if (nchans > 1) {
    throw std::invalid_argument(
        fname + " contains multi-channel data (nchans = " +
        std::to_string(nchans) + "), instead of a dedispersed time series");
  }
  const size_t nbits = NumBits(hdr, fname);
  if (nbits != 8 && nbits != 32) {
    throw std::invalid_argument(
        "only 8-bit and 32-bit SIGPROC time series are supported; " + fname +
        " contains " + std::to_string(nbits) + "-bit data");
  }
  if (nbits == 8 && !hdr.signedints) {
    throw std::invalid_argument(
        fname +
        ": SIGPROC header says this is 8-bit data, but does not "
        "specify its signedness via the 'signed' key");
  }
  if ((std::filesystem::file_size(fname) - hdr.size) % (nbits / 8) != 0) {
    throw std::invalid_argument(fname + " ends in a partial sample");
  }
}

TimeSeries LoadTimeSeries(const std::string& fname) {
  const Header hdr = priwo::sigproc::readhdr(fname);
  CheckTimeSeries(hdr, fname);
  TimeSeries ts;
  ts.data = priwo::sigproc::readtim<float>(fname).data;
  ts.tsamp = SamplingTime(hdr, fname);
  ts.meta = GetMetadata(hdr, fname);
  return ts;
}

FilterbankReader::FilterbankReader(const std::string& fname)
    : fname_(fname),
      hdr_(priwo::sigproc::readhdr(fname)),
      meta_(sigproc::GetMetadata(hdr_, fname)),
      file_(fname, std::ios::binary),
      nchans_(NumChannels(hdr_, fname)),
      nsamp_(NumSamples(hdr_, fname)),
      nbits_(NumBits(hdr_, fname)),
      bytes_per_sample_(nchans_ * nbits_ / 8),
      tsamp_(SamplingTime(hdr_, fname)),
      is_signed_(hdr_.signedints.value_or(false)),
      descending_(Require(hdr_.foff, "foff", fname) < 0) {
  if (nbits_ != 1 && nbits_ != 2 && nbits_ != 4 && nbits_ != 8 &&
      nbits_ != 16 && nbits_ != 32) {
    throw std::invalid_argument(
        fname + ": unsupported nbits = " + std::to_string(nbits_));
  }
  if (hdr_.nifs.value_or(1) != 1) {
    throw std::invalid_argument(
        fname + ": only single-IF (total intensity) data are supported");
  }
  if ((nchans_ * nbits_) % 8 != 0) {
    throw std::invalid_argument(
        fname + ": a time sample does not occupy a whole number of bytes");
  }
  const bool is_little = hdr_.endian == priwo::Endian::little;
  if (is_little != (std::endian::native == std::endian::little)) {
    throw std::invalid_argument(fname +
                                ": byte-swapped filterbanks are not supported");
  }
}

void FilterbankReader::Unpack(const uint8_t* raw, size_t nsamp, float* out) {
  const size_t n = nsamp * nchans_;
  switch (nbits_) {
    case 1:
    case 2:
    case 4:
      samples_.resize(n);
      priwo::unpack(raw, samples_.data(), nsamp * bytes_per_sample_, nbits_);
      Convert<uint8_t>(samples_.data(), n, out);
      break;
    case 8:
      is_signed_ ? Convert<int8_t>(raw, n, out) : Convert<uint8_t>(raw, n, out);
      break;
    case 16:
      is_signed_ ? Convert<int16_t>(raw, n, out)
                 : Convert<uint16_t>(raw, n, out);
      break;
    default:  // 32 bits: the constructor rejects anything else
      std::memcpy(out, raw, n * sizeof(float));
      break;
  }
}

void FilterbankReader::Read(size_t start, size_t nout, size_t tscrunch,
                            float* out) {
  if (tscrunch == 0) throw std::invalid_argument("tscrunch must be >= 1");
  if (start + nout * tscrunch > nsamp_) {
    throw std::out_of_range("requested samples exceed the length of " + fname_);
  }

  // Read whole scrunched samples, in chunks of about 128 MiB once unpacked
  const size_t chunk_out =
      std::max<size_t>(1, (32u << 20) / (nchans_ * tscrunch));
  file_.clear();
  file_.seekg(
      static_cast<std::streamoff>(hdr_.size + start * bytes_per_sample_));
  for (size_t o0 = 0; o0 < nout; o0 += chunk_out) {
    const size_t nchunk = std::min(chunk_out, nout - o0);
    const size_t nraw = nchunk * tscrunch;
    raw_.resize(nraw * bytes_per_sample_);
    unpacked_.resize(nraw * nchans_);
    file_.read(reinterpret_cast<char*>(raw_.data()),
               static_cast<std::streamsize>(raw_.size()));
    if (!file_) throw std::runtime_error(fname_ + ": truncated data");
    Unpack(raw_.data(), nraw, unpacked_.data());
    for (size_t k0 = 0; k0 < nchunk; k0 += kTileSamples) {
      const size_t nk = std::min(kTileSamples, nchunk - k0);
      const float* rows = unpacked_.data() + k0 * tscrunch * nchans_;
      for (size_t c0 = 0; c0 < nchans_; c0 += kTileChannels) {
        const size_t nc = std::min(kTileChannels, nchans_ - c0);
        const Tile tile = TransposeTile(rows + c0, nchans_, nc, nk, tscrunch);
        for (size_t c = 0; c < nc; ++c) {
          const size_t dst = descending_ ? nchans_ - 1 - (c0 + c) : c0 + c;
          std::copy_n(tile.begin() + c * kTileSamples, nk,
                      out + dst * nout + o0 + k0);
        }
      }
    }
  }
}

}  // namespace origami::sigproc
