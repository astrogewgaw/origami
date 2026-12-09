#include "io/sigproc.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <stdexcept>

#include "coords.hpp"

namespace og::sigproc {

  namespace {
    enum class Type { Int, Double, String, Bool };

    // Keys and value types, as in riptide (copied from sigpyproc)
    const std::map<std::string, Type> kKeys = {
        {"filename", Type::String},    {"telescope_id", Type::Int}, {"telescope", Type::String},
        {"machine_id", Type::Int},     {"data_type", Type::Int},    {"rawdatafile", Type::String},
        {"source_name", Type::String}, {"barycentric", Type::Int},  {"pulsarcentric", Type::Int},
        {"az_start", Type::Double},    {"za_start", Type::Double},  {"src_raj", Type::Double},
        {"src_dej", Type::Double},     {"tstart", Type::Double},    {"tsamp", Type::Double},
        {"nbits", Type::Int},          {"nsamples", Type::Int},     {"fch1", Type::Double},
        {"foff", Type::Double},        {"fchannel", Type::Double},  {"nchans", Type::Int},
        {"nifs", Type::Int},           {"refdm", Type::Double},     {"flux", Type::Double},
        {"period", Type::Double},      {"nbeams", Type::Int},       {"ibeam", Type::Int},
        {"hdrlen", Type::Int},         {"pb", Type::Double},        {"ecc", Type::Double},
        {"asini", Type::Double},       {"orig_hdrlen", Type::Int},  {"new_hdrlen", Type::Int},
        {"sampsize", Type::Int},       {"bandwidth", Type::Double}, {"fbottom", Type::Double},
        {"ftop", Type::Double},        {"obs_date", Type::String},  {"obs_time", Type::String},
        {"accel", Type::Double},       {"signed", Type::Bool},
    };

    template <typename T> T read_pod(std::ifstream& f) {
      T v;
      f.read(reinterpret_cast<char*>(&v), sizeof(T));
      if (!f) throw std::runtime_error("unexpected end of SIGPROC header");
      return v;
    }

    std::string read_str(std::ifstream& f) {
      const auto size = read_pod<std::int32_t>(f);
      if (size < 0 || size > 4096) throw std::runtime_error("invalid SIGPROC header string length");
      std::string s(static_cast<std::size_t>(size), '\0');
      f.read(s.data(), size);
      if (!f) throw std::runtime_error("unexpected end of SIGPROC header");
      return s;
    }
  }  // namespace

  int Header::get_int(const std::string& key) const {
    if (!has(key)) throw std::out_of_range(fname + ": SIGPROC header has no key '" + key + "'");
    return std::get<std::int32_t>(attrs.at(key));
  }
  double Header::get_double(const std::string& key) const {
    if (!has(key)) throw std::out_of_range(fname + ": SIGPROC header has no key '" + key + "'");
    return std::get<double>(attrs.at(key));
  }
  std::string Header::get_string(const std::string& key) const {
    if (!has(key)) throw std::out_of_range(fname + ": SIGPROC header has no key '" + key + "'");
    return std::get<std::string>(attrs.at(key));
  }
  bool Header::get_bool(const std::string& key) const {
    if (!has(key)) throw std::out_of_range(fname + ": SIGPROC header has no key '" + key + "'");
    return std::get<bool>(attrs.at(key));
  }

  std::size_t Header::nsamp() const {
    const auto size = std::filesystem::file_size(fname);
    return (size - bytesize) / bytes_per_sample();
  }

  double Header::fmin() const {
    const double fch1 = get_double("fch1"), foff = get_double("foff");
    const double flast = fch1 + (nchans() - 1.0) * foff;
    return std::min(fch1, flast) - std::abs(foff) / 2.0;
  }

  double Header::fmax() const {
    const double fch1 = get_double("fch1"), foff = get_double("foff");
    const double flast = fch1 + (nchans() - 1.0) * foff;
    return std::max(fch1, flast) + std::abs(foff) / 2.0;
  }

  Header read_header(const std::string& fname) {
    std::ifstream f(fname, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + fname);
    Header hdr;
    hdr.fname = std::filesystem::absolute(fname).string();
    const std::string flag = read_str(f);
    if (flag != "HEADER_START")
      throw std::runtime_error(fname + ": file starts with '" + flag
                               + "' instead of the expected 'HEADER_START'");
    while (true) {
      const std::string key = read_str(f);
      if (key == "HEADER_END") break;
      const auto it = kKeys.find(key);
      if (it == kKeys.end())
        throw std::runtime_error(fname + ": type of SIGPROC header attribute '" + key
                                 + "' is unknown");
      switch (it->second) {
        case Type::Int:
          hdr.attrs[key] = read_pod<std::int32_t>(f);
          break;
        case Type::Double:
          hdr.attrs[key] = read_pod<double>(f);
          break;
        case Type::String:
          hdr.attrs[key] = read_str(f);
          break;
        case Type::Bool:
          hdr.attrs[key] = read_pod<std::uint8_t>(f) != 0;
          break;
      }
    }
    hdr.bytesize = static_cast<std::size_t>(f.tellg());
    return hdr;
  }

  Metadata metadata(const Header& hdr) {
    Metadata md;
    md.fname = hdr.fname;
    md.source_name = hdr.has("source_name") ? hdr.get_string("source_name") : "";
    md.dm = hdr.has("refdm") ? hdr.get_double("refdm") : 0.0;
    md.mjd = hdr.has("tstart") ? hdr.get_double("tstart") : 0.0;
    md.tobs = hdr.tobs();
    if (hdr.has("src_raj") && hdr.has("src_dej")) {
      md.ra_deg = parse_sigproc_coord(hdr.get_double("src_raj")) * 15.0;
      md.dec_deg = parse_sigproc_coord(hdr.get_double("src_dej"));
      md.has_coords = true;
    }
    if (hdr.nchans() > 1 && hdr.has("fch1") && hdr.has("foff")) {
      md.fmin = hdr.fmin();
      md.fmax = hdr.fmax();
      md.nchans = hdr.nchans();
      md.has_band = true;
    }
    return md;
  }

  TimeSeries load_timeseries(const std::string& fname) {
    const Header hdr = read_header(fname);
    if (hdr.nchans() > 1)
      throw std::invalid_argument(fname + " contains multi-channel data (nchans = "
                                  + std::to_string(hdr.nchans())
                                  + "), instead of a dedispersed time series");
    const std::size_t nbits = hdr.nbits();
    if (nbits != 8 && nbits != 32)
      throw std::invalid_argument("only 8-bit and 32-bit SIGPROC time series are supported; "
                                  + fname + " contains " + std::to_string(nbits) + "-bit data");
    if (nbits == 8 && !hdr.has("signed"))
      throw std::invalid_argument(fname + ": SIGPROC header says this is 8-bit data, but does not "
                                  "specify its signedness via the 'signed' key");

    std::ifstream f(fname, std::ios::binary);
    f.seekg(static_cast<std::streamoff>(hdr.bytesize));
    const std::size_t n = hdr.nsamp();
    TimeSeries ts;
    ts.data.resize(n);
    if (nbits == 32) {
      f.read(reinterpret_cast<char*>(ts.data.data()), static_cast<std::streamsize>(n * 4));
    } else {
      std::vector<unsigned char> raw(n);
      f.read(reinterpret_cast<char*>(raw.data()), static_cast<std::streamsize>(n));
      const bool sgn = hdr.get_bool("signed");
      for (std::size_t i = 0; i < n; ++i)
        ts.data[i] = sgn ? static_cast<float>(static_cast<std::int8_t>(raw[i]))
                         : static_cast<float>(raw[i]);
    }
    if (!f) throw std::runtime_error(fname + ": truncated data");
    ts.tsamp = hdr.tsamp();
    ts.meta = metadata(hdr);
    return ts;
  }

  FilterbankReader::FilterbankReader(const std::string& fname)
      : hdr(read_header(fname)), file(fname, std::ios::binary) {
    const std::size_t nbits = hdr.nbits();
    if (nbits != 1 && nbits != 2 && nbits != 4 && nbits != 8 && nbits != 16 && nbits != 32)
      throw std::invalid_argument(fname + ": unsupported nbits = " + std::to_string(nbits));
    if (hdr.nifs() != 1)
      throw std::invalid_argument(fname + ": only single-IF (total intensity) data are supported");
    if ((hdr.nchans() * nbits) % 8 != 0)
      throw std::invalid_argument(fname
                                  + ": a time sample does not occupy a whole number of bytes");
    is_signed = hdr.has("signed") && hdr.get_bool("signed");
    descending = hdr.get_double("foff") < 0;
  }

  void FilterbankReader::unpack(const unsigned char* src, std::size_t nsamp, float* out) const {
    const std::size_t nbits = hdr.nbits();
    const std::size_t n = nsamp * hdr.nchans();
    switch (nbits) {
      case 1:
      case 2:
      case 4: {
        const std::size_t per_byte = 8 / nbits;
        const unsigned mask = (1u << nbits) - 1u;
        for (std::size_t i = 0; i < n; ++i) {
          const unsigned byte = src[i / per_byte];
          out[i] = static_cast<float>((byte >> ((i % per_byte) * nbits)) & mask);
        }
        break;
      }
      case 8:
        if (is_signed)
          for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<std::int8_t>(src[i]);
        else
          for (std::size_t i = 0; i < n; ++i) out[i] = src[i];
        break;
      case 16:
        for (std::size_t i = 0; i < n; ++i) {
          if (is_signed) {
            std::int16_t v;
            std::memcpy(&v, src + 2 * i, 2);
            out[i] = v;
          } else {
            std::uint16_t v;
            std::memcpy(&v, src + 2 * i, 2);
            out[i] = v;
          }
        }
        break;
      case 32:
        std::memcpy(out, src, n * sizeof(float));
        break;
    }
  }

  void FilterbankReader::read(std::size_t start, std::size_t nout, std::size_t tscrunch,
                              float* out) {
    if (tscrunch == 0) throw std::invalid_argument("tscrunch must be >= 1");
    const std::size_t nch = nchans();
    const std::size_t total = nsamp();
    if (start + nout * tscrunch > total)
      throw std::out_of_range("requested samples exceed the length of " + hdr.fname);
    std::fill(out, out + nch * nout, 0.0f);

    const std::size_t bps = hdr.bytes_per_sample();
    // Read whole scrunched samples, in chunks of about 32 MiB of raw data
    const std::size_t chunk_out = std::max<std::size_t>(1, (32u << 20) / (bps * tscrunch));
    file.clear();
    file.seekg(static_cast<std::streamoff>(hdr.bytesize + start * bps));
    for (std::size_t o0 = 0; o0 < nout; o0 += chunk_out) {
      const std::size_t nchunk = std::min(chunk_out, nout - o0);
      const std::size_t nraw = nchunk * tscrunch;
      raw.resize(nraw * bps);
      unpacked.resize(nraw * nch);
      file.read(reinterpret_cast<char*>(raw.data()), static_cast<std::streamsize>(raw.size()));
      if (!file) throw std::runtime_error(hdr.fname + ": truncated data");
      unpack(raw.data(), nraw, unpacked.data());
      for (std::size_t k = 0; k < nchunk; ++k) {
        for (std::size_t j = 0; j < tscrunch; ++j) {
          const float* row = unpacked.data() + (k * tscrunch + j) * nch;
          for (std::size_t c = 0; c < nch; ++c) {
            const std::size_t dst = descending ? nch - 1 - c : c;
            out[dst * nout + o0 + k] += row[c];
          }
        }
      }
    }
  }

}  // namespace og::sigproc
