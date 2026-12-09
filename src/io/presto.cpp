#include "io/presto.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "coords.hpp"
#include "log.hpp"

namespace og::presto {

  namespace {
    constexpr std::size_t kSepColumn = 40;

    std::string trim(const std::string& s) {
      const auto a = s.find_first_not_of(" \t\r\n");
      if (a == std::string::npos) return "";
      const auto b = s.find_last_not_of(" \t\r\n");
      return s.substr(a, b - a + 1);
    }

    std::string value(const std::string& line) {
      if (!(line.size() > kSepColumn && line[kSepColumn] == '='))
        throw std::invalid_argument("expected '=' character at column 40 in line: " + line);
      return trim(line.substr(kSepColumn + 1));
    }

    bool parse_bool(const std::string& s) { return std::stoi(s) != 0; }
  }  // namespace

  std::string Inf::data_fname() const {
    const auto dot = fname.rfind('.');
    return (dot == std::string::npos ? fname : fname.substr(0, dot)) + ".dat";
  }

  Inf read_inf(const std::string& fname) {
    std::ifstream f(fname);
    if (!f) throw std::runtime_error("cannot open " + fname);
    std::stringstream buf;
    buf << f.rdbuf();
    std::string text = buf.str();
    // Strip leading and trailing newlines, as Python's str.strip("\n")
    const auto a = text.find_first_not_of('\n');
    const auto b = text.find_last_not_of('\n');
    text = a == std::string::npos ? "" : text.substr(a, b - a + 1);
    std::vector<std::string> lines;
    std::stringstream ss(text);
    for (std::string line; std::getline(ss, line);) lines.push_back(line);
    if (lines.size() < 13) throw std::invalid_argument(fname + ": truncated .inf file");

    Inf inf;
    inf.fname = std::filesystem::absolute(fname).string();
    inf.basename = value(lines[0]);
    inf.telescope = value(lines[1]);
    if (inf.telescope == "None (Artificial Data Set)")
      throw std::invalid_argument("reading data generated with PRESTO's makedata is not supported");
    inf.instrument = value(lines[2]);
    inf.source_name = value(lines[3]);
    inf.raj = value(lines[4]);
    inf.decj = value(lines[5]);
    inf.observer = value(lines[6]);
    inf.mjd = std::stod(value(lines[7]));
    inf.barycentered = parse_bool(value(lines[8]));
    inf.nsamp = std::stoull(value(lines[9]));
    inf.tsamp = std::stod(value(lines[10]));
    inf.breaks = parse_bool(value(lines[11]));

    std::size_t i = 12;
    if (inf.breaks) {
      for (; i < lines.size(); ++i) {
        try {
          const std::string v = value(lines[i]);
          const auto comma = v.find(',');
          if (comma == std::string::npos) break;
          inf.onoff_pairs.emplace_back(std::stol(v.substr(0, comma)),
                                       std::stol(v.substr(comma + 1)));
        } catch (const std::exception&) {
          break;
        }
      }
    }
    auto at = [&](std::size_t k) -> const std::string& {
      if (i + k >= lines.size()) throw std::invalid_argument(fname + ": truncated .inf file");
      return lines[i + k];
    };
    inf.em_band = value(at(0));
    if (inf.em_band == "Radio") {
      inf.fov_arcsec = std::stod(value(at(1)));
      inf.dm = std::stod(value(at(2)));
      inf.fbot = std::stod(value(at(3)));
      inf.bandwidth = std::stod(value(at(4)));
      inf.nchan = std::stoull(value(at(5)));
      inf.cbw = std::stod(value(at(6)));
      inf.analyst = value(at(7));
    } else if (inf.em_band == "X-ray" || inf.em_band == "Gamma") {
      inf.fov_arcsec = std::stod(value(at(1)));
      inf.central_energy_kev = std::stod(value(at(2)));
      inf.energy_bandpass_kev = std::stod(value(at(3)));
      inf.analyst = value(at(4));
    } else {
      throw std::invalid_argument("EM band '" + inf.em_band + "' not supported");
    }
    return inf;
  }

  Metadata metadata(const Inf& inf) {
    Metadata md;
    md.fname = inf.fname;
    md.source_name = inf.source_name;
    md.dm = inf.dm;
    md.mjd = inf.mjd;
    md.tobs = inf.nsamp * inf.tsamp;
    md.ra_deg = parse_sexagesimal(inf.raj) * 15.0;
    md.dec_deg = parse_sexagesimal(inf.decj);
    md.has_coords = true;
    if (inf.em_band == "Radio") {
      const double ftop = inf.fbot + inf.nchan * inf.cbw;
      md.fmin = std::min(inf.fbot, ftop);
      md.fmax = std::max(inf.fbot, ftop);
      md.nchans = inf.nchan;
      md.has_band = true;
    }
    return md;
  }

  TimeSeries load(const std::string& inf_fname) {
    const Inf inf = read_inf(inf_fname);
    const std::string dat = inf.data_fname();
    std::ifstream f(dat, std::ios::binary | std::ios::ate);
    if (!f) throw std::runtime_error("cannot open " + dat);
    const auto bytes = static_cast<std::size_t>(f.tellg());
    f.seekg(0);
    TimeSeries ts;
    ts.data.resize(bytes / sizeof(float));
    f.read(reinterpret_cast<char*>(ts.data.data()),
           static_cast<std::streamsize>(ts.data.size() * sizeof(float)));
    ts.tsamp = inf.tsamp;
    ts.meta = metadata(inf);
    ts.meta.tobs = ts.length();
    if (inf.em_band == "X-ray" || inf.em_band == "Gamma")
      spdlog::warn(
          "{} contains data observed in the high-energy band '{}'. origami is NOT "
          "designed to process low photon count time series, where the background "
          "noise statistics are non-Gaussian. Be VERY careful when interpreting any "
          "search outputs.",
          inf_fname, inf.em_band);
    return ts;
  }

}  // namespace og::presto
