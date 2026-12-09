// Tests of the SIGPROC reader: riptide's .tim fixtures, and the synthetic filterbanks written by
// tests/reference/make_fil.py (see that script for the formula of the data values).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <fstream>

#include "common.hpp"
#include "coords.hpp"
#include "io/sigproc.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
  constexpr std::size_t kNchans = 16;
  constexpr std::size_t kNsamp = 37;

  /* Value of channel c (file order) at time sample t. */
  float value(std::size_t nbits, std::size_t t, std::size_t c) {
    if (nbits == 32) return 0.5f * static_cast<float>(7 * t + 3 * c) - 11.0f;
    return static_cast<float>((7 * t + 3 * c) % (1u << nbits));
  }

  std::string fil(std::size_t nbits, bool descending) {
    return test::data("sigproc/fake_" + std::to_string(nbits) + "bit_"
                      + (descending ? "desc" : "asc") + ".fil");
  }

  /* Expected channel-major, ascending-frequency block, summing tscrunch samples. */
  std::vector<float> expected_block(std::size_t nbits, bool descending, std::size_t start,
                                    std::size_t nout, std::size_t tscrunch) {
    std::vector<float> out(kNchans * nout, 0.0f);
    for (std::size_t c = 0; c < kNchans; ++c) {
      const std::size_t cfile = descending ? kNchans - 1 - c : c;
      for (std::size_t k = 0; k < nout; ++k)
        for (std::size_t j = 0; j < tscrunch; ++j)
          out[c * nout + k] += value(nbits, start + k * tscrunch + j, cfile);
    }
    return out;
  }
}  // namespace

TEST_CASE("riptide's SIGPROC time series fixtures", "[sigproc]") {
  for (const std::string name : {"float32", "int8", "uint8"}) {
    DYNAMIC_SECTION(name) {
      const auto ts
          = og::sigproc::load_timeseries(test::data("riptide/fake_sigproc_" + name + ".tim"));
      REQUIRE(ts.nsamp() == 16);
      REQUIRE(ts.tsamp == 64e-6);
      for (std::size_t i = 0; i < 16; ++i) CHECK(ts.data[i] == static_cast<float>(i));
    }
  }
  SECTION("8-bit data without a 'signed' key are rejected") {
    REQUIRE_THROWS_AS(
        og::sigproc::load_timeseries(test::data("riptide/fake_sigproc_uint8_nosignedkey.tim")),
        std::invalid_argument);
  }
  SECTION("a filterbank is not a time series") {
    REQUIRE_THROWS_AS(og::sigproc::load_timeseries(fil(8, true)), std::invalid_argument);
  }
}

TEST_CASE("SIGPROC filterbank header parsing", "[sigproc]") {
  for (const std::size_t nbits : {1, 2, 4, 8, 32}) {
    for (const bool desc : {true, false}) {
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")) {
        const std::string fname = fil(nbits, desc);
        const auto hdr = og::sigproc::read_header(fname);
        CHECK(hdr.nchans() == kNchans);
        CHECK(hdr.nbits() == nbits);
        CHECK(hdr.nifs() == 1);
        CHECK(hdr.get_int("telescope_id") == 7);
        CHECK(hdr.get_int("machine_id") == 9);
        CHECK(hdr.get_int("data_type") == 1);
        CHECK(hdr.get_string("source_name") == "FAKE_PSR");
        CHECK(hdr.tsamp() == 6.4e-5);
        CHECK(hdr.get_double("tstart") == 60000.5);
        CHECK(hdr.get_double("fch1") == (desc ? 1500.0 : 1200.0));
        CHECK(hdr.get_double("foff") == (desc ? -1.5 : 1.5));
        CHECK(hdr.get_double("src_raj") == 123456.7);
        CHECK(hdr.get_double("src_dej") == -301530.0);
        CHECK(!hdr.has("signed"));

        // The header ends right after the HEADER_END flag, and the data fill the rest
        const auto size = std::filesystem::file_size(fname);
        CHECK(hdr.bytesize == size - kNsamp * kNchans * nbits / 8);
        std::ifstream f(fname, std::ios::binary);
        f.seekg(static_cast<std::streamoff>(hdr.bytesize - 10));
        std::string flag(10, '\0');
        f.read(flag.data(), 10);
        CHECK(flag == "HEADER_END");
        CHECK(hdr.nsamp() == kNsamp);

        // Band edges, half a channel beyond the outermost channel centres
        const double lo = desc ? 1500.0 - 15 * 1.5 : 1200.0;
        CHECK_THAT(hdr.fmin(), WithinAbs(lo - 0.75, 1e-9));
        CHECK_THAT(hdr.fmax(), WithinAbs(lo + 15 * 1.5 + 0.75, 1e-9));

        const auto md = og::sigproc::metadata(hdr);
        CHECK_THAT(md.ra_deg, WithinRel(15.0 * (12 + 34 / 60.0 + 56.7 / 3600.0), 1e-12));
        CHECK_THAT(md.dec_deg, WithinRel(-(30 + 15 / 60.0 + 30 / 3600.0), 1e-12));
        CHECK(md.mjd == 60000.5);
        CHECK(md.has_band);
        CHECK(md.nchans == kNchans);
      }
    }
  }
}

TEST_CASE("SIGPROC filterbank unpacking", "[sigproc]") {
  for (const std::size_t nbits : {1, 2, 4, 8, 32}) {
    DYNAMIC_SECTION(nbits << "-bit samples, file order") {
      og::sigproc::FilterbankReader reader(fil(nbits, false));
      const auto& hdr = reader.header();
      std::ifstream f(fil(nbits, false), std::ios::binary);
      f.seekg(static_cast<std::streamoff>(hdr.bytesize));
      std::vector<unsigned char> raw(kNsamp * hdr.bytes_per_sample());
      f.read(reinterpret_cast<char*>(raw.data()), static_cast<std::streamsize>(raw.size()));
      std::vector<float> out(kNsamp * kNchans);
      reader.unpack(raw.data(), kNsamp, out.data());
      for (std::size_t t = 0; t < kNsamp; ++t)
        for (std::size_t c = 0; c < kNchans; ++c) {
          INFO("t = " << t << ", c = " << c);
          REQUIRE(out[t * kNchans + c] == value(nbits, t, c));
        }
    }
  }
}

TEST_CASE("SIGPROC filterbank block reading", "[sigproc]") {
  for (const std::size_t nbits : {1, 2, 4, 8, 32}) {
    for (const bool desc : {true, false}) {
      og::sigproc::FilterbankReader reader(fil(nbits, desc));
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": whole file, channel-major, ascending frequency") {
        std::vector<float> out(kNchans * kNsamp);
        reader.read(0, kNsamp, 1, out.data());
        test::require_close(out, expected_block(nbits, desc, 0, kNsamp, 1), 0.0, 0.0);
      }
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": chunks match the whole file") {
        std::vector<float> whole(kNchans * kNsamp);
        reader.read(0, kNsamp, 1, whole.data());
        for (const std::size_t chunk : {1, 5, 13, 36}) {
          for (std::size_t t0 = 0; t0 < kNsamp; t0 += chunk) {
            const std::size_t n = std::min(chunk, kNsamp - t0);
            std::vector<float> part(kNchans * n);
            reader.read(t0, n, 1, part.data());
            for (std::size_t c = 0; c < kNchans; ++c)
              for (std::size_t k = 0; k < n; ++k)
                REQUIRE(part[c * n + k] == whole[c * kNsamp + t0 + k]);
          }
        }
      }
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": time scrunching drops the trailing partial block") {
        for (const std::size_t ts : {2, 3, 5, 36}) {
          const std::size_t nout = kNsamp / ts;
          std::vector<float> out(kNchans * nout);
          reader.read(0, nout, ts, out.data());
          test::require_close(out, expected_block(nbits, desc, 0, nout, ts), 0.0, 0.0);
        }
        // Scrunching from an offset
        std::vector<float> out(kNchans * 4);
        reader.read(3, 4, 7, out.data());
        test::require_close(out, expected_block(nbits, desc, 3, 4, 7), 0.0, 0.0);
      }
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": reading past the end throws") {
        std::vector<float> out(kNchans * 20);
        REQUIRE_THROWS_AS(reader.read(0, 19, 2, out.data()), std::out_of_range);
        REQUIRE_THROWS_AS(reader.read(30, 8, 1, out.data()), std::out_of_range);
      }
    }
  }
}
