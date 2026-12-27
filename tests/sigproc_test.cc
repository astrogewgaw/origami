// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

// Tests of the SIGPROC reader: riptide's .tim fixtures, and the synthetic
// filterbanks written by tests/reference/make_fil.py (see that script for the
// formula of the data values).
#include "origami/io/sigproc.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <ios>
#include <stdexcept>
#include <string>
#include <vector>

#include "catch2/catch_message.hpp"
#include "catch2/catch_test_macros.hpp"
#include "catch2/matchers/catch_matchers.hpp"
#include "catch2/matchers/catch_matchers_floating_point.hpp"
#include "priwo/sigproc/hdr.h"
#include "tests/test_util.h"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
constexpr size_t kNchans = 16;
constexpr size_t kNsamp = 37;

// Value of channel c (file order) at time sample t.
float SampleValue(size_t nbits, size_t t, size_t c) {
  if (nbits == 32) return 0.5f * static_cast<float>(7 * t + 3 * c) - 11.0f;
  return static_cast<float>((7 * t + 3 * c) % (1u << nbits));
}

std::string FilPath(size_t nbits, bool descending) {
  return test::DataPath("sigproc/fake_" + std::to_string(nbits) + "bit_" +
                        (descending ? "desc" : "asc") + ".fil");
}

// Expected channel-major, ascending-frequency block, summing tscrunch samples.
std::vector<float> ExpectedBlock(size_t nbits, bool descending, size_t start,
                                 size_t nout, size_t tscrunch) {
  std::vector<float> out(kNchans * nout, 0.0f);
  for (size_t c = 0; c < kNchans; ++c) {
    const size_t cfile = descending ? kNchans - 1 - c : c;
    for (size_t k = 0; k < nout; ++k) {
      for (size_t j = 0; j < tscrunch; ++j) {
        out[c * nout + k] +=
            SampleValue(nbits, start + k * tscrunch + j, cfile);
      }
    }
  }
  return out;
}
}  // namespace

TEST_CASE("riptide's SIGPROC time series fixtures", "[sigproc]") {
  for (const std::string name : {"float32", "int8", "uint8"}) {
    DYNAMIC_SECTION(name) {
      const auto ts = origami::sigproc::LoadTimeSeries(
          test::DataPath("riptide/fake_sigproc_" + name + ".tim"));
      REQUIRE(ts.nsamp() == 16);
      REQUIRE(ts.tsamp == 64e-6);
      for (size_t i = 0; i < 16; ++i) {
        CHECK(ts.data[i] == static_cast<float>(i));
      }
    }
  }
  SECTION("8-bit data without a 'signed' key are rejected") {
    REQUIRE_THROWS_AS(origami::sigproc::LoadTimeSeries(test::DataPath(
                          "riptide/fake_sigproc_uint8_nosignedkey.tim")),
                      std::invalid_argument);
  }
  SECTION("a filterbank is not a time series") {
    REQUIRE_THROWS_AS(origami::sigproc::LoadTimeSeries(FilPath(8, true)),
                      std::invalid_argument);
  }
}

TEST_CASE("SIGPROC filterbank header parsing", "[sigproc]") {
  for (const size_t nbits : {1, 2, 4, 8, 32}) {
    for (const bool desc : {true, false}) {
      DYNAMIC_SECTION(nbits << "-bit, "
                            << (desc ? "descending" : "ascending")) {
        const std::string fname = FilPath(nbits, desc);
        const auto hdr = priwo::sigproc::readhdr(fname);
        CHECK(hdr.nchans == kNchans);
        CHECK(hdr.nbits == nbits);
        CHECK(hdr.nifs == 1);
        CHECK(hdr.telescope_id == 7);
        CHECK(hdr.machine_id == 9);
        CHECK(hdr.data_type == 1);
        CHECK(hdr.source_name == "FAKE_PSR");
        CHECK(hdr.tsamp == 6.4e-5);
        CHECK(hdr.tstart == 60000.5);
        CHECK(hdr.fch1 == (desc ? 1500.0 : 1200.0));
        CHECK(hdr.foff == (desc ? -1.5 : 1.5));
        CHECK(hdr.src_raj == 123456.7);
        CHECK(hdr.src_dej == -301530.0);
        CHECK(!hdr.signedints);

        // The header ends right after the HEADER_END flag, and the data fill
        // the rest
        const auto size = std::filesystem::file_size(fname);
        CHECK(hdr.size == size - kNsamp * kNchans * nbits / 8);
        std::ifstream f(fname, std::ios::binary);
        f.seekg(static_cast<std::streamoff>(hdr.size - 10));
        std::string flag(10, '\0');
        f.read(flag.data(), 10);
        CHECK(flag == "HEADER_END");
        CHECK(origami::sigproc::NumSamples(hdr, fname) == kNsamp);

        // Band edges, half a channel beyond the outermost channel centres
        const double lo = desc ? 1500.0 - 15 * 1.5 : 1200.0;
        const auto md = origami::sigproc::GetMetadata(hdr, fname);
        CHECK_THAT(md.fmin, WithinAbs(lo - 0.75, 1e-9));
        CHECK_THAT(md.fmax, WithinAbs(lo + 15 * 1.5 + 0.75, 1e-9));

        CHECK_THAT(md.ra_deg,
                   WithinRel(15.0 * (12 + 34 / 60.0 + 56.7 / 3600.0), 1e-12));
        CHECK_THAT(md.dec_deg,
                   WithinRel(-(30 + 15 / 60.0 + 30 / 3600.0), 1e-12));
        CHECK(md.mjd == 60000.5);
        CHECK(md.has_band);
        CHECK(md.nchans == kNchans);
      }
    }
  }
}

TEST_CASE("SIGPROC filterbank unpacking", "[sigproc]") {
  for (const size_t nbits : {1, 2, 4, 8, 32}) {
    DYNAMIC_SECTION(nbits << "-bit samples, file order") {
      origami::sigproc::FilterbankReader reader(FilPath(nbits, false));
      const auto& hdr = reader.header();
      std::ifstream f(FilPath(nbits, false), std::ios::binary);
      f.seekg(static_cast<std::streamoff>(hdr.size));
      std::vector<unsigned char> raw(kNsamp * reader.bytes_per_sample());
      f.read(reinterpret_cast<char*>(raw.data()),
             static_cast<std::streamsize>(raw.size()));
      std::vector<float> out(kNsamp * kNchans);
      reader.Unpack(raw.data(), kNsamp, out.data());
      for (size_t t = 0; t < kNsamp; ++t) {
        for (size_t c = 0; c < kNchans; ++c) {
          INFO("t = " << t << ", c = " << c);
          REQUIRE(out[t * kNchans + c] == SampleValue(nbits, t, c));
        }
      }
    }
  }
}

TEST_CASE("SIGPROC filterbank block reading", "[sigproc]") {
  for (const size_t nbits : {1, 2, 4, 8, 32}) {
    for (const bool desc : {true, false}) {
      origami::sigproc::FilterbankReader reader(FilPath(nbits, desc));
      DYNAMIC_SECTION(nbits
                      << "-bit, " << (desc ? "descending" : "ascending")
                      << ": whole file, channel-major, ascending frequency") {
        std::vector<float> out(kNchans * kNsamp);
        reader.Read(0, kNsamp, 1, out.data());
        test::RequireClose(out, ExpectedBlock(nbits, desc, 0, kNsamp, 1), 0.0,
                           0.0);
      }
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": chunks match the whole file") {
        std::vector<float> whole(kNchans * kNsamp);
        reader.Read(0, kNsamp, 1, whole.data());
        for (const size_t chunk : {1, 5, 13, 36}) {
          for (size_t t0 = 0; t0 < kNsamp; t0 += chunk) {
            const size_t n = std::min(chunk, kNsamp - t0);
            std::vector<float> part(kNchans * n);
            reader.Read(t0, n, 1, part.data());
            for (size_t c = 0; c < kNchans; ++c) {
              for (size_t k = 0; k < n; ++k) {
                REQUIRE(part[c * n + k] == whole[c * kNsamp + t0 + k]);
              }
            }
          }
        }
      }
      DYNAMIC_SECTION(nbits
                      << "-bit, " << (desc ? "descending" : "ascending")
                      << ": time scrunching drops the trailing partial block") {
        for (const size_t ts : {2, 3, 5, 36}) {
          const size_t nout = kNsamp / ts;
          std::vector<float> out(kNchans * nout);
          reader.Read(0, nout, ts, out.data());
          test::RequireClose(out, ExpectedBlock(nbits, desc, 0, nout, ts), 0.0,
                             0.0);
        }
        // Scrunching from an offset
        std::vector<float> out(kNchans * 4);
        reader.Read(3, 4, 7, out.data());
        test::RequireClose(out, ExpectedBlock(nbits, desc, 3, 4, 7), 0.0, 0.0);
      }
      DYNAMIC_SECTION(nbits << "-bit, " << (desc ? "descending" : "ascending")
                            << ": reading past the end throws") {
        std::vector<float> out(kNchans * 20);
        REQUIRE_THROWS_AS(reader.Read(0, 19, 2, out.data()), std::out_of_range);
        REQUIRE_THROWS_AS(reader.Read(30, 8, 1, out.data()), std::out_of_range);
      }
    }
  }
}
