// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include <cstdint>
#include <exception>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "origami/config.h"
#include "origami/io/npy.h"
#include "origami/io/presto.h"
#include "origami/io/sigproc.h"
#include "origami/logging.h"
#include "origami/periodogram.h"
#include "origami/pipeline.h"
#include "origami/timeseries.h"
#include "spdlog/spdlog.h"
#include "third_party/CLI11.hpp"

namespace fs = std::filesystem;

namespace {
// Loads a single time series: PRESTO .inf, SIGPROC .tim, or raw .npy (tsamp
// required).
origami::TimeSeries LoadTimeSeries(const std::string& fname, double tsamp) {
  const std::string ext = fs::path(fname).extension().string();
  if (ext == ".inf") return origami::presto::Load(fname);
  if (ext == ".npy") {
    if (!(tsamp > 0)) {
      throw std::runtime_error("--tsamp is required for .npy input");
    }
    origami::TimeSeries ts;
    ts.data = origami::npy::Load(fname).As<float>();
    ts.tsamp = tsamp;
    return ts;
  }
  return origami::sigproc::LoadTimeSeries(fname);
}
}  // namespace

int main(int argc, char* argv[]) {
  CLI::App app{
      "\n"
      " ▄▄▄  ▄▄▄▄  ▄▄  ▄▄▄▄  ▄▄▄  ▄▄   ▄▄ ▄▄ \n"
      "██▀██ ██▄█▄ ██ ██ ▄▄ ██▀██ ██▀▄▀██ ██ \n"
      "▀███▀ ██ ██ ██ ▀███▀ ██▀██ ██   ██ ██ \n"
      "\n"
      "A fast FFA search pipeline for slow pulsars.\n"
      "\x1b[1mCode: \x1b[4mhttps://github.com/astrogewgaw/origami.\x1b[m"};
  argv = app.ensure_utf8(argv);
  app.require_subcommand(1);

  std::string level = "info", logfile;
  app.add_option("--log-level", level, "Logging level")
      ->check(CLI::IsMember({"trace", "debug", "info", "warning", "error"}))
      ->capture_default_str();
  app.add_option("--logfile", logfile, "Also write the log to this file");

  // origami search
  auto* search =
      app.add_subcommand("search", "Run the end-to-end search pipeline");
  std::string cfgfile, outdir = ".";
  int threads = 0;
  std::vector<std::string> files;
  search
      ->add_option("-c,--config", cfgfile, "Pipeline configuration file (TOML)")
      ->required()
      ->check(CLI::ExistingFile);
  search->add_option("-o,--outdir", outdir, "Output directory")
      ->capture_default_str();
  search->add_option("-j,--threads", threads,
                     "Number of threads (default: config 'processes')");
  search
      ->add_option("files", files,
                   "Input files: PRESTO .inf, SIGPROC .tim, or one .fil")
      ->required()
      ->check(CLI::ExistingFile);

  // origami periodogram
  auto* pgram = app.add_subcommand(
      "periodogram", "Compute the FFA periodogram of one time series");
  std::string input, pgout = ".";
  double tsamp = 0.0;
  origami::SearchParams sp;
  bool dered = false;
  origami::DereddeningConfig dcfg;
  int pthreads = 1;
  pgram
      ->add_option("input", input,
                   "Input: PRESTO .inf, SIGPROC .tim, or .npy (float32)")
      ->required()
      ->check(CLI::ExistingFile);
  pgram->add_option("--tsamp", tsamp,
                    "Sampling time in seconds (.npy input only)");
  pgram->add_option("--period-min", sp.period_min, "Minimum period (s)")
      ->capture_default_str();
  pgram->add_option("--period-max", sp.period_max, "Maximum period (s)")
      ->capture_default_str();
  pgram->add_option("--bins-min", sp.bins_min, "Minimum number of phase bins")
      ->capture_default_str();
  pgram->add_option("--bins-max", sp.bins_max, "Maximum number of phase bins")
      ->capture_default_str();
  pgram->add_option("--ducy-max", sp.ducy_max, "Maximum duty cycle")
      ->capture_default_str();
  pgram->add_option("--wtsp", sp.wtsp, "Width trial spacing factor")
      ->capture_default_str();
  pgram->add_flag("--half-precision,!--no-half-precision", sp.half_precision,
                  "Compute in half precision, which is faster (default)");
  pgram->add_flag("--deredden", dered,
                  "Subtract a running median before normalising");
  pgram->add_option("--rmed-width", dcfg.rmed_width, "Running median width (s)")
      ->capture_default_str();
  pgram
      ->add_option("--rmed-minpts", dcfg.rmed_minpts,
                   "Running median minimum points")
      ->capture_default_str();
  pgram
      ->add_option("-o,--outdir", pgout,
                   "Output directory for periods/foldbins/snrs/widths.npy")
      ->capture_default_str();
  pgram->add_option("-j,--threads", pthreads, "Number of threads")
      ->capture_default_str();

  CLI11_PARSE(app, argc, argv);
  origami::SetUpLogging(level == "warning" ? "warn" : level, logfile);

  try {
    if (*search) {
      origami::Config cfg = origami::LoadConfig(cfgfile);
      const int n = threads > 0 ? threads : static_cast<int>(cfg.processes);
      origami::Pipeline pipeline(std::move(cfg), n);
      pipeline.Process(files, outdir);
      spdlog::info("CALCULATIONS CORRECT");
    } else if (*pgram) {
      origami::TimeSeries ts = LoadTimeSeries(input, tsamp);
      if (dered) {
        origami::Deredden(ts.data, ts.tsamp, dcfg.rmed_width, dcfg.rmed_minpts);
      }
      origami::Normalise(ts.data);
      origami::Periodogram pg;
      {
        origami::ScopedTimer t("periodogram");
        pg = origami::ComputePeriodogram(ts.data, ts.tsamp, sp, pthreads);
      }
      fs::create_directories(pgout);
      const fs::path d(pgout);
      std::vector<uint64_t> widths(pg.widths.begin(), pg.widths.end());
      origami::npy::Save((d / "periods.npy").string(), pg.periods.data(),
                         {pg.size()});
      origami::npy::Save((d / "foldbins.npy").string(), pg.foldbins.data(),
                         {pg.size()});
      origami::npy::Save((d / "snrs.npy").string(), pg.snrs.data(),
                         {pg.size(), pg.widths.size()});
      origami::npy::Save((d / "widths.npy").string(), widths.data(),
                         {widths.size()});
      spdlog::info("Periodogram with {} trial periods written to {}", pg.size(),
                   pgout);
    }
  } catch (const std::exception& err) {
    spdlog::critical("{}", err.what());
    return 1;
  }
  return 0;
}
