// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/logging.h"

#include <chrono>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "spdlog/common.h"
#include "spdlog/logger.h"
#include "spdlog/sinks/basic_file_sink.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/spdlog.h"

namespace origami {

void SetUpLogging(const std::string& level, const std::string& logfile) {
  std::vector<spdlog::sink_ptr> sinks;
  sinks.push_back(std::make_shared<spdlog::sinks::stderr_color_sink_mt>());
  if (!logfile.empty()) {
    sinks.push_back(
        std::make_shared<spdlog::sinks::basic_file_sink_mt>(logfile, true));
  }
  auto logger =
      std::make_shared<spdlog::logger>("origami", sinks.begin(), sinks.end());
  logger->set_pattern("%Y-%m-%d %H:%M:%S.%e %^%-7l%$ %v");
  logger->set_level(spdlog::level::from_str(level));
  spdlog::set_default_logger(logger);
}

ScopedTimer::ScopedTimer(std::string name)
    : name_(std::move(name)), start_(std::chrono::steady_clock::now()) {}

double ScopedTimer::Elapsed() const {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                       start_)
      .count();
}

ScopedTimer::~ScopedTimer() {
  spdlog::debug("{} took {:.3f} s", name_, Elapsed());
}

}  // namespace origami
