// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_LOGGING_H_
#define ORIGAMI_LOGGING_H_

#include <chrono>
#include <string>

namespace origami {

// Configures the default spdlog logger: coloured output on stderr, plus an
// optional log file. level is one of spdlog's level names ("debug", "info",
// "warning", ...).
void SetUpLogging(const std::string& level, const std::string& logfile = "");

// Logs the wall-clock time spent in a scope at debug level.
class ScopedTimer {
 public:
  explicit ScopedTimer(std::string name);
  ~ScopedTimer();
  double Elapsed() const;

 private:
  std::string name_;
  std::chrono::steady_clock::time_point start_;
};

}  // namespace origami

#endif  // ORIGAMI_LOGGING_H_
