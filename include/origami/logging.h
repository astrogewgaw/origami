#ifndef ORIGAMI_LOGGING_H_
#define ORIGAMI_LOGGING_H_

#include <spdlog/spdlog.h>

#include <chrono>
#include <string>

namespace og::log {

  /*
   * Configure the default spdlog logger: coloured output on stderr, plus an optional log
   * file. level is one of spdlog's level names ("debug", "info", "warning", ...).
   */
  void setup(const std::string& level, const std::string& logfile = "");

  /* Logs the wall-clock time spent in a scope at debug level. */
  class Timer {
  public:
    explicit Timer(std::string name);
    ~Timer();
    double elapsed() const;

  private:
    std::string name;
    std::chrono::steady_clock::time_point start;
  };

}  // namespace og::log

#endif  // ORIGAMI_LOGGING_H_
