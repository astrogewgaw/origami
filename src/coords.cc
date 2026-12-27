// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#include "origami/coords.h"

#include <cmath>
#include <cstddef>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>

namespace origami {

double ParseSexagesimal(const std::string& s) {
  size_t start = s.find_first_not_of(" \t");
  if (start == std::string::npos) {
    throw std::invalid_argument("empty coordinate string");
  }
  double sign = 1.0;
  if (s[start] == '-' || s[start] == '+') {
    sign = s[start] == '-' ? -1.0 : 1.0;
    ++start;
  }
  std::stringstream ss(s.substr(start));
  std::string item;
  double value = 0.0, scale = 1.0;
  int count = 0;
  while (std::getline(ss, item, ':')) {
    if (count == 3) {
      throw std::invalid_argument("invalid sexagesimal string: " + s);
    }
    value += std::stod(item) / scale;
    scale *= 60.0;
    ++count;
  }
  return sign * value;
}

double ParseSigprocCoord(double x) {
  const double sign = x < 0 ? -1.0 : 1.0;
  double a = std::abs(x);
  const double hh = std::floor(a / 10000.0);
  a -= hh * 10000.0;
  const double mm = std::floor(a / 100.0);
  const double ss = a - mm * 100.0;
  return sign * (hh + mm / 60.0 + ss / 3600.0);
}

double GalacticLatitude(double ra_deg, double dec_deg) {
  // ICRS to Galactic rotation matrix (Hipparcos / astropy convention); third
  // row only
  constexpr double r20 = -0.4838350155487132, r21 = 0.7469822444972189,
                   r22 = 0.4559837761750669;
  constexpr double deg = std::numbers::pi / 180.0;
  const double ra = ra_deg * deg, dec = dec_deg * deg;
  const double x = std::cos(dec) * std::cos(ra);
  const double y = std::cos(dec) * std::sin(ra);
  const double z = std::sin(dec);
  return std::asin(r20 * x + r21 * y + r22 * z) / deg;
}

}  // namespace origami
