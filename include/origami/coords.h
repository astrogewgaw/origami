// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_COORDS_H_
#define ORIGAMI_COORDS_H_

#include <string>

namespace origami {

// Parses a sexagesimal string "[+-]aa:bb:cc.cc" into a decimal value
// (sign-aware, so that "-00:00:01" is negative).
double ParseSexagesimal(const std::string& s);

// Converts a SIGPROC "ddmmss.s" / "hhmmss.s" packed float coordinate to decimal
// units.
double ParseSigprocCoord(double x);

// Galactic latitude in degrees of a J2000 / ICRS position given in degrees.
double GalacticLatitude(double ra_deg, double dec_deg);

}  // namespace origami

#endif  // ORIGAMI_COORDS_H_
