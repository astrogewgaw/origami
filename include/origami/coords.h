#ifndef ORIGAMI_COORDS_H_
#define ORIGAMI_COORDS_H_

#include <string>

namespace og {

  /* Parse a sexagesimal string "[+-]aa:bb:cc.cc" into a decimal value (sign-aware, so that
   * "-00:00:01" is negative). */
  double parse_sexagesimal(const std::string& s);

  /* Convert a SIGPROC "ddmmss.s" / "hhmmss.s" packed float coordinate to decimal units. */
  double parse_sigproc_coord(double x);

  /* Galactic latitude in degrees of a J2000 / ICRS position given in degrees. */
  double galactic_latitude(double ra_deg, double dec_deg);

}  // namespace og

#endif  // ORIGAMI_COORDS_H_
