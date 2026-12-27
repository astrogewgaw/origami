#ifndef ORIGAMI_TIMESERIES_H_
#define ORIGAMI_TIMESERIES_H_

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace og {

  /* Observation metadata carried along with a time series. */
  struct Metadata {
    std::string fname;
    std::string source_name;
    double dm = 0.0;
    double mjd = 0.0;
    double tobs = 0.0;
    double ra_deg = 0.0;   // J2000 right ascension, degrees
    double dec_deg = 0.0;  // J2000 declination, degrees
    bool has_coords = false;
    // Observing band: bottom and top edges in MHz, and number of channels
    double fmin = 0.0;
    double fmax = 0.0;
    std::size_t nchans = 0;
    bool has_band = false;
  };

  /* A single dedispersed time series. */
  struct TimeSeries {
    std::vector<float> data;
    double tsamp = 0.0;
    Metadata meta;

    std::size_t nsamp() const { return data.size(); }
    double length() const { return data.size() * tsamp; }
  };

  /*
   * Subtract a running median of 'width' seconds, computed with fast_running_median()
   * using at least 'minpts' points in the window (riptide's TimeSeries.deredden()).
   */
  void deredden(std::span<float> data, double tsamp, double width, std::size_t minpts);

  /* Normalise to zero mean and unit variance, using double precision statistics. */
  void normalise(std::span<float> data);

}  // namespace og

#endif  // ORIGAMI_TIMESERIES_H_
