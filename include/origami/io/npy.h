#ifndef ORIGAMI_IO_NPY_H_
#define ORIGAMI_IO_NPY_H_

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace og::npy {

  /* A numpy array read from a .npy file, converted to double. */
  struct Array {
    std::vector<std::size_t> shape;
    std::vector<double> data;
    std::string dtype;  // numpy descr of the stored data, e.g. "<f4"

    std::size_t size() const { return data.size(); }
    template <typename T> std::vector<T> as() const {
      return std::vector<T>(data.begin(), data.end());
    }
  };

  /* Read a little-endian, C-ordered .npy file of a numeric dtype. */
  Array load(const std::string& fname);

  /* Write C-ordered .npy files. */
  void save(const std::string& fname, const float* data, const std::vector<std::size_t>& shape);
  void save(const std::string& fname, const double* data, const std::vector<std::size_t>& shape);
  void save(const std::string& fname, const std::uint32_t* data,
            const std::vector<std::size_t>& shape);
  void save(const std::string& fname, const std::uint64_t* data,
            const std::vector<std::size_t>& shape);

}  // namespace og::npy

#endif  // ORIGAMI_IO_NPY_H_
