// Copyright (c) 2026 - 2027 Ujjwal Panda
// SPDX-License-Identifier: MIT

#ifndef ORIGAMI_IO_NPY_H_
#define ORIGAMI_IO_NPY_H_

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace origami::npy {

// A numpy array read from a .npy file, converted to double.
struct Array {
  std::vector<size_t> shape;
  std::vector<double> data;
  std::string dtype;  // numpy descr of the stored data, e.g. "<f4"

  size_t size() const { return data.size(); }
  template <typename T>
  std::vector<T> As() const {
    return std::vector<T>(data.begin(), data.end());
  }
};

// Reads a little-endian, C-ordered .npy file of a numeric dtype.
Array Load(const std::string& fname);

// Writes C-ordered .npy files.
void Save(const std::string& fname, const float* data,
          const std::vector<size_t>& shape);
void Save(const std::string& fname, const double* data,
          const std::vector<size_t>& shape);
void Save(const std::string& fname, const uint32_t* data,
          const std::vector<size_t>& shape);
void Save(const std::string& fname, const uint64_t* data,
          const std::vector<size_t>& shape);

}  // namespace origami::npy

#endif  // ORIGAMI_IO_NPY_H_
