#include "origami/io/npy.h"

#include <cstring>
#include <fstream>
#include <regex>
#include <stdexcept>

namespace origami::npy {

  namespace {
    template <typename T> void Convert(const std::vector<char>& raw, std::vector<double>& out) {
      const size_t n = raw.size() / sizeof(T);
      out.resize(n);
      for (size_t i = 0; i < n; ++i) {
        T v;
        std::memcpy(&v, raw.data() + i * sizeof(T), sizeof(T));
        out[i] = static_cast<double>(v);
      }
    }

    void Write(const std::string& fname, const char* descr, const void* data, size_t itemsize,
               const std::vector<size_t>& shape) {
      std::string sh = "(";
      size_t n = 1;
      for (size_t i = 0; i < shape.size(); ++i) {
        sh += std::to_string(shape[i]);
        if (shape.size() == 1 || i + 1 < shape.size()) sh += ",";
        if (i + 1 < shape.size()) sh += " ";
        n *= shape[i];
      }
      sh += ")";
      std::string header = std::string("{'descr': '") + descr
                           + "', 'fortran_order': False, 'shape': " + sh + ", }";
      // Pad so that the data start on a multiple of 64 bytes, header ends with '\n'
      const size_t prefix = 10;
      const size_t total = ((prefix + header.size() + 1 + 63) / 64) * 64;
      header.append(total - prefix - header.size() - 1, ' ');
      header.push_back('\n');

      std::ofstream f(fname, std::ios::binary);
      if (!f) throw std::runtime_error("cannot open " + fname + " for writing");
      const char magic[] = "\x93NUMPY\x01\x00";
      f.write(magic, 8);
      const auto hlen = static_cast<uint16_t>(header.size());
      f.write(reinterpret_cast<const char*>(&hlen), 2);
      f.write(header.data(), static_cast<std::streamsize>(header.size()));
      f.write(static_cast<const char*>(data), static_cast<std::streamsize>(n * itemsize));
    }
  }  // namespace

  Array Load(const std::string& fname) {
    std::ifstream f(fname, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + fname);
    char magic[6];
    f.read(magic, 6);
    if (std::memcmp(magic, "\x93NUMPY", 6) != 0)
      throw std::runtime_error(fname + ": not a .npy file");
    unsigned char ver[2];
    f.read(reinterpret_cast<char*>(ver), 2);
    size_t hlen = 0;
    if (ver[0] == 1) {
      unsigned char b[2];
      f.read(reinterpret_cast<char*>(b), 2);
      hlen = b[0] | (b[1] << 8);
    } else {
      unsigned char b[4];
      f.read(reinterpret_cast<char*>(b), 4);
      hlen = b[0] | (b[1] << 8) | (b[2] << 16) | (size_t(b[3]) << 24);
    }
    std::string header(hlen, '\0');
    f.read(header.data(), static_cast<std::streamsize>(hlen));

    std::smatch m;
    Array arr;
    if (!std::regex_search(header, m, std::regex("'descr':\\s*'([^']+)'")))
      throw std::runtime_error(fname + ": no descr");
    arr.dtype = m[1];
    if (std::regex_search(header, m, std::regex("'fortran_order':\\s*True")))
      throw std::runtime_error(fname + ": Fortran order not supported");
    if (!std::regex_search(header, m, std::regex("'shape':\\s*\\(([^)]*)\\)")))
      throw std::runtime_error(fname + ": no shape");
    const std::string shape = m[1];
    size_t n = 1;
    const std::regex num("\\d+");
    for (auto it = std::sregex_iterator(shape.begin(), shape.end(), num);
         it != std::sregex_iterator(); ++it) {
      arr.shape.push_back(std::stoull(it->str()));
      n *= arr.shape.back();
    }

    const std::string& d = arr.dtype;
    size_t itemsize = std::stoul(d.substr(2));
    std::vector<char> raw(n * itemsize);
    f.read(raw.data(), static_cast<std::streamsize>(raw.size()));
    if (!f) throw std::runtime_error(fname + ": truncated data");
    if (d[0] == '>') throw std::runtime_error(fname + ": big-endian data not supported");
    const std::string t = d.substr(1);
    if (t == "f4")
      Convert<float>(raw, arr.data);
    else if (t == "f8")
      Convert<double>(raw, arr.data);
    else if (t == "i1")
      Convert<int8_t>(raw, arr.data);
    else if (t == "u1" || t == "b1")
      Convert<uint8_t>(raw, arr.data);
    else if (t == "i4")
      Convert<int32_t>(raw, arr.data);
    else if (t == "u4")
      Convert<uint32_t>(raw, arr.data);
    else if (t == "i8")
      Convert<int64_t>(raw, arr.data);
    else if (t == "u8")
      Convert<uint64_t>(raw, arr.data);
    else
      throw std::runtime_error(fname + ": unsupported dtype " + d);
    return arr;
  }

  void Save(const std::string& fname, const float* data, const std::vector<size_t>& shape) {
    Write(fname, "<f4", data, 4, shape);
  }
  void Save(const std::string& fname, const double* data, const std::vector<size_t>& shape) {
    Write(fname, "<f8", data, 8, shape);
  }
  void Save(const std::string& fname, const uint32_t* data,
            const std::vector<size_t>& shape) {
    Write(fname, "<u4", data, 4, shape);
  }
  void Save(const std::string& fname, const uint64_t* data,
            const std::vector<size_t>& shape) {
    Write(fname, "<u8", data, 8, shape);
  }

}  // namespace origami::npy
