#include "tgs/array_io.hpp"
#include <zip.h>
#include <cmath>
#include <map>
#include <stdexcept>

namespace tgs {
namespace {
std::vector<unsigned char> npyHeader(const std::string& dtype, const std::string& shape) {
  std::string header =
      "{'descr': '" + dtype + "', 'fortran_order': False, 'shape': (" + shape + "), }";
  header.append((64 - (10 + header.size() + 1) % 64) % 64, ' ');
  header += '\n';
  if (header.size() > 65535) throw std::runtime_error("NPY header too long");
  std::vector<unsigned char> out{0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0};
  out.push_back(header.size() & 255);
  out.push_back(header.size() >> 8);
  out.insert(out.end(), header.begin(), header.end());
  return out;
}
template <typename T>
void append(std::vector<unsigned char>& bytes, T value) {
  const auto* p = reinterpret_cast<const unsigned char*>(&value);
  bytes.insert(bytes.end(), p, p + sizeof(T));
}
}  // namespace
void writeSurfaceMesh(const std::string& path, const std::vector<Triangle>& triangles,
                      const std::vector<int>& owners, bool allow_empty) {
  if ((!allow_empty && triangles.empty()) || triangles.size() != owners.size())
    throw std::invalid_argument("Nonempty triangles with one owner per face required");
  const uint16_t endian = 1;
  if (*reinterpret_cast<const uint8_t*>(&endian) != 1)
    throw std::runtime_error("Big-endian host not supported");
  auto faces = npyHeader("<f8", std::to_string(triangles.size()) + ", 3, 3");
  auto ids = npyHeader("<i4", std::to_string(owners.size()) + ",");
  for (const auto& t : triangles)
    for (const auto& p : t)
      for (double x : p) {
        if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite mesh vertex");
        append(faces, x);
      }
  for (int id : owners) {
    if (id < 0) throw std::invalid_argument("Negative mesh owner");
    append(ids, int32_t(id));
  }
  int error = 0;
  zip_t* archive = zip_open(path.c_str(), ZIP_CREATE | ZIP_EXCL, &error);
  if (!archive) throw std::runtime_error("Mesh output exists or cannot be created: " + path);
  try {
    auto add = [&](const char* name, const std::vector<unsigned char>& bytes) {
      zip_source_t* source = zip_source_buffer(archive, bytes.data(), bytes.size(), 0);
      if (!source) throw std::runtime_error(zip_strerror(archive));
      auto index = zip_file_add(archive, name, source, ZIP_FL_ENC_UTF_8);
      if (index < 0) {
        zip_source_free(source);
        throw std::runtime_error(zip_strerror(archive));
      }
      if (zip_set_file_compression(archive, index, ZIP_CM_DEFLATE, 6) < 0)
        throw std::runtime_error(zip_strerror(archive));
    };
    add("regional_triangles_xyz.npy", faces);
    add("triangle_region_ids.npy", ids);
    if (zip_close(archive) < 0) throw std::runtime_error(zip_strerror(archive));
  } catch (...) {
    zip_discard(archive);
    throw;
  }
}
}  // namespace tgs
