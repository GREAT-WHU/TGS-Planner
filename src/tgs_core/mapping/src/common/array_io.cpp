#include "tgs/array_io.hpp"
#include <zip.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <fcntl.h>
#include <unistd.h>
namespace tgs {
namespace {
NumericArray decode(const std::vector<unsigned char>& data) {
  if (data.size() < 10 || std::memcmp(data.data(), "\x93NUMPY", 6))
    throw std::runtime_error("Invalid NPY magic");
  size_t prefix = 0, header = 0;
  if (data[6] == 1) {
    prefix = 10;
    header = data[8] + (size_t(data[9]) << 8);
  } else if ((data[6] == 2 || data[6] == 3) && data.size() >= 12) {
    prefix = 12;
    for (int i = 0; i < 4; ++i) header |= size_t(data[8 + i]) << (8 * i);
  } else
    throw std::runtime_error("Unsupported NPY version");
  if (header > data.size() - prefix) throw std::runtime_error("Truncated NPY header");
  std::string text(data.begin() + prefix, data.begin() + prefix + header);
  std::smatch match;
  NumericArray result;
  if (!std::regex_search(text, match, std::regex("['\"]descr['\"]\\s*:\\s*['\"]([^'\"]+)['\"]")))
    throw std::runtime_error("Missing dtype");
  result.dtype = match[1];
  if (!std::regex_search(text, match, std::regex("['\"]fortran_order['\"]\\s*:\\s*(True|False)")) ||
      match[1] != "False")
    throw std::runtime_error("C-contiguous numeric arrays required");
  if (!std::regex_search(text, match, std::regex("['\"]shape['\"]\\s*:\\s*\\(([^)]*)\\)")))
    throw std::runtime_error("Missing shape");
  std::string dimensions = match[1];
  std::replace(dimensions.begin(), dimensions.end(), ',', ' ');
  std::istringstream shape(dimensions);
  std::string dim;
  size_t count = 1;
  while (shape >> dim) {
    if (dim.empty() || dim.find_first_not_of("0123456789") != std::string::npos)
      throw std::runtime_error("Invalid shape");
    size_t n = std::stoull(dim);
    if (n && count > std::numeric_limits<size_t>::max() / n)
      throw std::runtime_error("Shape overflow");
    count *= n;
    result.shape.push_back(n);
  }
  size_t width = 0;
  if (result.dtype == "<f8" || result.dtype == "<i8" || result.dtype == "<u8")
    width = 8;
  else if (result.dtype == "<f4" || result.dtype == "<i4" || result.dtype == "<u4")
    width = 4;
  else
    throw std::runtime_error("Unsupported NPY numeric dtype: " + result.dtype);
  if (count > std::numeric_limits<size_t>::max() / width ||
      data.size() - prefix - header != count * width)
    throw std::runtime_error("NPY payload size mismatch");
  result.bytes.assign(data.begin() + prefix + header, data.end());
  return result;
}
}  // namespace
std::vector<double> NumericArray::doubles() const {
  const std::uint16_t endian = 1;
  if (*reinterpret_cast<const unsigned char*>(&endian) != 1)
    throw std::runtime_error("Big-endian host not supported");
  size_t width = dtype.back() == '8' ? 8 : 4;
  std::vector<double> values(bytes.size() / width);
  for (size_t i = 0; i < values.size(); ++i) {
    const void* source = bytes.data() + width * i;
    if (dtype == "<f8") {
      double x;
      std::memcpy(&x, source, 8);
      values[i] = x;
    } else if (dtype == "<f4") {
      float x;
      std::memcpy(&x, source, 4);
      values[i] = x;
    } else if (dtype == "<i8") {
      int64_t x;
      std::memcpy(&x, source, 8);
      values[i] = double(x);
    } else if (dtype == "<i4") {
      int32_t x;
      std::memcpy(&x, source, 4);
      values[i] = x;
    } else if (dtype == "<u8") {
      uint64_t x;
      std::memcpy(&x, source, 8);
      values[i] = double(x);
    } else if (dtype == "<u4") {
      uint32_t x;
      std::memcpy(&x, source, 4);
      values[i] = x;
    } else
      throw std::runtime_error("Unsupported dtype");
  }
  return values;
}
NumericArray readNpy(const std::string& path) {
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("Cannot open NPY: " + path);
  std::vector<unsigned char> data((std::istreambuf_iterator<char>(input)), {});
  return decode(data);
}
NumericArray readNpz(const std::string& path, const std::string& key) {
  int error;
  zip_t* archive = zip_open(path.c_str(), ZIP_RDONLY, &error);
  if (!archive) throw std::runtime_error("Cannot open NPZ: " + path);
  try {
    std::string name = key + ".npy";
    zip_stat_t info;
    if (zip_stat(archive, name.c_str(), 0, &info) < 0)
      throw std::runtime_error("Missing NPZ array: " + key);
    if (!(info.valid & ZIP_STAT_SIZE) ||
        info.size > std::vector<unsigned char>().max_size())
      throw std::runtime_error("NPZ array exceeds addressable storage");
    std::unique_ptr<zip_file_t, decltype(&zip_fclose)> file(
        zip_fopen(archive, name.c_str(), 0), zip_fclose);
    if (!file) throw std::runtime_error("Cannot open NPZ member");
    // Grow only from successfully decoded bytes, never from a declared archive size.
    std::vector<unsigned char> data;
    std::array<unsigned char, 65536> chunk;
    while (data.size() < info.size) {
      const size_t count = std::min<size_t>(chunk.size(), info.size - data.size());
      const auto n = zip_fread(file.get(), chunk.data(), count);
      if (n <= 0) throw std::runtime_error("Truncated NPZ member");
      data.insert(data.end(), chunk.begin(), chunk.begin() + n);
    }
    if (zip_fclose(file.release()) < 0) throw std::runtime_error("Invalid NPZ member checksum");
    auto result = decode(data);
    zip_close(archive);
    return result;
  } catch (...) {
    zip_close(archive);
    throw;
  }
}
void writeNpy(const std::string& path, const Cloud& values) {
  for (auto& p : values)
    if (!finite(p)) throw std::invalid_argument("Finite values required");
  const std::uint16_t endian = 1;
  if (*reinterpret_cast<const unsigned char*>(&endian) != 1)
    throw std::runtime_error("Big-endian host not supported");
  std::string header = "{'descr': '<f8', 'fortran_order': False, 'shape': (" +
                       std::to_string(values.size()) + ", 3), }";
  header.append((64 - (10 + header.size() + 1) % 64) % 64, ' ');
  header += '\n';
  std::vector<unsigned char> data{0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0};
  data.push_back(header.size() & 255);
  data.push_back(header.size() >> 8);
  data.insert(data.end(), header.begin(), header.end());
  for (auto& p : values)
    for (double x : p) {
      auto ptr = reinterpret_cast<const unsigned char*>(&x);
      data.insert(data.end(), ptr, ptr + 8);
    }
  int fd = open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644);
  if (fd < 0) throw std::runtime_error("Output exists or cannot be created: " + path);
  size_t done = 0;
  while (done < data.size()) {
    auto n = write(fd, data.data() + done, data.size() - done);
    if (n <= 0) {
      close(fd);
      unlink(path.c_str());
      throw std::runtime_error("NPY write failed");
    }
    done += size_t(n);
  }
  if (close(fd) < 0) {
    unlink(path.c_str());
    throw std::runtime_error("NPY close failed");
  }
}
std::vector<Triangle> readSurfaceMesh(const std::string& path, bool allow_empty) {
  auto a = readNpz(path, "regional_triangles_xyz");
  if (a.shape.size() != 3 || a.shape[1] != 3 || a.shape[2] != 3 || (!allow_empty && !a.shape[0]))
    throw std::runtime_error("Expected nonempty Nx3x3 surface mesh");
  auto v = a.doubles();
  std::vector<Triangle> triangles(a.shape[0]);
  for (size_t i = 0; i < v.size(); ++i) {
    if (!std::isfinite(v[i])) throw std::runtime_error("Nonfinite surface mesh");
    triangles[i / 9][(i % 9) / 3][i % 3] = v[i];
  }
  return triangles;
}
Cloud readTrajectory(const std::string& path, const std::string& format, double height) {
  if (!std::isfinite(height) || height < 0 ||
      (format != "xyz" && format != "keyposes" && format != "tum"))
    throw std::invalid_argument("Invalid trajectory format or pose height");
  std::ifstream input(path);
  if (!input) throw std::runtime_error("Cannot open trajectory");
  Cloud out;
  std::string line;
  size_t columns = format == "xyz" ? 3 : 8;
  while (std::getline(input, line)) {
    auto comment = line.find('#');
    if (comment != std::string::npos) line.resize(comment);
    std::istringstream row(line);
    std::vector<double> values;
    double v;
    while (row >> v) values.push_back(v);
    if (!row.eof()) throw std::runtime_error("Invalid trajectory number");
    if (values.empty()) continue;
    if (values.size() != columns ||
        !std::all_of(values.begin(), values.end(), [](double x) { return std::isfinite(x); }))
      throw std::runtime_error("Invalid trajectory row");
    size_t k = columns == 3 ? 0 : 1;
    out.push_back({values[k], values[k + 1], values[k + 2] - height});
  }
  if (out.size() < 3) throw std::runtime_error("Need at least three trajectory rows");
  Point lo = out[0], hi = lo;
  for (auto& p : out)
    for (int k = 0; k < 3; ++k) {
      lo[k] = std::min(lo[k], p[k]);
      hi[k] = std::max(hi[k], p[k]);
    }
  double span = 0;
  for (int k = 0; k < 3; ++k) span += (hi[k] - lo[k]) * (hi[k] - lo[k]);
  if (std::sqrt(span) < .05) throw std::runtime_error("Trajectory has no useful motion");
  return out;
}
}  // namespace tgs
