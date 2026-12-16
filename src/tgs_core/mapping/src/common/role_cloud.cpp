#include "tgs/role_cloud.hpp"
#include "tgs/global_planner.hpp"
#include <openssl/sha.h>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <cstring>
#include <cmath>
#include <limits>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <stdexcept>
namespace tgs {
std::string fileSha256(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("Cannot hash input: " + path);
  SHA256_CTX ctx;
  SHA256_Init(&ctx);
  char buffer[65536];
  while (f) {
    f.read(buffer, sizeof(buffer));
    SHA256_Update(&ctx, buffer, f.gcount());
  }
  if (!f.eof()) throw std::runtime_error("Input read failed: " + path);
  unsigned char digest[SHA256_DIGEST_LENGTH];
  SHA256_Final(digest, &ctx);
  std::ostringstream out;
  for (auto b : digest) out << std::hex << std::setfill('0') << std::setw(2) << int(b);
  return out.str();
}
namespace {
void append(std::vector<unsigned char>& out, std::uint64_t v, int bytes) {
  for (int i = 0; i < bytes; ++i) out.push_back((v >> (8 * i)) & 255);
}
void writeAll(int fd, const unsigned char* p, size_t n) {
  while (n) {
    auto done = ::write(fd, p, n);
    if (done < 0 && errno == EINTR) continue;
    if (done <= 0) throw std::runtime_error("Cannot write merged PCD");
    p += done;
    n -= done;
  }
}
}  // namespace
size_t writeRoleCloud(const std::string& path, const RoleCloud& cloud,
                      const std::string& trajectory_hash) {
  if (trajectory_hash.size() != 64) throw std::invalid_argument("Missing trajectory digest");
  const Cloud* views[] = {&cloud.terrain, &cloud.ground, &cloud.obstacles};
  Cloud bank;
  std::vector<std::array<std::int32_t, 3>> rows;
  std::map<Point, std::vector<size_t>> lookup;
  bool float_exact = true;
  for (int role = 0; role < 3; ++role) {
    if (role != 1 && views[role]->empty())
      throw std::invalid_argument("Invalid role cloud size");
    // TGS_ROLE_CLOUD 1 uses signed 32-bit source-row ids and -1 for absent roles.
    if (!views[role]->empty() && views[role]->size() - 1 >
                                    static_cast<size_t>(std::numeric_limits<std::int32_t>::max()))
      throw std::overflow_error("Role source row exceeds TGS_ROLE_CLOUD 1 int32 format");
    for (size_t i = 0; i < views[role]->size(); ++i) {
      auto p = (*views[role])[i];
      if (!finite(p)) throw std::invalid_argument("Nonfinite role cloud");
      for (auto v : p) float_exact &= double(float(v)) == v;
      auto& candidates = lookup[p];
      size_t id = bank.size();
      for (auto c : candidates)
        if (rows[c][role] < 0) {
          id = c;
          break;
        }
      if (id == bank.size()) {
        bank.push_back(p);
        rows.push_back({-1, -1, -1});
        candidates.push_back(id);
      }
      rows[id][role] = static_cast<std::int32_t>(i);
    }
  }
  const int size = float_exact ? 4 : 8;
  std::ostringstream header;
  header << "# TGS_ROLE_CLOUD 1\n# TGS_TRAJECTORY_SHA256 " << trajectory_hash
         << "\nVERSION .7\nFIELDS x y z raw_id ground_id static_id\nSIZE " << size << " " << size
         << " " << size << " 4 4 4\nTYPE F F F I I I\nCOUNT 1 1 1 1 1 1\nWIDTH " << bank.size()
         << "\nHEIGHT 1\nVIEWPOINT 0 0 0 1 0 0 0\nPOINTS " << bank.size() << "\nDATA binary\n";
  auto h = header.str();
  std::vector<unsigned char> bytes(h.begin(), h.end());
  const size_t stride = 3 * size + 12;
  if (bank.size() > (bytes.max_size() - bytes.size()) / stride)
    throw std::overflow_error("Merged PCD payload exceeds addressable storage");
  bytes.reserve(bytes.size() + bank.size() * stride);
  for (size_t i = 0; i < bank.size(); ++i) {
    for (auto v : bank[i]) {
      if (size == 4) {
        float f = v;
        std::uint32_t u;
        std::memcpy(&u, &f, 4);
        append(bytes, u, 4);
      } else {
        std::uint64_t u;
        std::memcpy(&u, &v, 8);
        append(bytes, u, 8);
      }
    }
    for (auto row : rows[i]) append(bytes, std::uint32_t(row), 4);
  }
  int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644);
  if (fd < 0) throw std::runtime_error("Use a new merged PCD path");
  try {
    writeAll(fd, bytes.data(), bytes.size());
    if (::close(fd) != 0) {
      fd = -1;
      throw std::runtime_error("PCD close failed");
    }
    fd = -1;
  } catch (...) {
    if (fd >= 0) ::close(fd);
    ::unlink(path.c_str());
    throw;
  }
  return bank.size();
}
RoleCloud readRoleCloud(const std::string& path, const std::string& trajectory_hash) {
  std::ifstream in(path, std::ios::binary);
  std::string line;
  bool version = false, matched = false;
  while (std::getline(in, line)) {
    if (line == "# TGS_ROLE_CLOUD 1") version = true;
    if (line == "# TGS_TRAJECTORY_SHA256 " + trajectory_hash) matched = true;
    if (line.rfind("DATA ", 0) == 0) break;
  }
  if (!version || !matched || trajectory_hash.size() != 64)
    throw std::runtime_error("Merged PCD version or paired trajectory mismatch");
  std::vector<std::vector<double>> ids;
  auto points = readPcdColumns(path, {"raw_id", "ground_id", "static_id"}, &ids);
  RoleCloud result;
  Cloud* views[] = {&result.terrain, &result.ground, &result.obstacles};
  std::vector<bool> used(points.size(), false);
  for (int k = 0; k < 3; ++k) {
    size_t n = 0;
    for (auto v : ids[k]) {
      if (!std::isfinite(v) || v != std::floor(v) || v < -1 || v >= double(points.size()))
        throw std::runtime_error("Invalid merged PCD source row");
      if (v >= 0) n = std::max(n, size_t(v) + 1);
    }
    if (!n && k != 1) throw std::runtime_error("Missing merged PCD source view");
    views[k]->resize(n);
    std::vector<bool> present(n, false);
    for (size_t i = 0; i < points.size(); ++i)
      if (ids[k][i] >= 0) {
        auto row = size_t(ids[k][i]);
        if (present[row]) throw std::runtime_error("Duplicate merged PCD source row");
        present[row] = true;
        (*views[k])[row] = points[i];
        used[i] = true;
      }
    for (bool v : present)
      if (!v) throw std::runtime_error("Missing merged PCD source row");
  }
  for (bool v : used)
    if (!v) throw std::runtime_error("Unassigned merged PCD point");
  return result;
}
}  // namespace tgs
