#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include <Eigen/Core>

namespace tgs_core {

struct SurfaceFace {
  std::array<std::uint32_t, 3> vertices{{0, 0, 0}};
  std::uint32_t owner = 0;
  std::uint8_t cost = 0;
  std::uint8_t status = 0;

  bool IsTraversable() const { return cost == 0 && status == 0; }
};

struct SurfaceCell {
  std::int32_t gx = 0;
  std::int32_t gy = 0;
  std::int32_t sheet = 0;
  std::int32_t evidence = 0;  // Provenance bitmask (measured vs inferred).
};

struct SurfaceLink {
  std::uint32_t a = 0;
  std::uint32_t b = 0;
  std::uint32_t is_step = 0;  // 0: continuous seam, 1: explicit step transfer.
};

// Bounded multi-level surface map M = (V, F, E, B, Pi).
struct Surface {
  double resolution = 0.10;
  double max_step = 0.22;
  std::string frame = "map";

  std::vector<Eigen::Vector3d> vertices;
  std::vector<SurfaceFace> faces;
  std::vector<SurfaceCell> cells;
  std::vector<SurfaceLink> links;

  void Validate() const;

  // Auto-detects compact .tgs binary file (TGSSURF\x01) or v4 build directory.
  static Surface Load(const std::string& path, const std::string& default_frame = "map");
  static Surface LoadTgsFile(const std::string& path);
  static Surface LoadV4Directory(const std::string& dir, const std::string& frame = "map");

  void SaveTgsFile(const std::string& path) const;
};

}  // namespace tgs_core
