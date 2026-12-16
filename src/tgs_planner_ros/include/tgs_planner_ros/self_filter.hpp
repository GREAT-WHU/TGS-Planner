#pragma once

#include <algorithm>
#include <cmath>

namespace tgs_planner_ros {

// Rigid Go2 torso, head, and measured leg-echo self-filter in base_link.
// Removes only self returns before prior-live traversability fusion so leg
// echoes cannot occupy SCAN-Planner's start double-cylinder.
struct RobotSelfFilter {
  double half_x = 0.20;
  double half_y = 0.11;
  double half_z = 0.08;
  bool filter_go2_head = true;
  double head_margin = 0.03;
  bool filter_leg_echo = true;

  bool Contains(double x, double y, double z) const {
    if (std::abs(x) <= half_x && std::abs(y) <= half_y && std::abs(z) <= half_z) {
      return true;
    }
    if (filter_go2_head && x >= 0.235 - head_margin && x <= 0.340 + head_margin &&
        std::abs(y) <= 0.050 + head_margin) {
      const double lower_dx = x - 0.293;
      const double lower_dz = z + 0.060;
      const double lower_radius = 0.047 + head_margin;
      if (lower_dx * lower_dx + y * y + lower_dz * lower_dz <= lower_radius * lower_radius) {
        return true;
      }
      const double radial_gap = std::max(0.0, std::hypot(x - 0.285, y) - 0.050);
      const double height_gap = std::max(0.0, std::abs(z - 0.010) - 0.045);
      if (radial_gap * radial_gap + height_gap * height_gap <= head_margin * head_margin) {
        return true;
      }
    }
    if (!filter_leg_echo) return false;
    const bool leg_root = std::abs(x) >= 0.12 && std::abs(x) <= 0.36 &&
                          std::abs(y) >= 0.05 && std::abs(y) <= 0.28 &&
                          z >= -0.10 && z <= 0.18;
    const bool right_front_leg = x >= 0.21 && x <= 0.38 &&
                                 y >= -0.38 && y <= -0.28 &&
                                 std::abs(z) <= 0.13;
    return leg_root || right_front_leg;
  }
};

// MID360 tag bits 4:5 encode point confidence (0x10 / 0x20 = medium/low multipath noise).
inline bool IsMid360LowConfidence(std::uint8_t tag) {
  const std::uint8_t conf = tag & 0x30U;
  return conf == 0x10U || conf == 0x20U;
}

}  // namespace tgs_planner_ros
