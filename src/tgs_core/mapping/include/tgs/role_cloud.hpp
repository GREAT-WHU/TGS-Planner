#pragma once
#include "tgs/core.hpp"
#include <string>
namespace tgs {
// The three ordered views share coordinates only when they are exactly equal.
// Duplicate observations within a view remain duplicate observations.
struct RoleCloud {
  Cloud terrain, ground, obstacles;
};
size_t writeRoleCloud(const std::string& path, const RoleCloud& cloud,
                      const std::string& trajectory_hash);
RoleCloud readRoleCloud(const std::string& path, const std::string& trajectory_hash);
std::string fileSha256(const std::string& path);
}  // namespace tgs
