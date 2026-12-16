#pragma once
#include "tgs/global_planner.hpp"
namespace tgs {
struct SeamClip {
  int source, target;
  Point line;
  Geometry overlap;
  Point source_keep, target_keep;
  void validate() const;
  Point retainedSide(int region) const;
};
struct SeamPartition {
  std::map<int, Geometry> domains;
  std::map<int, Json::Value> evidence;
};
Geometry nearestSeamWindow(const Geometry& domain, Point own, Point other);
SeamPartition partitionIncidentSeams(const std::map<int, Geometry>& domains,
                                     const std::vector<SeamClip>& seams);
}  // namespace tgs
