#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include <geometry_msgs/Point.h>
#include <nav_msgs/Path.h>

namespace tgs_planner_ros {

inline double Dist3D(const geometry_msgs::Point& a, const geometry_msgs::Point& b) {
  return std::hypot(std::hypot(b.x - a.x, b.y - a.y), b.z - a.z);
}

inline double RouteLength(const nav_msgs::Path& leg) {
  double len = 0.0;
  for (std::size_t i = 1; i < leg.poses.size(); ++i) {
    len += Dist3D(leg.poses[i - 1].pose.position, leg.poses[i].pose.position);
  }
  return len;
}

// Split long routes into <=12m legs (extending up to 24m across stairs) so SCAN's
// local B-spline reference fits cleanly inside its bounded sliding map.
inline std::vector<nav_msgs::Path> SplitRouteLegs(const nav_msgs::Path& path) {
  std::vector<nav_msgs::Path> legs;
  if (path.poses.size() < 2) return legs;

  std::vector<double> arc(path.poses.size(), 0.0);
  for (std::size_t i = 1; i < path.poses.size(); ++i) {
    arc[i] = arc[i - 1] + Dist3D(path.poses[i - 1].pose.position, path.poses[i].pose.position);
  }
  auto near_stairs = [&](double s) {
    double zlo = 1e9, zhi = -1e9;
    for (std::size_t i = 0; i < path.poses.size(); ++i) {
      if (std::abs(arc[i] - s) <= 0.75) {
        zlo = std::min(zlo, path.poses[i].pose.position.z);
        zhi = std::max(zhi, path.poses[i].pose.position.z);
      }
    }
    return zhi - zlo >= 0.10;
  };

  nav_msgs::Path leg;
  leg.header = path.header;
  leg.poses.push_back(path.poses.front());
  double len = 0.0, along = 0.0;
  bool extended = false;

  for (std::size_t i = 1; i < path.poses.size(); ++i) {
    auto from = leg.poses.back();
    const auto& to = path.poses[i];
    double rem = Dist3D(from.pose.position, to.pose.position);
    while (rem > 1e-9) {
      const double cap = extended ? 24.0 : 12.0;
      const double take = std::min(rem, cap - len);
      auto pt = to;
      const double t = take / rem;
      pt.pose.position.x = from.pose.position.x + t * (to.pose.position.x - from.pose.position.x);
      pt.pose.position.y = from.pose.position.y + t * (to.pose.position.y - from.pose.position.y);
      pt.pose.position.z = from.pose.position.z + t * (to.pose.position.z - from.pose.position.z);
      leg.poses.push_back(pt);
      len += take;
      along += take;
      if (len >= 12.0 - 1e-8) {
        if (len < 24.0 - 1e-8 && near_stairs(along)) {
          extended = true;
        } else {
          legs.push_back(leg);
          leg.poses.clear();
          leg.poses.push_back(pt);
          len = 0.0;
          extended = false;
        }
      }
      from = pt;
      rem = Dist3D(from.pose.position, to.pose.position);
    }
  }
  if (len > 1e-6) legs.push_back(leg);
  return legs;
}

inline double TrackLegProgress(const nav_msgs::Path& leg, const geometry_msgs::Point& body,
                               double prev_progress) {
  double along = 0.0, best = 1e9, out = prev_progress;
  for (std::size_t i = 1; i < leg.poses.size(); ++i) {
    const auto& a = leg.poses[i - 1].pose.position;
    const auto& b = leg.poses[i].pose.position;
    const double len = Dist3D(a, b);
    if (len > 1e-9 && along + len >= prev_progress - 0.5 && along <= prev_progress + 1.5) {
      const double t = std::clamp(
          ((body.x - a.x) * (b.x - a.x) + (body.y - a.y) * (b.y - a.y) +
           (body.z - a.z) * (b.z - a.z)) /
              (len * len),
          0.0, 1.0);
      const double proj = along + t * len;
      geometry_msgs::Point p;
      p.x = a.x + t * (b.x - a.x);
      p.y = a.y + t * (b.y - a.y);
      p.z = a.z + t * (b.z - a.z);
      const double d = Dist3D(p, body);
      if (proj <= prev_progress + 1.5 && d < best) {
        best = d;
        out = proj;
      }
    }
    along += len;
  }
  return best <= 0.6 ? std::max(prev_progress, out) : prev_progress;
}

inline nav_msgs::Path BuildLegWindow(const std::vector<nav_msgs::Path>& legs, std::size_t index) {
  if (index == 0) return legs.front();
  const auto& prev = legs[index - 1];
  const double begin = std::max(0.0, RouteLength(prev) - 6.0);
  nav_msgs::Path win;
  win.header = legs[index].header;
  double along = 0.0;
  for (std::size_t i = 1; i < prev.poses.size(); ++i) {
    const auto& a = prev.poses[i - 1];
    const auto& b = prev.poses[i];
    const double len = Dist3D(a.pose.position, b.pose.position);
    if (len > 1e-9 && along + len >= begin && win.poses.empty()) {
      auto first = a;
      const double t = std::max(0.0, (begin - along) / len);
      first.pose.position.x += t * (b.pose.position.x - a.pose.position.x);
      first.pose.position.y += t * (b.pose.position.y - a.pose.position.y);
      first.pose.position.z += t * (b.pose.position.z - a.pose.position.z);
      win.poses.push_back(first);
    }
    if (!win.poses.empty()) win.poses.push_back(b);
    along += len;
  }
  win.poses.insert(win.poses.end(), legs[index].poses.begin() + 1, legs[index].poses.end());
  return win;
}

}  // namespace tgs_planner_ros
