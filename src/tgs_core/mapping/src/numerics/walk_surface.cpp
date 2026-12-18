#include "tgs/stair_guard.hpp"
#include "tgs/walk_surface.hpp"
#include "spatial.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
namespace tgs {
namespace {
Point difference(Point a, Point b) {
  for (int k = 0; k < 3; ++k) a[k] -= b[k];
  return a;
}
double dotxy(Point a, Point b) { return a[0] * b[0] + a[1] * b[1]; }
double xy(Point a, Point b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }
double quantile(std::vector<double> v, double q) {
  std::sort(v.begin(), v.end());
  double t = q * (v.size() - 1);
  size_t i = t;
  return v[i] + (t - i) * (v[std::min(i + 1, v.size() - 1)] - v[i]);
}
double medianZ(const Cloud& q) {
  std::vector<double> z;
  for (auto p : q) z.push_back(p[2]);
  return quantile(z, .5);
}
Point roundPoint(Point p, int digits = 8) {
  double scale = std::pow(10., digits);
  for (auto& v : p) v = std::nearbyint(v * scale) / scale;
  return p;
}
Point onPlane(Point xy, Point center, Point gradient) {
  xy[2] = center[2] + dotxy(difference(xy, center), gradient);
  return roundPoint(xy);
}
Point offset(Point p, Point n, double scale) {
  for (int k = 0; k < 3; ++k) p[k] += n[k] * scale;
  return p;
}
void ground(const Cloud& raw, const Cloud& normals, const Cloud& sensors, const Cloud& shared,
            const WalkParameters& config, WalkSurface& result, const XYIndex& tree) {
  Cloud path = sensors, gradients(path.size(), {NAN, NAN, 0});
  size_t observed = 0, outliers = 0;
  for (size_t i = 0; i < path.size(); ++i) {
    auto p = path[i];
    double nominal = p[2] - config.sensor_height;
    Cloud q;
    for (auto id : tree.radius(p, .30))
      if (std::abs(raw[id][2] - nominal) <= config.height_correction &&
          std::abs(normals[id][2]) >= .55)
        q.push_back(raw[id]);
    double reference = std::max(nominal - .18, std::min(nominal + .18, shared[i][2]));
    outliers += std::abs(shared[i][2] - nominal) > .18;
    if (q.size() >= 4) {
      std::stable_sort(q.begin(), q.end(), [](Point a, Point b) { return a[2] < b[2]; });
      Cloud closest;
      double best = std::numeric_limits<double>::infinity();
      for (size_t first = 0; first < q.size();) {
        size_t last = first + 1;
        while (last < q.size() && q[last][2] - q[last - 1][2] <= .055) ++last;
        if (last - first >= 3) {
          Cloud group(q.begin() + first, q.begin() + last);
          double error = std::abs(medianZ(group) - nominal);
          if (error < best) {
            best = error;
            closest = std::move(group);
          }
        }
        first = last;
      }
      if (!closest.empty()) {
        q = std::move(closest);
        reference = medianZ(q);
        ++observed;
        if (q.size() >= 8) {
          Eigen::MatrixXd a(q.size(), 3);
          Eigen::VectorXd z(q.size());
          for (size_t k = 0; k < q.size(); ++k) {
            a.row(k) << q[k][0] - p[0], q[k][1] - p[1], 1.;
            z[k] = q[k][2];
          }
          Eigen::JacobiSVD<Eigen::MatrixXd> svd(a, Eigen::ComputeThinU | Eigen::ComputeThinV);
          auto fit = svd.solve(z).eval();
          std::vector<double> residuals;
          for (Eigen::Index k = 0; k < a.rows(); ++k)
            residuals.push_back(std::abs(a.row(k).dot(fit) - z[k]));
          if (fit.head<2>().norm() <= .85 && quantile(residuals, .9) <= .04 &&
              svd.singularValues().tail<1>()[0] > .05) {
            reference = std::max(nominal - config.height_correction,
                                 std::min(nominal + config.height_correction, fit[2]));
            gradients[i] = {fit[0], fit[1], 0};
          }
        }
      }
    }
    path[i][2] = reference;
  }
  std::vector<size_t> kept{0};
  for (size_t i = 1; i < path.size(); ++i)
    if (xy(path[i], path[kept.back()]) > .02 ||
        std::abs(path[i][2] - path[kept.back()][2]) > config.maximum_source_height_step)
      kept.push_back(i);
  if (kept.size() < 2) throw std::invalid_argument("Recorded walk has no horizontal extent");
  double change = 0;
  for (auto i : kept) {
    result.path.push_back(path[i]);
    result.gradients.push_back(gradients[i]);
    result.ground_report["kept_pose_indices"].append(Json::UInt64(i));
    change = std::max(change, std::abs(path[i][2] - shared[i][2]));
  }
  reviewStairIntervals(result, raw, normals, config, tree);
  for (size_t i = 1; i < result.path.size(); ++i) {
    const double distance = xy(result.path[i], result.path[i - 1]);
    const double dz = result.path[i][2] - result.path[i - 1][2];
    const double rise = std::abs(dz);
    const bool valid = distance > .02 && distance <= config.maximum_source_step &&
                 rise <= config.maximum_source_height_step + config.maximum_source_grade * distance;
    result.valid_intervals.push_back(valid);
    if (!valid) result.ground_report["rejected_intervals"].append(Json::UInt64(i - 1));
  }
  for (size_t i = 0; i < result.path.size(); ++i)
    if (!finite(result.gradients[i])) {
      const size_t before = i && result.valid_intervals[i - 1] ? i - 1 : i;
      const size_t after = i + 1 < result.path.size() && result.valid_intervals[i] ? i + 1 : i;
      auto a = result.path[before], b = result.path[after];
      auto v = difference(b, a);
      double den = std::max(dotxy(v, v), 1e-12);
      Point g{v[0] * v[2] / den, v[1] * v[2] / den, 0};
      double norm = std::hypot(g[0], g[1]);
      if (norm > .85) {
        g[0] *= .85 / norm;
        g[1] *= .85 / norm;
      }
      result.gradients[i] = g;
    }
  result.ground_report["original_poses"] = Json::UInt64(sensors.size());
  result.ground_report["locally_measured_ground_poses"] = Json::UInt64(observed);
  result.ground_report["shared_height_outliers_rejected"] = Json::UInt64(outliers);
  result.ground_report["maximum_change_from_shared_m"] = change;
  result.ground_report["sensor_height_m"] = config.sensor_height;
  result.ground_report["maximum_source_grade"] = config.maximum_source_grade;
  result.ground_report["maximum_source_height_step_m"] = config.maximum_source_height_step;
}
std::array<double, 2> observedWidth(const Cloud& raw, const Cloud& normals, const Cloud& obstacles,
                                    const XYIndex& tree, const XYIndex& static_tree, Point p,
                                    Point u, Point n, Point g, double radius,
                                    const WalkParameters& config) {
  std::array<std::vector<double>, 2> values, walls;
  for (auto id : tree.radius(p, config.lateral_search + .5)) {
    auto d = difference(raw[id], p);
    double along = dotxy(d, u), v = dotxy(d, n), residual = d[2] - dotxy(d, g);
    if (std::abs(along) > config.observation_window || std::abs(residual) > .16 ||
        std::abs(normals[id][2]) < .55)
      continue;
    if (v >= 0) values[0].push_back(v);
    if (v <= 0) values[1].push_back(-v);
  }
  for (auto id : static_tree.radius(p, config.lateral_search + .5)) {
    auto d = difference(obstacles[id], p);
    double along = dotxy(d, u), v = dotxy(d, n), z = d[2] - dotxy(d, g);
    if (std::abs(along) > config.observation_window || z < config.body_bottom || z > .65) continue;
    if (v > radius) walls[0].push_back(v);
    if (-v > radius) walls[1].push_back(-v);
  }
  std::array<double, 2> out{radius, radius};
  for (int j = 0; j < 2; ++j) {
    std::sort(values[j].begin(), values[j].end());
    for (auto v : values[j]) {
      if (v <= out[j]) continue;
      if (v - out[j] > config.lateral_gap) break;
      out[j] = std::min(v, config.lateral_search);
    }
    if (!walls[j].empty())
      out[j] = std::min(
          out[j], std::max(radius, *std::min_element(walls[j].begin(), walls[j].end()) - .08));
  }
  return out;
}
}  // namespace
void WalkParameters::validate() const {
  for (auto v :
       {minimum_width, sensor_height, height_correction, maximum_source_step, lateral_search,
        observation_window, lateral_gap, replacement_height_band, body_bottom, body_top,
        maximum_source_grade, maximum_source_height_step})
    if (!std::isfinite(v) || v <= 0) throw std::invalid_argument("Invalid walk distance");
  if (!std::isfinite(padding) || padding < 0 || cap_sides < 8 || cap_sides > 1024 ||
      cap_sides % 2 || body_top <= body_bottom)
    throw std::invalid_argument("Invalid walk construction parameters");
}
WalkSurface constructRecordedWalk(const Cloud& raw, const Cloud& normals, const Cloud& obstacles,
                                  const Cloud& sensors, const Cloud& shared, bool trusted,
                                  const WalkParameters& config) {
  if (!trusted)
    throw std::invalid_argument("Recorded walk needs explicit actual-execution authority");
  config.validate();
  if (raw.size() != normals.size() || sensors.size() != shared.size() || sensors.size() < 2 ||
      raw.empty() || obstacles.empty())
    throw std::invalid_argument("Invalid recorded walk inputs");
  for (auto c : {&raw, &normals, &obstacles, &sensors, &shared})
    for (auto p : *c)
      if (!finite(p)) throw std::invalid_argument("Nonfinite walk input");
  WalkSurface result;
  XYIndex tree(raw);
  ground(raw, normals, sensors, shared, config, result, tree);
  double radius = std::max(config.minimum_width / 2 + config.padding,
                           config.minimum_width / 2 / std::cos(M_PI / config.cap_sides) + 1e-7);
  XYIndex stree(obstacles);
  const auto& path = result.path;
  const auto& g = result.gradients;
  struct Section {
    Point u, n;
    std::vector<double> stations;
    std::vector<std::array<double, 2>> widths;
    std::array<double, 2> narrow;
  };
  std::vector<Section> sections;
  for (size_t i = 0; i + 1 < path.size(); ++i) {
    auto a = path[i], b = path[i + 1];
    double length = xy(a, b);
    auto u = difference(b, a);
    u = {u[0] / std::max(length, 1e-12), u[1] / std::max(length, 1e-12), 0};
    Point n{-u[1], u[0], 0};
    Section section;
    section.u = u;
    section.n = n;
    section.narrow = {INFINITY, INFINITY};
    if (!result.valid_intervals[i]) {
      sections.push_back(std::move(section));
      continue;
    }
    size_t steps = std::max<size_t>(2, size_t(std::ceil(length / .20)) + 1);
    for (size_t j = 0; j < steps; ++j) {
      double t = double(j) / (steps - 1);
      auto width = observedWidth(raw, normals, obstacles, tree, stree, interpolate3(a, b, t), u, n,
                                 interpolate3(g[i], g[i + 1], t), radius, config);
      section.stations.push_back(t);
      section.widths.push_back(width);
      for (int k = 0; k < 2; ++k) section.narrow[k] = std::min(section.narrow[k], width[k]);
    }
    sections.push_back(std::move(section));
  }
  for (size_t i = 0; i < path.size(); ++i) {
    const bool has_previous = i > 0 && result.valid_intervals[i - 1];
    const bool has_next = i < result.valid_intervals.size() && result.valid_intervals[i];
    if (!has_previous && !has_next) {
      result.ground_report["isolated_pose_without_walk_authority"].append(Json::UInt64(i));
      continue;
    }
    std::set<double> angles;
    for (int k = 0; k < config.cap_sides; ++k)
      angles.insert(std::nearbyint((2 * M_PI * k / config.cap_sides) * 1e12) / 1e12);
    for (int j : {int(i) - 1, int(i)})
      if (j >= 0 && size_t(j) < sections.size() && result.valid_intervals[j]) {
        auto n = sections[j].n;
        double angle = std::fmod(std::atan2(n[1], n[0]) + 2 * M_PI, 2 * M_PI);
        angles.insert(std::nearbyint(angle * 1e12) / 1e12);
        angles.insert(std::nearbyint(std::fmod(angle + M_PI, 2 * M_PI) * 1e12) / 1e12);
      }
    Cloud xy_ring, ring;
    for (auto angle : angles) {
      Point p{path[i][0] + radius * std::cos(angle), path[i][1] + radius * std::sin(angle), 0};
      xy_ring.push_back(p);
      ring.push_back(onPlane(p, path[i], g[i]));
    }
    WalkPatch patch;
    patch.plane = {g[i][0], g[i][1], path[i][2] - dotxy(g[i], path[i])};
    patch.domain = Geometry::polygon(xy_ring);
    patch.kind = "recorded_walk_node";
    patch.interval = i;
    patch.core = true;
    for (size_t k = 0; k < ring.size(); ++k)
      patch.triangles.push_back({roundPoint(path[i]), ring[k], ring[(k + 1) % ring.size()]});
    result.patches.push_back(std::move(patch));
  }
  for (size_t i = 0; i + 1 < path.size(); ++i) {
    if (!result.valid_intervals[i]) continue;
    auto a = path[i], b = path[i + 1];
    auto& s = sections[i];
    auto n = s.n;
    auto c0 = roundPoint(a), c1 = roundPoint(b), l0 = onPlane(offset(a, n, radius), a, g[i]),
         r0 = onPlane(offset(a, n, -radius), a, g[i]),
         l1 = onPlane(offset(b, n, radius), b, g[i + 1]),
         r1 = onPlane(offset(b, n, -radius), b, g[i + 1]);
    std::vector<Triangle> core{{c0, l0, l1}, {c0, l1, c1}, {c0, c1, r1}, {c0, r1, r0}}, band;
    // observedWidth returns both sides.  The original side loop called it
    // twice with exactly the same midpoint, frame, gradient and observations.
    std::vector<std::array<double, 2>> midpoint_widths;
    midpoint_widths.reserve(s.stations.size() ? s.stations.size() - 1 : 0);
    for (size_t k = 0; k + 1 < s.stations.size(); ++k) {
      const double mid = (s.stations[k] + s.stations[k + 1]) / 2;
      midpoint_widths.push_back(observedWidth(raw, normals, obstacles, tree, stree,
          interpolate3(a, b, mid), s.u, n, interpolate3(g[i], g[i + 1], mid), radius, config));
    }
    for (int j = 0; j < 2; ++j)
      for (size_t k = 0; k + 1 < s.stations.size(); ++k) {
        double sign = j == 0 ? 1. : -1., t0 = s.stations[k], t1 = s.stations[k + 1];
        const auto& observed = midpoint_widths[k];
        double width = std::min({s.widths[k][j], s.widths[k + 1][j], observed[j]});
        if (width <= radius + 1e-5) continue;
        Point inner0 = j == 0 ? l0 : r0, inner1 = j == 0 ? l1 : r1;
        auto x0 = interpolate3(inner0, inner1, t0), x1 = interpolate3(inner0, inner1, t1);
        Point delta{sign * (width - radius) * n[0], sign * (width - radius) * n[1], 0};
        auto o0 = offset(x0, delta, 1), o1 = offset(x1, delta, 1);
        o0[2] += dotxy(delta, interpolate3(g[i], g[i + 1], t0));
        o1[2] += dotxy(delta, interpolate3(g[i], g[i + 1], t1));
        band.push_back({x0, o0, o1});
        band.push_back({x0, o1, x1});
      }
    for (int k = 0; k < 2; ++k)
      for (auto tri : (k == 0 ? core : band)) {
        Eigen::Matrix3d a;
        Eigen::Vector3d z;
        for (int j = 0; j < 3; ++j) {
          a.row(j) << tri[j][0], tri[j][1], 1.;
          z[j] = tri[j][2];
        }
        if (std::abs(a.determinant()) < 1e-9) continue;
        auto plane = a.fullPivLu().solve(z).eval();
        result.patches.push_back({{tri},
                                  {plane[0], plane[1], plane[2]},
                                  Geometry::polygon({tri[0], tri[1], tri[2]}),
                                  k == 0 ? "recorded_walk_strip" : "observed_lateral_band",
                                  i,
                                  k == 0});
      }
    Json::Value section;
    section["interval"] = Json::UInt64(i);
    section["length_m"] = xy(a, b);
    for (int j = 0; j < 2; ++j) {
      section["left_widths_m"].append(s.narrow[0]);
      section["right_widths_m"].append(s.narrow[1]);
    }
    result.sections.append(section);
  }
  return result;
}
Cloud filterExecutedBody(const Cloud& obstacles, const WalkSurface& walk,
                         std::vector<size_t>* removed, const WalkParameters& config) {
  config.validate();
  if (walk.path.size() != walk.gradients.size() ||
      walk.path.size() != walk.valid_intervals.size() + 1)
    throw std::invalid_argument("Invalid walk filtering input");
  std::vector<bool> mask(obstacles.size(), false);
  XYIndex tree(obstacles);
  std::vector<std::vector<const WalkPatch*>> observed_core(walk.valid_intervals.size());
  if (walk.observed_support_only) {
    for (const auto& patch : walk.patches) {
      if (!patch.core) continue;
      if (patch.interval < observed_core.size()) observed_core[patch.interval].push_back(&patch);
      if (patch.kind == "recorded_walk_node" && patch.interval > 0 &&
          patch.interval - 1 < observed_core.size())
        observed_core[patch.interval - 1].push_back(&patch);
    }
  }
  double radius = config.minimum_width / 2;
  for (size_t i = 0; i + 1 < walk.path.size(); ++i)
    if (walk.valid_intervals[i]) {
      auto a = walk.path[i], b = walk.path[i + 1], v = difference(b, a);
      double length = xy(a, b);
      for (auto id : tree.radius(interpolate3(a, b, .5), length / 2 + radius)) {
        auto q = obstacles[id];
        double t = std::max(
            0., std::min(1., dotxy(difference(q, a), v) / std::max(length * length, 1e-12)));
        auto near = interpolate3(a, b, t), delta = difference(q, near);
        double z =
            near[2] + dotxy(delta, interpolate3(walk.gradients[i], walk.gradients[i + 1], t));
        if (std::hypot(delta[0], delta[1]) > radius || q[2] - z < config.body_bottom ||
            q[2] - z > config.body_top) continue;
        bool supported = !walk.observed_support_only;
        for (const auto* patch : observed_core[i]) {
          const double height = q[2] - planeHeight(patch->plane, q);
          if (height >= config.body_bottom && height <= config.body_top &&
              patch->domain.covers(Geometry::point(q))) {
            supported = true;
            break;
          }
        }
        if (supported) mask[id] = true;
      }
    }
  Cloud result;
  if (removed) removed->clear();
  for (size_t i = 0; i < obstacles.size(); ++i) {
    if (!mask[i])
      result.push_back(obstacles[i]);
    else if (removed)
      removed->push_back(i);
  }
  return result;
}
}  // namespace tgs
