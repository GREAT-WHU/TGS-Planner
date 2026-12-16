#include "tgs/trajectory_loft.hpp"
#include "tgs/geometry.hpp"
#include "spatial.hpp"
#include "prepared_observations.hpp"
#include <memory>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace tgs {
namespace {
double dot(Point a, Point b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double xy(Point a, Point b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }
Point subtract(Point a, Point b) {
  for (int k = 0; k < 3; ++k) a[k] -= b[k];
  return a;
}
double quantile(std::vector<double> v, double p) {
  if (v.empty()) return NAN;
  std::sort(v.begin(), v.end());
  double i = p * (v.size() - 1);
  size_t a = i;
  return v[a] + (i - a) * (v[std::min(a + 1, v.size() - 1)] - v[a]);
}
double span(const std::vector<double>& v) {
  return v.empty() ? 0
                   : *std::max_element(v.begin(), v.end()) - *std::min_element(v.begin(), v.end());
}
Point interpolate(const Cloud& path, const std::vector<double>& arc, double s) {
  if (s <= 0) return path.front();
  if (s >= arc.back()) return path.back();
  auto i = std::upper_bound(arc.begin(), arc.end(), s) - arc.begin();
  return interpolate3(path[i - 1], path[i], (s - arc[i - 1]) / (arc[i] - arc[i - 1]));
}
std::array<double, 2> interval(std::vector<double> values, double gap) {
  if (values.size() < 3) return {NAN, NAN};
  std::sort(values.begin(), values.end());
  double best = INFINITY;
  std::array<double, 2> result{NAN, NAN};
  for (size_t i = 0; i < values.size();) {
    size_t j = i + 1;
    while (j < values.size() && values[j] - values[j - 1] <= gap) ++j;
    if (j - i >= 3 && values[i] <= gap / 2 && values[j - 1] >= -gap / 2) {
      double distance = INFINITY;
      for (size_t k = i; k < j; ++k) distance = std::min(distance, std::abs(values[k]));
      if (distance < best) {
        best = distance;
        result = {values[i], values[j - 1]};
      }
    }
    i = j;
  }
  return result;
}
struct Observation {
  size_t row;
  double along, lateral, residual;
};
std::pair<double, std::vector<size_t>> wall(const std::vector<Observation>& rows, int sign,
                                            const LoftParameters& p) {
  std::set<int> bins;
  for (auto q : rows)
    if (sign * q.lateral > p.minimum_half_width && sign * q.lateral < p.lateral_search)
      bins.insert(std::floor(sign * q.lateral / p.wall_bin));
  for (int bin : bins) {
    std::vector<double> distances, z, along;
    std::vector<size_t> ids;
    for (auto q : rows) {
      double d = sign * q.lateral;
      if (d > p.minimum_half_width && d < p.lateral_search &&
          std::abs(d - (bin + .5) * p.wall_bin) <= p.wall_bin) {
        distances.push_back(d);
        z.push_back(q.residual);
        along.push_back(q.along);
        ids.push_back(q.row);
      }
    }
    if (ids.size() >= size_t(p.wall_minimum_points) && span(z) >= p.wall_minimum_height_span &&
        *std::min_element(z.begin(), z.end()) <= p.robot_height + p.safety_margin &&
        span(along) >= p.observation_half_window / 2)
      return {quantile(distances, .1) - p.wall_margin, ids};
  }
  return {NAN, {}};
}
}  // namespace
void LoftParameters::validate() const {
  for (double v : {spacing,
                   tangent_window,
                   observation_half_window,
                   lateral_search,
                   ground_tolerance,
                   support_gap,
                   wall_bottom,
                   wall_top,
                   wall_bin,
                   wall_margin,
                   wall_minimum_height_span,
                   robot_height,
                   body_bottom,
                   safety_margin,
                   missing_section_limit,
                   maximum_source_step,
                   near_drop_minimum,
                   near_drop_maximum,
                   minimum_half_width,
                   maximum_lateral_grade})
    if (!std::isfinite(v) || v <= 0)
      throw std::invalid_argument("Invalid trajectory loft parameter");
  if (wall_minimum_points < 1 || wall_top <= wall_bottom || near_drop_maximum <= near_drop_minimum)
    throw std::invalid_argument("Invalid loft evidence interval");
}
LoftResult fitTrajectoryRegionPrepared(const Cloud& raw, const Cloud& normals, const Cloud& original,
                               const LoftParameters& p, PreparedObservationContext* prepared) {
  p.validate();
  if (raw.empty() || raw.size() != normals.size() || original.size() < 2)
    throw std::invalid_argument("Aligned raw/normals and recorded ground path required");
  if(prepared){
    prepared->requirePair(raw,normals);++prepared->loft_calls;
    for(auto q:original)if(!finite(q))throw std::invalid_argument("Nonfinite loft input");
  }else for (auto c : {&raw, &normals, &original})
    for (auto q : *c)
      if (!finite(q)) throw std::invalid_argument("Nonfinite loft input");
  Cloud path{original[0]};
  std::vector<size_t> original_ids{0};
  for (size_t i = 1; i < original.size(); ++i)
    if (xy(original[i], original[i - 1]) > 1e-6) {
      path.push_back(original[i]);
      original_ids.push_back(i);
    }
  if (path.size() < 2) throw std::invalid_argument("Loft source has no horizontal extent");
  std::vector<double> source_arc{0}, lengths;
  for (size_t i = 1; i < path.size(); ++i) {
    lengths.push_back(xy(path[i], path[i - 1]));
    source_arc.push_back(source_arc.back() + lengths.back());
  }
  const double sample_count = std::ceil(source_arc.back() / p.spacing);
  const size_t maximum_samples = std::min(Cloud().max_size(), std::set<double>().max_size());
  if (!std::isfinite(sample_count) || sample_count < 0 ||
      static_cast<long double>(sample_count) > maximum_samples)
    throw std::overflow_error("Loft samples exceed addressable storage");
  std::set<double> positions(source_arc.begin(), source_arc.end());
  for (size_t k = 0; k * p.spacing < source_arc.back(); ++k) positions.insert(k * p.spacing);
  if (positions.size() > Cloud().max_size())
    throw std::overflow_error("Loft samples exceed addressable storage");
  std::vector<double> arc(positions.begin(), positions.end()), grades;
  Cloud axes, expected;
  LoftResult result;
  for (double s : arc) {
    auto centre = interpolate(path, source_arc, s),
         delta = subtract(
             interpolate(path, source_arc, std::min(source_arc.back(), s + p.tangent_window)),
             interpolate(path, source_arc, std::max(0., s - p.tangent_window)));
    double horizontal = std::max(std::hypot(delta[0], delta[1]), 1e-9);
    Point axis{delta[0] / horizontal, delta[1] / horizontal, 0};
    double grade = delta[2] / horizontal;
    Point normal{-grade * axis[0], -grade * axis[1], 1};
    double len = std::sqrt(dot(normal, normal));
    for (auto& v : normal) v /= len;
    result.centres.push_back(centre);
    axes.push_back(axis);
    grades.push_back(grade);
    expected.push_back(normal);
    result.lateral_axes.push_back({-axis[1], axis[0], 0});
    size_t j = std::upper_bound(source_arc.begin(), source_arc.end(), s) - source_arc.begin();
    j = std::max<size_t>(1, std::min(j, path.size() - 1));
    double t = (s - source_arc[j - 1]) / (source_arc[j] - source_arc[j - 1]);
    result.source_coordinate.push_back(original_ids[j - 1] +
                                       t * (original_ids[j] - original_ids[j - 1]));
  }
  const size_t n = arc.size();
  result.widths.assign(n, {NAN, NAN});
  result.lateral_grades.assign(n, 0);
  std::vector<bool> veto(n, false);
  std::unique_ptr<XYIndex> owned_tree;
  if(!prepared)owned_tree.reset(new XYIndex(raw));
  const XYIndex& tree=prepared?prepared->xyIndex():*owned_tree;
  for (size_t i = 0; i < n; ++i) {
    auto centre = result.centres[i], axis = axes[i], lateral = result.lateral_axes[i];
    std::vector<Observation> rows;
    std::vector<double> lateral_fit;
    for (auto id : tree.radius(centre, p.lateral_search + p.observation_half_window)) {
      auto d = subtract(raw[id], centre);
      double u = dot(d, axis), w = dot(d, lateral);
      if (std::abs(u) > p.observation_half_window || std::abs(w) > p.lateral_search) continue;
      double z = d[2] - grades[i] * u;
      rows.push_back({id, u, w, z});
      if (std::abs(z) <= p.ground_tolerance && std::abs(normals[id][2]) >= .55 &&
          std::abs(w) >= .35)
        lateral_fit.push_back(z / w);
    }
    if (p.fit_lateral_height && lateral_fit.size() >= 12) {
      result.lateral_grades[i] = std::max(
          -p.maximum_lateral_grade, std::min(p.maximum_lateral_grade, quantile(lateral_fit, .5)));
      for (auto& q : rows) q.residual -= result.lateral_grades[i] * q.lateral;
      expected[i] = {-grades[i] * axis[0] - result.lateral_grades[i] * lateral[0],
                     -grades[i] * axis[1] - result.lateral_grades[i] * lateral[1], 1};
      double norm = std::sqrt(dot(expected[i], expected[i]));
      for (auto& v : expected[i]) v /= norm;
    }
    std::vector<double> ground, drop_depth, obstacle_z;
    std::vector<Observation> walls;
    std::vector<size_t> drops, obstacles;
    size_t near_ground = 0;
    for (auto q : rows) {
      auto normal = normals[q.row];
      bool is_ground = std::abs(q.residual) <= p.ground_tolerance && std::abs(normal[2]) >= .55;
      if (is_ground) {
        ground.push_back(q.lateral);
        near_ground += std::abs(q.lateral) < .25 && std::abs(q.along) < .18;
      }
      if (q.residual >= p.wall_bottom && q.residual <= p.wall_top &&
          std::abs(dot(normal, lateral)) >= .65)
        walls.push_back(q);
      if (q.residual < -p.near_drop_minimum && q.residual > -p.near_drop_maximum &&
          std::abs(q.lateral) < .25 && std::abs(q.along) < .18 &&
          std::abs(dot(normal, expected[i])) > .97) {
        drops.push_back(q.row);
        drop_depth.push_back(q.residual);
      }
      if (q.residual > p.body_bottom && q.residual < p.robot_height + p.safety_margin &&
          std::abs(q.lateral) < .12 && std::abs(q.along) < .12) {
        obstacles.push_back(q.row);
        obstacle_z.push_back(q.residual);
      }
    }
    auto support = interval(ground, p.support_gap);
    auto left = wall(walls, -1, p), right = wall(walls, 1, p);
    bool drop_veto = drops.size() >= 6 && near_ground < 3, coexists = false;
    if (drop_veto) {
      double depth = quantile(drop_depth, .5);
      bool both = true;
      auto context = tree.radius(centre, 1.5);
      for (double direction : {-1., 1.}) {
        size_t upper_count = 0, lower_count = 0;
        std::set<std::pair<int, int>> upper_cells, lower_cells;
        for (auto id : context) {
          auto d = subtract(raw[id], centre);
          double u = dot(d, axis), w = dot(d, lateral),
                 z = d[2] - grades[i] * u - result.lateral_grades[i] * w;
          if (direction * u <= .4 || direction * u >= 1.3 || std::abs(w) >= .4 ||
              std::abs(dot(normals[id], expected[i])) <= .97)
            continue;
          auto cell = std::make_pair(int(std::floor(u / .20)), int(std::floor(w / .20)));
          if (std::abs(z) < p.ground_tolerance) {
            ++upper_count;
            upper_cells.insert(cell);
          }
          if (std::abs(z - depth) < p.ground_tolerance) {
            ++lower_count;
            lower_cells.insert(cell);
          }
        }
        std::set<int> common;
        for (auto cell : upper_cells)
          if (lower_cells.count(cell)) common.insert(cell.first);
        both &= upper_count >= 6 && lower_count >= 6 && common.size() >= 3;
      }
      coexists = both;
      drop_veto = !coexists;
    }
    bool obstacle_veto = obstacles.size() >= 6 && span(obstacle_z) > .08;
    veto[i] = drop_veto || obstacle_veto;
    std::string kind = "unobserved_section";
    if (std::isfinite(left.first) && std::isfinite(right.first)) {
      result.widths[i] = {-left.first, right.first};
      kind = "two_measured_sides";
    } else if (std::isfinite(support[0])) {
      result.widths[i] = {
          std::isfinite(left.first) ? std::max(support[0], -left.first) : support[0],
          std::isfinite(right.first) ? std::min(support[1], right.first) : support[1]};
      kind = "ground_extent_with_obstacle_clip";
    }
    auto& width = result.widths[i];
    if (std::isfinite(width[0]) && std::isfinite(width[1]) &&
        !(width[0] < -p.minimum_half_width && width[1] > p.minimum_half_width)) {
      width = {NAN, NAN};
      kind = "source_not_bracketed";
    }
    Json::Value e;
    e["kind"] = kind;
    e["ground_returns"] = Json::UInt64(ground.size());
    e["lateral_grade"] = result.lateral_grades[i];
    e["lateral_fit_observations"] = Json::UInt64(lateral_fit.size());
    e["lower_sheet_coexists_on_both_sides"] = coexists;
    for (auto pair : std::vector<std::pair<std::string, std::vector<size_t>>>{
             {"left_wall_RAW_rows", left.second},
             {"right_wall_RAW_rows", right.second},
             {"drop_RAW_rows", drop_veto ? drops : std::vector<size_t>{}},
             {"obstacle_RAW_rows", obstacle_veto ? obstacles : std::vector<size_t>{}}}) {
      e[pair.first] = Json::Value(Json::arrayValue);
      for (auto id : pair.second) e[pair.first].append(Json::UInt64(id));
    }
    if (drop_veto)
      e["veto"] = "near_surface_drop";
    else if (obstacle_veto)
      e["veto"] = "source_obstacle";
    else
      e["veto"] = Json::Value();
    result.evidence.append(e);
  }
  std::vector<bool> measured(n);
  for (size_t i = 0; i < n; ++i)
    measured[i] = std::isfinite(result.widths[i][0]) && std::isfinite(result.widths[i][1]);
  for (size_t i = 0; i < n;) {
    if (measured[i] || veto[i]) {
      ++i;
      continue;
    }
    size_t last = i + 1;
    while (last < n && !measured[last] && !veto[last]) ++last;
    if (i > 0 && last < n && measured[i - 1] && measured[last] &&
        arc[last] - arc[i - 1] <= p.missing_section_limit) {
      bool blocked = false;
      for (size_t j = i - 1; j <= last; ++j) blocked = blocked || veto[j];
      if (!blocked)
        for (size_t j = i; j < last; ++j) {
          double t = (arc[j] - arc[i - 1]) / (arc[last] - arc[i - 1]);
          for (int side = 0; side < 2; ++side)
            result.widths[j][side] = result.widths[i - 1][side] +
                                     t * (result.widths[last][side] - result.widths[i - 1][side]);
          result.evidence[Json::ArrayIndex(j)]["kind"] = "bracketed_missing_scan";
          result.evidence[Json::ArrayIndex(j)]["bracket_sections"].append(Json::UInt64(i - 1));
          result.evidence[Json::ArrayIndex(j)]["bracket_sections"].append(Json::UInt64(last));
        }
    }
    i = last;
  }
  result.section_accepted.resize(n);
  for (size_t i = 0; i < n; ++i)
    result.section_accepted[i] =
        std::isfinite(result.widths[i][0]) && std::isfinite(result.widths[i][1]) && !veto[i];
  for (int side = 0; side < 2; ++side) {
    std::vector<double> smooth(n);
    for (size_t i = 0; i < n; ++i) {
      std::vector<double> w;
      for (int k = -2; k <= 2; ++k) {
        auto j = size_t(std::max<long>(0, std::min<long>(n - 1, long(i) + k)));
        w.push_back(std::isfinite(result.widths[j][side]) ? result.widths[j][side] : 0);
      }
      smooth[i] = quantile(w, .5);
    }
    for (size_t i = 0; i < n; ++i)
      if (result.section_accepted[i]) {
        bool all = true;
        for (size_t j = i > 2 ? i - 2 : 0; j < std::min(n, i + 3); ++j)
          all = all && result.section_accepted[j];
        if (all)
          result.widths[i][side] = side == 0 ? std::max(result.widths[i][side], smooth[i])
                                             : std::min(result.widths[i][side], smooth[i]);
      }
  }
  for (size_t i = 0; i + 1 < n; ++i) {
    bool accepted = result.section_accepted[i] && result.section_accepted[i + 1];
    for (size_t j = 0; j < lengths.size(); ++j)
      if (lengths[j] > p.maximum_source_step && arc[i] < source_arc[j + 1] &&
          arc[i + 1] > source_arc[j])
        accepted = false;
    result.strip_accepted.push_back(accepted);
    if (!accepted) continue;
    Point edges[4];
    for (int station = 0; station < 2; ++station)
      for (int side = 0; side < 2; ++side) {
        size_t k = i + station;
        auto q = result.centres[k];
        for (int axis = 0; axis < 2; ++axis)
          q[axis] += result.widths[k][side] * result.lateral_axes[k][axis];
        q[2] += result.widths[k][side] * result.lateral_grades[k];
        edges[2 * station + side] = q;
      }
    result.triangles.push_back({edges[0], edges[1], edges[3]});
    result.triangles.push_back({edges[0], edges[3], edges[2]});
  }
  return result;
}
LoftResult fitTrajectoryRegion(const Cloud& raw,const Cloud& normals,const Cloud& original,const LoftParameters& p){
  return fitTrajectoryRegionPrepared(raw,normals,original,p,nullptr);
}
}  // namespace tgs
