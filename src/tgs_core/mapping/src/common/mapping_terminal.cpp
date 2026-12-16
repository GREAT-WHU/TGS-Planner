#include "mapping_internal.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <functional>

namespace tgs {
Cloud terminalSourceSlice(const Cloud& path, bool end) {
  Cloud ordered = path;
  if (end) std::reverse(ordered.begin(), ordered.end());
  if (ordered.size() < 2) return {};
  size_t count = 1;
  while (count < ordered.size()) {
    if (std::hypot(ordered[count][0] - ordered[0][0], ordered[count][1] - ordered[0][1]) >= .30)
      break;
    if (count > 1) {
      Eigen::MatrixXd centred(count + 1, 2);
      for (size_t i = 0; i <= count; ++i) centred.row(i) << ordered[i][0], ordered[i][1];
      centred.rowwise() -= centred.colwise().mean().eval();
      Eigen::JacobiSVD<Eigen::MatrixXd> svd(centred, Eigen::ComputeThinV);
      auto projection = (centred * svd.matrixV().col(0)).eval();
      if (projection.maxCoeff() - projection.minCoeff() >= .30) break;
    }
    ++count;
  }
  if (count < 2) return {};
  ordered.resize(count);
  if (end) std::reverse(ordered.begin(), ordered.end());
  return ordered;
}

Json::Value restoreTerminalPlatforms(
    const Cloud& ground_path, size_t segment_count, std::vector<MappingRegion>& regions,
    const MappingParameters& config,
    const std::function<bool(const Cloud&, const Point&, MappingRegion&)>& fit) {
  if (ground_path.size() < 2 || !segment_count)
    throw std::invalid_argument("Terminal restoration needs original source intervals");
  for (auto& r : regions) {
    r.report["source_parent_segment_id"] = r.id;
    r.report["source_chart_role"] = "original_terrain_interval";
    r.report["source_path_xyz"] = Json::Value(Json::arrayValue);
    for (auto p : r.source) r.report["source_path_xyz"].append(pointJson(p));
  }
  std::vector<MappingRegion> additions;
  bool prefix = false, suffix = false;
  if (!regions.empty())
    for (bool end : {false, true}) {
      const auto& base = end ? regions.back() : regions.front();
      int parent = end ? int(segment_count) - 1 : 0;
      if (base.id != parent || std::hypot(base.plane[0], base.plane[1]) < config.slope_threshold)
        continue;
      auto source = terminalSourceSlice(ground_path, end);
      if (source.empty()) continue;
      auto anchor = end ? ground_path.back() : ground_path.front();
      MappingRegion candidate;
      if (!fit(source, anchor, candidate) || !candidate.report["stationary_platform"].asBool() ||
          !candidate.footprint.buffer(1e-8).covers(Geometry::point(anchor)))
        continue;
      auto ordered = source;
      if (end) std::reverse(ordered.begin(), ordered.end());
      size_t count = 0;
      double band =
          candidate.report["terminal_platform_evidence"]["same_height_support_band_m"].asDouble();
      for (auto p : ordered) {
        if (std::abs(p[2] - planeHeight(candidate.plane, p)) > band ||
            !candidate.footprint.buffer(1e-8).covers(Geometry::point(p)))
          break;
        ++count;
      }
      if (count < 2) continue;
      ordered.resize(count);
      if (end) std::reverse(ordered.begin(), ordered.end());
      if (count != source.size() && !fit(ordered, anchor, candidate)) continue;
      candidate.source = ordered;
      auto& report = candidate.report;
      report["source_samples"] = Json::UInt64(count);
      report["source_parent_segment_id"] = parent;
      report["source_path_xyz"] = Json::Value(Json::arrayValue);
      for (auto p : ordered) report["source_path_xyz"].append(pointJson(p));
      report["source_chart_role"] = end ? "measured_terminal_suffix" : "measured_terminal_prefix";
      report["original_source_row_range"] = Json::Value(Json::arrayValue);
      report["original_source_row_range"].append(
          Json::UInt64(end ? ground_path.size() - count : 0));
      report["original_source_row_range"].append(
          Json::UInt64(end ? ground_path.size() - 1 : count - 1));
      report["terminal_original_region_slope"] = std::hypot(base.plane[0], base.plane[1]);
      if (end)
        suffix = true;
      else
        prefix = true;
      additions.push_back(std::move(candidate));
    }
  if (prefix) regions.insert(regions.begin(), std::move(additions.front()));
  if (suffix) regions.push_back(std::move(additions.back()));
  for (size_t i = 0; i < regions.size(); ++i) {
    regions[i].id = i;
    regions[i].report["id"] = int(i);
  }
  Json::Value report;
  report["discovered"] = int(prefix) + int(suffix);
  report["prefix"] = prefix;
  report["suffix"] = suffix;
  report["actual_original_source_only"] = true;
  report["fitted_input_scope_unchanged"] = true;
  report["external_evaluation_used"] = false;
  return report;
}
}  // namespace tgs
