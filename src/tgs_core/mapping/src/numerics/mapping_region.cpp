#include "mapping_internal.hpp"
#include "prepared_observations.hpp"
#include <cstdlib>
#include <memory>
#include "tgs/trajectory_loft.hpp"
#include "spatial.hpp"
#include "upstream_config.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
namespace tgs {
namespace {
double median(std::vector<double> v) {
  if (v.empty()) return NAN;
  std::sort(v.begin(), v.end());
  return .5 * (v[v.size() / 2] + v[(v.size() - 1) / 2]);
}
Point crossGrade(const Cloud& points, Point centre, Point axis, double grade, double intercept) {
  std::map<std::array<double, 2>, Point> unique;
  for (auto p : points)
    unique.emplace(std::array<double, 2>{std::floor(p[0] / .06), std::floor(p[1] / .06)}, p);
  std::vector<double> across, remaining;
  double numerator = 0, denominator = 0;
  for (auto kv : unique) {
    auto p = kv.second;
    double x = p[0] - centre[0], y = p[1] - centre[1], u = -axis[1] * x + axis[0] * y,
           z = p[2] - grade * (axis[0] * x + axis[1] * y) - intercept;
    across.push_back(u);
    remaining.push_back(z);
    numerator += u * z;
    denominator += u * u;
  }
  double g = denominator > 1e-12 ? numerator / denominator : 0;
  auto objective = [&](double g) {
    double sum = 0;
    for (size_t i = 0; i < across.size(); ++i) {
      double r = (across[i] * g - remaining[i]) / .07;
      sum += std::sqrt(1 + r * r) - 1;
    }
    return sum;
  };
  for (int iteration = 0; iteration < 100; ++iteration) {
    double derivative = 0, hessian = 0;
    for (size_t i = 0; i < across.size(); ++i) {
      double residual = across[i] * g - remaining[i],
             weight = 1 / std::sqrt(1 + std::pow(residual / .07, 2));
      derivative += across[i] * residual * weight;
      hessian += across[i] * across[i] * weight * weight * weight;
    }
    if (std::abs(derivative) < 1e-10 || hessian < 1e-20) break;
    double step = -derivative / hessian, fraction = 1, before = objective(g);
    while (fraction > 1e-10 && objective(g + fraction * step) > before) fraction *= .5;
    g += fraction * step;
    if (std::abs(fraction * step) < 1e-12) break;
  }
  Point plane{grade * axis[0] - g * axis[1], grade * axis[1] + g * axis[0], 0};
  plane[2] = intercept - centre[0] * plane[0] - centre[1] * plane[1];
  return plane;
}
}  // namespace
bool fitTerrainRegionPrepared(const Cloud& raw, const Cloud& normals, const Cloud& segment, int identifier,
                      const MappingParameters& config, MappingRegion& region,
                      MappingEvidence* diagnostics, const Point* stationary_anchor,
                      PreparedObservationContext* prepared) {
  config.validate();
  if (raw.empty() || raw.size() != normals.size() || segment.size() < 2)
    throw std::invalid_argument("Invalid terrain-region inputs");
  if(prepared){
    prepared->requirePair(raw,normals);++prepared->region_calls;
    for(auto p:segment)if(!finite(p))throw std::invalid_argument("Nonfinite terrain-region input");
  }else for (auto cloud : {&raw, &normals, &segment})
    for (auto p : *cloud)
      if (!finite(p)) throw std::invalid_argument("Nonfinite terrain-region input");
  Point centre{0, 0, 0};
  for (auto p : segment) {
    centre[0] += p[0];
    centre[1] += p[1];
  }
  centre[0] /= segment.size();
  centre[1] /= segment.size();
  Point delta{segment.back()[0] - segment.front()[0], segment.back()[1] - segment.front()[1], 0};
  double extent = std::hypot(delta[0], delta[1]);
  if (extent < .30) {
    Eigen::MatrixXd a(segment.size(), 2);
    for (size_t i = 0; i < segment.size(); ++i)
      a.row(i) << segment[i][0] - centre[0], segment[i][1] - centre[1];
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(a, Eigen::ComputeThinV);
    auto v = svd.matrixV().col(0).eval();
    auto along = (a * v).eval();
    extent = along.maxCoeff() - along.minCoeff();
    delta = {v[0] * extent, v[1] * extent, 0};
  }
  const bool stationary = extent < .30;
  Point axis = extent < 1e-12 ? Point{1, 0, 0} : Point{delta[0] / extent, delta[1] / extent, 0};
  Point plane;
  Cloud full, seed;
  std::vector<uint8_t> slab(raw.size()), support(raw.size());
  double source_error = 0;
  bool constrained = false;
  Json::Value platform;
  if (stationary) {
    Point anchor{centre[0], centre[1], 0};
    for (auto q : segment) anchor[2] += q[2] / segment.size();
    if (stationary_anchor) {
      if (!finite(*stationary_anchor)) throw std::invalid_argument("Nonfinite stationary anchor");
      anchor = *stationary_anchor;
    }
    const double flat = 1 / std::sqrt(1 + config.slope_threshold * config.slope_threshold);
    const double band = std::min(.07, config.support_height_band);
    std::vector<size_t> candidates;
    for (size_t i = 0; i < raw.size(); ++i)
      if (std::hypot(raw[i][0] - anchor[0], raw[i][1] - anchor[1]) <= config.source_fit_radius &&
          std::abs(normals[i][2]) >= flat &&
          std::abs(raw[i][2] - anchor[2]) <= config.seed_height_band)
        candidates.push_back(i);
    std::stable_sort(candidates.begin(), candidates.end(),
                     [&](size_t a, size_t b) { return raw[a][2] < raw[b][2]; });
    Cloud chosen;
    double best_error = INFINITY;
    for (size_t begin = 0; begin < candidates.size();) {
      size_t end = begin + 1;
      while (end < candidates.size() &&
             raw[candidates[end]][2] - raw[candidates[end - 1]][2] <= .07)
        ++end;
      if (end - begin >= config.minimum_support_points) {
        Cloud group;
        std::set<std::array<double, 2>> cells;
        Point average{0, 0, 0};
        std::vector<double> z;
        for (size_t k = begin; k < end; ++k) {
          auto q = raw[candidates[k]];
          group.push_back(q);
          z.push_back(q[2]);
          cells.insert({std::floor(q[0] / .06), std::floor(q[1] / .06)});
          for (int d = 0; d < 2; ++d) average[d] += q[d] / (end - begin);
        }
        Eigen::MatrixXd centred(group.size(), 2);
        for (size_t i = 0; i < group.size(); ++i)
          centred.row(i) << group[i][0] - average[0], group[i][1] - average[1];
        Eigen::JacobiSVD<Eigen::MatrixXd> svd(centred);
        auto singular = svd.singularValues();
        bool rank2 = singular[1] > singular[0] * std::max<size_t>(group.size(), 2) *
                                       std::numeric_limits<double>::epsilon();
        double error = std::abs(median(z) - anchor[2]);
        if (cells.size() >= 3 && rank2 &&
            (error < best_error || (error == best_error && group.size() > chosen.size()))) {
          chosen = std::move(group);
          best_error = error;
        }
      }
      begin = end;
    }
    if (chosen.empty()) return false;
    plane = fitObservedPlane(chosen);
    if (std::hypot(plane[0], plane[1]) >= config.slope_threshold) return false;
    double anchor_error = std::abs(anchor[2] - planeHeight(plane, anchor));
    if (anchor_error > band) return false;
    for (size_t i = 0; i < raw.size(); ++i) {
      slab[i] = true;
      support[i] = std::abs(normals[i][2]) >= flat &&
                   std::abs(raw[i][2] - planeHeight(plane, raw[i])) <= band;
      if (support[i]) {
        full.push_back(raw[i]);
        if (std::hypot(raw[i][0] - anchor[0], raw[i][1] - anchor[1]) <= config.source_fit_radius)
          seed.push_back(raw[i]);
      }
    }
    if (seed.size() < config.minimum_support_points) return false;
    std::vector<double> errors;
    for (auto q : segment) errors.push_back(std::abs(q[2] - planeHeight(plane, q)));
    source_error = median(errors);
    platform["method"] = "observed_stationary_terminal_platform";
    platform["actual_source_samples"] = Json::UInt64(segment.size());
    platform["source_XYZ_unchanged"] = true;
    platform["anchor_XYZ_m"] = pointJson(anchor);
    platform["local_observed_points"] = Json::UInt64(seed.size());
    platform["local_fit_radius_m"] = config.source_fit_radius;
    platform["flat_normal_min_abs_z"] = flat;
    platform["same_height_support_band_m"] = band;
    platform["anchor_height_error_m"] = anchor_error;
    platform["plane_from_local_observations"] = true;
    for (auto key :
         {"source_grade_refit_allowed", "fixed_lateral_extent", "full_collision_RAW_used_for_fit",
          "external_plane_or_collision_feedback_used"})
      platform[key] = false;
  } else {
    Eigen::MatrixXd a(segment.size(), 2);
    Eigen::VectorXd z(segment.size());
    double low = INFINITY, high = -INFINITY;
    for (size_t i = 0; i < segment.size(); ++i) {
      double s = (segment[i][0] - centre[0]) * axis[0] + (segment[i][1] - centre[1]) * axis[1];
      low = std::min(low, s);
      high = std::max(high, s);
      a.row(i) << s, 1.;
      z[i] = segment[i][2];
    }
    auto longitudinal = a.colPivHouseholderQr().solve(z).eval();
    low -= config.longitudinal_margin;
    high += config.longitudinal_margin;
    XYIndex source_index(segment);
    const bool indexed=upstreamIndexEnabled();
    std::vector<uint8_t> near(raw.size(),2);
    auto is_near=[&](size_t i) {
      if(near[i]==2) {
        const auto p=raw[i];
        const auto q=segment[indexed?source_index.nearestOne(p):source_index.nearest(p,1)[0]];
        near[i]=std::hypot(p[0]-q[0],p[1]-q[1])<=config.source_fit_radius;
      }
      return near[i]!=0;
    };
    Cloud anchored;
    for (size_t i = 0; i < raw.size(); ++i) {
      auto p = raw[i];
      double along = (p[0] - centre[0]) * axis[0] + (p[1] - centre[1]) * axis[1];
      slab[i] = along >= low && along <= high;
      if(!indexed)is_near(i);
      if (slab[i] &&
          std::abs(p[2] - longitudinal[0] * along - longitudinal[1]) <= config.seed_height_band &&
          std::abs(normals[i][2]) >= .55) {
        seed.push_back(p);
        if (is_near(i)) anchored.push_back(p);
      }
    }
    if (seed.size() < config.minimum_support_points) return false;
    bool local = std::abs(longitudinal[0]) >= config.slope_threshold &&
                 anchored.size() >= config.minimum_support_points;
    plane = fitObservedPlane(local ? anchored : seed);
    const char* reuse_setting=std::getenv("TGS_REUSE_REGION_SELECTION");
    const bool reuse_selection=!reuse_setting || std::string(reuse_setting)!="0";
    std::vector<size_t> selected_support;
    auto collect = [&](bool local_only) {
      if(reuse_selection&&!local_only)selected_support.clear();
      Cloud points;
      for (size_t i = 0; i < raw.size(); ++i) {
        support[i] =
            slab[i] &&
            std::abs(raw[i][2] - planeHeight(plane, raw[i])) <= config.support_height_band &&
            std::abs(normals[i][2]) >= .55;
        if(reuse_selection&&!local_only&&support[i])selected_support.push_back(i);
        if (support[i] && (!local_only || is_near(i))) points.push_back(raw[i]);
      }
      return points;
    };
    full = collect(false);
    if (full.size() < config.minimum_support_points) return false;
    Cloud refinement;
    if(!reuse_selection)refinement=collect(local);
    else {
      if(local){for(auto row:selected_support)if(is_near(row))refinement.push_back(raw[row]);}
      else refinement=full;
      if(prepared){++prepared->reused_collect_calls;prepared->reused_collect_rows+=selected_support.size();}
    }
    if (refinement.size() >= config.minimum_support_points) plane = fitObservedPlane(refinement);
    std::vector<double> errors;
    for (auto p : segment) errors.push_back(std::abs(p[2] - planeHeight(plane, p)));
    source_error = median(errors);
    constrained = std::abs(longitudinal[0]) < config.slope_threshold && source_error > .07;
    if (constrained)
      plane = crossGrade(anchored.size() >= config.minimum_support_points ? anchored : seed, centre,
                         axis, longitudinal[0], longitudinal[1]);
    full = collect(false);
    if (full.size() < config.minimum_support_points) return false;
  }
  const double resolution = config.grid_resolution;
  Point minimum = full.front(), maximum = full.front();
  for (auto p : full)
    for (int k = 0; k < 2; ++k) {
      minimum[k] = std::min(minimum[k], p[k]);
      maximum[k] = std::max(maximum[k], p[k]);
    }
  const Point origin{std::floor(minimum[0] / resolution) * resolution - resolution * 8,
                     std::floor(minimum[1] / resolution) * resolution - resolution * 8, 0};
  auto dimension = [&](int axis) {
    const double count = std::floor((maximum[axis] - origin[axis]) / resolution) + 10;
    if (!std::isfinite(count) || count < 1 ||
        static_cast<long double>(count) > std::numeric_limits<long>::max())
      throw std::overflow_error("Region grid dimension exceeds addressable storage");
    return static_cast<size_t>(count);
  };
  const size_t width = dimension(0), height = dimension(1);
  const size_t maximum_cells = std::min(std::vector<double>().max_size(),
                                         std::vector<int>().max_size());
  if (width > maximum_cells / height)
    throw std::overflow_error("Region grid exceeds addressable storage");
  MappingMask observed(width, height), obstacle(width, height), structural(width, height),
      source(width, height), lower(width, height), aligned(width, height);
  size_t cells = width * height;
  std::vector<int> obstacle_count(cells), vertical_count(cells);
  std::vector<double> lowest(cells, INFINITY), highest(cells, -INFINITY), alignments;
  auto cell = [&](Point p) -> long {
    const double x = std::floor((p[0] - origin[0]) / resolution),
                 y = std::floor((p[1] - origin[1]) / resolution);
    if (!(x >= 0 && y >= 0 && x < width && y < height)) return -1;
    return static_cast<long>(static_cast<size_t>(y) * width + static_cast<size_t>(x));
  };
  double plane_length = std::sqrt(1 + plane[0] * plane[0] + plane[1] * plane[1]),
         required = 1 / std::sqrt(1 + config.slope_threshold * config.slope_threshold);
  std::vector<size_t> support_rows;
  for (size_t i = 0; i < raw.size(); ++i) {
    long k = cell(raw[i]);
    if (k < 0) continue;
    double residual = raw[i][2] - planeHeight(plane, raw[i]);
    if (support[i]) {
      observed.cells[k] = true;
      support_rows.push_back(i);
      auto n = normals[i];
      double len = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      if (len <= 1e-12) throw std::invalid_argument("Zero measured support normal");
      double alignment = std::abs(-plane[0] * n[0] - plane[1] * n[1] + n[2]) / (plane_length * len);
      alignments.push_back(alignment);
      if (alignment >= required) aligned.cells[k] = true;
    }
    if (!slab[i]) continue;
    if (residual > .24 && residual < .43 && obstacle_count[k] < 3) ++obstacle_count[k];
    if (residual > .24 && std::abs(normals[i][2]) < .35) {
      if (vertical_count[k] < 3) ++vertical_count[k];
      lowest[k] = std::min(lowest[k], residual);
      highest[k] = std::max(highest[k], residual);
    }
    if (residual < -.40 && residual > -.85 && std::abs(normals[i][2]) >= .55) lower.cells[k] = true;
  }
  for (size_t i = 0; i < cells; ++i) {
    obstacle.cells[i] = obstacle_count[i] >= 3;
    structural.cells[i] = vertical_count[i] >= 3 && highest[i] - lowest[i] >= .40;
  }
  auto expanded = observed.dilated(std::max(1, int(config.support_dilation / resolution)));
  auto closed =
      stationary ? expanded
                 : expanded.closed(int(std::ceil(config.maximum_missing_span / (2 * resolution))));
  auto mask = closed;
  for (size_t i = 1; i < segment.size(); ++i) {
    auto a = segment[i - 1], b = segment[i];
    size_t steps =
        std::max<size_t>(1, std::ceil(std::hypot(a[0] - b[0], a[1] - b[1]) / (resolution / 2)));
    for (size_t j = 0; j <= steps; ++j) {
      long k = cell(interpolate3(a, b, double(j) / steps));
      if (k >= 0) source.cells[k] = true;
    }
  }
  source = source.dilated();
  auto gains = closed - expanded;
  MaskComponents gaps(gains);
  std::set<int> authorized;
  for (size_t i = 0; i < cells; ++i)
    if (source.cells[i] && gains.cells[i]) authorized.insert(gaps.labels[i]);
  MappingMask unsupported(width, height);
  for (size_t i = 0; i < cells; ++i)
    unsupported.cells[i] = gains.cells[i] && !authorized.count(gaps.labels[i]);
  mask = mask - unsupported;
  auto boundary = structural.dilated() - observed - source;
  auto lower_expanded = lower.dilated();
  MaskComponents lower_components(lower_expanded);
  MappingMask drop(width, height);
  size_t coexistence = 0;
  for (size_t key = 1; key < lower_components.members.size(); ++key) {
    size_t overlap = 0, total = 0;
    for (auto i : lower_components.members[key])
      if (lower.cells[i]) {
        ++total;
        overlap += observed.cells[i];
      }
    if (double(overlap) / std::max<size_t>(1, total) > .25)
      ++coexistence;
    else
      for (auto i : lower_components.members[key]) drop.cells[i] = true;
  }
  Json::Value gap_report;
  auto holes = authorizeSurfaceGaps(closed, observed, expanded, source, drop, obstacle | boundary,
                                    aligned, resolution, config.maximum_missing_span,
                                    median(alignments) >= required, gap_report);
  unsupported = unsupported - holes;
  mask = mask | holes;
  auto identity = mask - drop;
  MaskComponents components(identity);
  std::set<int> selected_labels;
  for (auto p : segment) {
    long k = cell(p);
    if (k < 0) continue;
    long x = k % width, y = k / width;
    for (long dy = -1; dy <= 1; ++dy)
      for (long dx = -1; dx <= 1; ++dx)
        if (identity.at(x + dx, y + dy))
          selected_labels.insert(components.labels[(y + dy) * width + x + dx]);
  }
  auto curve = Geometry::line(segment);
  if (selected_labels.empty())
    for (size_t key = 1; key < components.members.size(); ++key) {
      MappingMask part(width, height);
      for (auto i : components.members[key]) part.cells[i] = true;
      if (part.polygon(origin, resolution).distance(curve) <= config.source_fit_radius)
        selected_labels.insert(key);
    }
  mask = mask - (obstacle - observed) - drop - boundary;
  MappingMask selected(width, height);
  for (size_t i = 0; i < cells; ++i)
    selected.cells[i] = mask.cells[i] && selected_labels.count(components.labels[i]);
  region.id = identifier;
  region.source = segment;
  region.plane = plane;
  region.footprint = selected.polygon(origin, resolution);
  region.candidate = mask.polygon(origin, resolution);
  auto& report = region.report;
  report["id"] = identifier;
  report["grid_resolution_m"] = resolution;
  report["grid_width"] = Json::UInt64(width);
  report["grid_height"] = Json::UInt64(height);
  report["grid_cells"] = Json::UInt64(cells);
  report["requested_grid_resolution_preserved"] = true;
  report["stationary_platform"] = stationary;
  report["terminal_platform_evidence"] = platform;
  report["fitted_plane"] = pointJson(plane);
  report["source_grade_constraint_applied"] = constrained;
  report["median_source_height_error_before_m"] = source_error;
  report["support_points"] = Json::UInt64(full.size());
  std::vector<double> fit_errors;
  for (auto p : full) fit_errors.push_back(std::abs(p[2] - planeHeight(plane, p)));
  std::sort(fit_errors.begin(), fit_errors.end());
  double rank = .95 * (fit_errors.size() - 1);
  size_t lower_rank = rank;
  report["p95_fit_residual_m"] =
      fit_errors[lower_rank] +
      (rank - lower_rank) *
          (fit_errors[std::min(lower_rank + 1, fit_errors.size() - 1)] - fit_errors[lower_rank]);
  report["measured_support_cells"] = Json::UInt64(observed.count());
  report["output_cells"] = Json::UInt64(selected.count());
  report["source_authorized_closing_components"] = Json::UInt64(authorized.size());
  report["coexisting_lower_components"] = Json::UInt64(coexistence);
  report["small_hole_completion"] = gap_report;
  report["source_missing_length_before_sections_m"] =
      curve.difference(region.footprint.buffer(resolution / 2)).length();
  report["measured_section_completion_pending"] = false;
  auto& sections = report["measured_section_completion"];
  sections["executed"] = false;
  Geometry completion;
  if (!stationary && report["source_missing_length_before_sections_m"].asDouble() > resolution) {
    LoftParameters parameters;
    parameters.spacing = resolution;
    parameters.ground_tolerance = config.support_height_band;
    parameters.missing_section_limit = config.maximum_missing_span;
    auto loft = fitTrajectoryRegionPrepared(raw, normals, segment, parameters, prepared);
    std::vector<Geometry> pieces;
    for (auto triangle : loft.triangles) {
      auto domain = Geometry::polygon({triangle[0], triangle[1], triangle[2]});
      if (domain.area() < 1e-10) continue;
      Eigen::Matrix3d matrix;
      Eigen::Vector3d heights;
      for (int i = 0; i < 3; ++i) {
        matrix.row(i) << triangle[i][0], triangle[i][1], 1.;
        heights[i] = triangle[i][2];
      }
      Eigen::Vector3d fitted = matrix.partialPivLu().solve(heights);
      auto clipped = domain.heightCompatible(plane, {fitted[0], fitted[1], fitted[2]},
                                             config.support_height_band);
      if (!clipped.empty()) pieces.push_back(clipped);
    }
    auto blocked =
        ((obstacle - observed) | drop | boundary | unsupported).polygon(origin, resolution);
    if (!pieces.empty()) completion = Geometry::unite(pieces, 1e-8).difference(blocked);
    region.footprint = Geometry::unite({region.footprint, completion});
    region.candidate = Geometry::unite({region.candidate, completion});
    sections["executed"] = true;
    sections["sections"] = Json::UInt64(loft.centres.size());
    sections["accepted_sections"] =
        Json::UInt64(std::count(loft.section_accepted.begin(), loft.section_accepted.end(), true));
    size_t walls = 0, interpolated = 0;
    for (const auto& entry : loft.evidence) {
      walls += entry["kind"].asString() == "two_measured_sides";
      interpolated += entry["kind"].asString() == "bracketed_missing_scan";
    }
    sections["two_measured_sides"] = Json::UInt64(walls);
    sections["interpolated_sections"] = Json::UInt64(interpolated);
    sections["fixed_trajectory_width"] = false;
    sections["RAW_removed"] = 0;
  }
  report["measured_section_area_m2"] = completion.area();
  report["footprint_wkt"] = region.footprint.wkt();
  report["area_m2"] = region.footprint.area();
  if (diagnostics) {
    diagnostics->finite_output = region.footprint;
    diagnostics->origin = origin;
    diagnostics->resolution = resolution;
    diagnostics->support_rows = std::move(support_rows);
    diagnostics->observed = observed;
    diagnostics->expanded = expanded;
    diagnostics->closed = closed;
    diagnostics->obstacle = obstacle;
    diagnostics->structural = structural;
    diagnostics->source = source;
    diagnostics->lower = lower;
    diagnostics->drop = drop;
    diagnostics->unsupported_boundary = boundary;
    diagnostics->unsupported_closing = unsupported;
    diagnostics->small_holes = holes;
    diagnostics->identity = identity;
    diagnostics->surviving = mask;
    diagnostics->selected = selected;
  }
  return true;
}
bool fitTerrainRegion(const Cloud& raw,const Cloud& normals,const Cloud& segment,int identifier,
    const MappingParameters& config,MappingRegion& region,MappingEvidence* diagnostics,const Point* anchor){
  return fitTerrainRegionPrepared(raw,normals,segment,identifier,config,region,diagnostics,anchor,nullptr);
}
}  // namespace tgs
