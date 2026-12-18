#pragma once
#include "surface_types.hpp"
#include <json/json.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace unified_surface {
namespace config_io {

inline std::string Trim(const std::string& s) {
  size_t a = 0;
  while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  size_t b = s.size();
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

inline std::string StripComment(const std::string& line) {
  bool in_single = false, in_double = false;
  for (size_t i = 0; i < line.size(); ++i) {
    char c = line[i];
    if (c == '\'' && !in_double) in_single = !in_single;
    else if (c == '"' && !in_single) in_double = !in_double;
    else if (c == '#' && !in_single && !in_double) return line.substr(0, i);
  }
  return line;
}

inline bool ParseBool(const std::string& raw, const std::string& key) {
  std::string s = Trim(raw);
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return char(std::tolower(c)); });
  if (s == "true" || s == "1" || s == "yes" || s == "on") return true;
  if (s == "false" || s == "0" || s == "no" || s == "off") return false;
  throw std::invalid_argument("Invalid boolean for config key '" + key + "': " + raw);
}

inline double ParseDouble(const std::string& raw, const std::string& key) {
  std::string s = Trim(raw);
  size_t used = 0;
  double v = std::stod(s, &used);
  if (used != s.size() || !std::isfinite(v))
    throw std::invalid_argument("Invalid number for config key '" + key + "': " + raw);
  return v;
}

inline int ParseInt(const std::string& raw, const std::string& key) {
  double v = ParseDouble(raw, key);
  if (v != std::floor(v) || v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max())
    throw std::invalid_argument("Expected integer for config key '" + key + "': " + raw);
  return static_cast<int>(v);
}

inline void ApplyKeyValue(Config& cfg, const std::string& key, const std::string& val) {
  if (key == "resolution") cfg.resolution = ParseDouble(val, key);
  else if (key == "vertical_bin") cfg.vertical_bin = ParseDouble(val, key);
  else if (key == "sensor_height" || key == "sensor_height_m") cfg.sensor_height = ParseDouble(val, key);
  else if (key == "robot_half_width") cfg.robot_half_width = ParseDouble(val, key);
  else if (key == "support_band") cfg.support_band = ParseDouble(val, key);
  else if (key == "normal_radius") cfg.normal_radius = ParseDouble(val, key);
  else if (key == "fit_radius") cfg.fit_radius = ParseDouble(val, key);
  else if (key == "max_step" || key == "max_step_m") cfg.max_step = ParseDouble(val, key);
  else if (key == "smooth_limit") cfg.smooth_limit = ParseDouble(val, key);
  else if (key == "corner_spread") cfg.corner_spread = ParseDouble(val, key);
  else if (key == "plane_borrow_radius") cfg.plane_borrow_radius = ParseDouble(val, key);
  else if (key == "plane_borrow_residual") cfg.plane_borrow_residual = ParseDouble(val, key);
  else if (key == "obstacle_min" || key == "body_bottom") cfg.obstacle_min = ParseDouble(val, key);
  else if (key == "obstacle_max" || key == "body_top") cfg.obstacle_max = ParseDouble(val, key);
  else if (key == "body_return_radius") cfg.body_return_radius = ParseDouble(val, key);
  else if (key == "body_return_margin") cfg.body_return_margin = ParseDouble(val, key);
  else if (key == "terrain_tolerance") cfg.terrain_tolerance = ParseDouble(val, key);
  else if (key == "refine_obstacle_edges") cfg.refine_obstacle_edges = ParseBool(val, key);
  else if (key == "obstacle_edge_subdivision_depth") cfg.obstacle_edge_subdivision_depth = ParseInt(val, key);
  else if (key == "obstacle_edge_margin" || key == "obstacle_edge_margin_m") cfg.obstacle_edge_margin = ParseDouble(val, key);
  else if (key == "allow_flat_quad_merge") cfg.allow_flat_quad_merge = ParseBool(val, key);
  else if (key == "max_gap_span") cfg.max_gap_span = ParseDouble(val, key);
  else if (key == "executed_anchor_radius") cfg.executed_anchor_radius = ParseDouble(val, key);
  else if (key == "obstacle_projection_radius") cfg.obstacle_projection_radius = ParseDouble(val, key);
  else if (key == "trajectory_max_segment") cfg.trajectory_max_segment = ParseDouble(val, key);
  else if (key == "mesh_height_error") cfg.mesh_height_error = ParseDouble(val, key);
  else if (key == "enable_dp_ground_prior") cfg.enable_dp_ground_prior = ParseBool(val, key);
  else if (key == "adapt_sensor_height_prior") cfg.adapt_sensor_height_prior = ParseBool(val, key);
  else if (key == "ground_min_clearance") cfg.ground_min_clearance = ParseDouble(val, key);
  else if (key == "ground_max_clearance") cfg.ground_max_clearance = ParseDouble(val, key);
  else if (key == "ground_plane_radius") cfg.ground_plane_radius = ParseDouble(val, key);
  else if (key == "ground_plane_max_residual") cfg.ground_plane_max_residual = ParseDouble(val, key);
  else if (key == "ground_surface_slope_max") cfg.ground_surface_slope_max = ParseDouble(val, key);
  else if (key == "ground_dp_max_gap_distance") cfg.ground_dp_max_gap_distance = ParseDouble(val, key);
  else if (key == "ground_dp_max_step_xy") cfg.ground_dp_max_step_xy = ParseDouble(val, key);
  else if (key == "ground_dp_max_grade") cfg.ground_dp_max_grade = ParseDouble(val, key);
  else if (key == "walk_minimum_width") cfg.walk_minimum_width = ParseDouble(val, key);
  else if (key == "walk_padding") cfg.walk_padding = ParseDouble(val, key);
  else if (key == "walk_height_correction") cfg.walk_height_correction = ParseDouble(val, key);
  else if (key == "walk_max_source_step") cfg.walk_max_source_step = ParseDouble(val, key);
  else if (key == "walk_max_source_grade") cfg.walk_max_source_grade = ParseDouble(val, key);
  else if (key == "walk_max_source_height_step") cfg.walk_max_source_height_step = ParseDouble(val, key);
  else if (key == "walk_lateral_search") cfg.walk_lateral_search = ParseDouble(val, key);
  else if (key == "walk_observation_window") cfg.walk_observation_window = ParseDouble(val, key);
  else if (key == "walk_lateral_gap") cfg.walk_lateral_gap = ParseDouble(val, key);
  else if (key == "walk_enable_stair_bridge") cfg.walk_enable_stair_bridge = ParseBool(val, key);
  else if (key == "walk_stair_window_max_grade") cfg.walk_stair_window_max_grade = ParseDouble(val, key);
  else if (key == "walk_stair_max_single_step_dz") cfg.walk_stair_max_single_step_dz = ParseDouble(val, key);
  else if (key == "min_layer_separation") cfg.min_layer_separation = ParseDouble(val, key);
  else if (key == "max_cell_slope") cfg.max_cell_slope = ParseDouble(val, key);
  else if (key == "clip_partial_domains") cfg.clip_partial_domains = ParseBool(val, key);
  else if (key == "min_partial_support_ratio") cfg.min_partial_support_ratio = ParseDouble(val, key);
  else if (key == "fill_enclosed_holes") cfg.fill_enclosed_holes = ParseBool(val, key);
  else if (key == "prune_disconnected_components") cfg.prune_disconnected_components = ParseBool(val, key);
  else if (key == "min_component_cells") cfg.min_component_cells = ParseInt(val, key);
  else if (key == "surface_smooth_passes") cfg.surface_smooth_passes = ParseInt(val, key);
  else if (key == "surface_smooth_max_shift") cfg.surface_smooth_max_shift = ParseDouble(val, key);
  else if (key == "filter_extra_stair_returns") cfg.filter_extra_stair_returns = ParseBool(val, key);
  else if (key == "walk_stair_max_span") cfg.walk_stair_max_span = ParseDouble(val, key);
  else if (key == "walk_stair_max_shift") cfg.walk_stair_max_shift = ParseDouble(val, key);
  else if (key == "walk_stair_min_flank_rise") cfg.walk_stair_min_flank_rise = ParseDouble(val, key);
  else if (key == "walk_stair_witness_width") cfg.walk_stair_witness_width = ParseDouble(val, key);
  else if (key == "walk_stair_witness_dz") cfg.walk_stair_witness_dz = ParseDouble(val, key);
  else if (key == "walk_stair_min_normal_z") cfg.walk_stair_min_normal_z = ParseDouble(val, key);
  else if (key == "walk_stair_min_samples") cfg.walk_stair_min_samples = ParseInt(val, key);
  else if (key == "walk_stair_min_lateral") cfg.walk_stair_min_lateral = ParseDouble(val, key);
  else if (key == "structure_xy_bin") cfg.structure_xy_bin = ParseDouble(val, key);
  else if (key == "structure_z_bin") cfg.structure_z_bin = ParseDouble(val, key);
  else if (key == "structure_min_bins") cfg.structure_min_bins = ParseInt(val, key);
  else if (key == "structure_min_span") cfg.structure_min_span = ParseDouble(val, key);
  else if (key == "low_cluster_min_height") cfg.low_cluster_min_height = ParseDouble(val, key);
  else if (key == "low_cluster_max_slope") cfg.low_cluster_max_slope = ParseDouble(val, key);
  else if (key == "low_cluster_min_columns") cfg.low_cluster_min_columns = ParseInt(val, key);
  else if (key == "protect_low_clusters") cfg.protect_low_clusters = ParseBool(val, key);
  else if (key == "layer_match_xy") cfg.layer_match_xy = ParseDouble(val, key);
  else if (key == "layer_match_z") cfg.layer_match_z = ParseDouble(val, key);
  else if (key == "layer_traj_weight") cfg.layer_traj_weight = ParseDouble(val, key);
  else if (key == "layer_match_weight") cfg.layer_match_weight = ParseDouble(val, key);
  else if (key == "layer_z_penalty") cfg.layer_z_penalty = ParseDouble(val, key);
  else if (key == "layer_xy_penalty") cfg.layer_xy_penalty = ParseDouble(val, key);
  else if (key == "layer_neighbor_weight") cfg.layer_neighbor_weight = ParseDouble(val, key);
  else if (key == "layer_ground_weight") cfg.layer_ground_weight = ParseDouble(val, key);
  else if (key == "layer_chart_weight") cfg.layer_chart_weight = ParseDouble(val, key);
  else if (key == "layer_raw_weight") cfg.layer_raw_weight = ParseDouble(val, key);
  else if (key == "layer_slope_limit") cfg.layer_slope_limit = ParseDouble(val, key);
  else if (key == "layer_slope_penalty") cfg.layer_slope_penalty = ParseDouble(val, key);
  else if (key == "layer_area_weight") cfg.layer_area_weight = ParseDouble(val, key);
  else if (key == "layer_elevation_penalty") cfg.layer_elevation_penalty = ParseDouble(val, key);
  else if (key == "walk_dense_stair_filter") cfg.walk_dense_stair_filter = ParseBool(val, key);
  else if (key == "walk_dense_stair_window") cfg.walk_dense_stair_window = ParseDouble(val, key);
  else if (key == "walk_dense_stair_max_step") cfg.walk_dense_stair_max_step = ParseDouble(val, key);
  else if (key == "walk_dense_stair_min_rise") cfg.walk_dense_stair_min_rise = ParseDouble(val, key);
  else if (key == "walk_dense_stair_max_error") cfg.walk_dense_stair_max_error = ParseDouble(val, key);
  else if (key == "walk_dense_stair_residual") cfg.walk_dense_stair_residual = ParseDouble(val, key);
  else if (key == "filter_stationary_posture_ends") cfg.filter_stationary_posture_ends = ParseBool(val, key);
  else if (key == "stationary_posture_max_xy") cfg.stationary_posture_max_xy = ParseDouble(val, key);
  else if (key == "stationary_posture_min_dz") cfg.stationary_posture_min_dz = ParseDouble(val, key);
  else if (key == "stationary_posture_max_dz") cfg.stationary_posture_max_dz = ParseDouble(val, key);
  else if (key == "trajectory_keyframe_spacing") cfg.trajectory_keyframe_spacing = ParseDouble(val, key);
  else if (key == "trajectory_smooth_window") cfg.trajectory_smooth_window = ParseInt(val, key);
  else if (key == "threads") cfg.threads = ParseInt(val, key);
  else throw std::invalid_argument("Unknown mapping config key: " + key);
}

inline void ApplyJson(Config& cfg, const Json::Value& root) {
  if (!root.isObject()) throw std::invalid_argument("Mapping config JSON must be an object");
  for (const auto& name : root.getMemberNames()) {
    const auto& node = root[name];
    if (node.isObject()) {
      ApplyJson(cfg, node);
    } else if (node.isBool()) {
      ApplyKeyValue(cfg, name, node.asBool() ? "true" : "false");
    } else if (node.isInt64()) {
      ApplyKeyValue(cfg, name, std::to_string(node.asInt64()));
    } else if (node.isUInt64()) {
      ApplyKeyValue(cfg, name, std::to_string(node.asUInt64()));
    } else if (node.isDouble()) {
      std::ostringstream os;
      os.precision(15);
      os << node.asDouble();
      ApplyKeyValue(cfg, name, os.str());
    } else if (node.isString()) {
      ApplyKeyValue(cfg, name, node.asString());
    }
  }
}

inline void LoadConfigFile(const std::string& path, Config& cfg) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open mapping config file: " + path);
  std::ostringstream buf;
  buf << in.rdbuf();
  const std::string text = buf.str();
  const std::string trimmed = Trim(text);
  if (trimmed.empty()) return;
  if (trimmed.front() == '{') {
    Json::Value root;
    Json::CharReaderBuilder rb;
    std::string errs;
    std::istringstream iss(trimmed);
    if (!Json::parseFromStream(rb, iss, &root, &errs))
      throw std::invalid_argument("Invalid JSON mapping config (" + path + "): " + errs);
    ApplyJson(cfg, root);
    return;
  }
  // Flat or section-indented YAML key: value parser (comments stripped).
  std::istringstream iss(text);
  std::string line;
  int lineno = 0;
  while (std::getline(iss, line)) {
    ++lineno;
    std::string clean = Trim(StripComment(line));
    if (clean.empty() || clean == "---" || clean == "...") continue;
    const auto colon = clean.find(':');
    if (colon == std::string::npos)
      throw std::invalid_argument("Malformed YAML line " + std::to_string(lineno) + " in " + path);
    std::string key = Trim(clean.substr(0, colon));
    std::string val = Trim(clean.substr(colon + 1));
    if (val.empty()) continue;  // YAML section header (e.g. "ground_prior:")
    if (val.size() >= 2 && ((val.front() == '"' && val.back() == '"') ||
                            (val.front() == '\'' && val.back() == '\''))) {
      val = val.substr(1, val.size() - 2);
    }
    ApplyKeyValue(cfg, key, val);
  }
}

inline void ValidateConfig(const Config& cfg) {
  if (!(std::isfinite(cfg.resolution) && cfg.resolution > 0.0 && cfg.resolution <= 1.0))
    throw std::invalid_argument("resolution must be in (0, 1.0]");
  if (!(std::isfinite(cfg.sensor_height) && cfg.sensor_height > 0.0))
    throw std::invalid_argument("sensor_height must be positive");
  if (!(std::isfinite(cfg.max_step) && cfg.max_step > 0.0 && cfg.max_step <= 1.0))
    throw std::invalid_argument("max_step must be in (0, 1.0]");
  if (!(std::isfinite(cfg.smooth_limit) && cfg.smooth_limit > 0.0 && cfg.smooth_limit <= cfg.max_step))
    throw std::invalid_argument("smooth_limit must be in (0, max_step]");
  if (!(std::isfinite(cfg.obstacle_min) && std::isfinite(cfg.obstacle_max) &&
        cfg.obstacle_min > 0.0 && cfg.obstacle_max > cfg.obstacle_min))
    throw std::invalid_argument("obstacle_max must exceed obstacle_min > 0");
  if (!(cfg.walk_stair_max_span > 0 && cfg.walk_stair_max_span <= 1.5 &&
        cfg.walk_stair_max_shift > 0 && cfg.walk_stair_max_shift <= 0.5 &&
        cfg.walk_stair_min_flank_rise > 0 && cfg.walk_stair_witness_width > cfg.walk_stair_min_lateral &&
        cfg.walk_stair_min_lateral > 0 && cfg.walk_stair_witness_width <= 1 &&
        cfg.walk_stair_min_samples >= 2 && cfg.walk_stair_min_samples <= 1000 &&
        cfg.walk_stair_witness_dz >= 0.005 && cfg.walk_stair_witness_dz <= 0.25 &&
        cfg.walk_stair_min_normal_z > 0 && cfg.walk_stair_min_normal_z <= 1 &&
        cfg.walk_stair_window_max_grade > 0 && cfg.walk_stair_max_single_step_dz > 0))
    throw std::invalid_argument("Invalid walk_stair evidence limits");
  if (!(cfg.body_return_radius >= 0 && cfg.body_return_margin >= 0 &&
        cfg.body_return_radius + cfg.body_return_margin <= 2 &&
        cfg.structure_xy_bin >= 0.005 && cfg.structure_xy_bin <= 0.20 &&
        cfg.structure_z_bin >= 0.005 && cfg.structure_z_bin <= 0.20 &&
        cfg.structure_min_bins >= 2 && cfg.structure_min_bins <= 63 && cfg.structure_min_span > 0 &&
        cfg.low_cluster_min_height > 0 && cfg.low_cluster_min_height < cfg.obstacle_min &&
        cfg.low_cluster_max_slope >= 0 && cfg.low_cluster_min_columns > 0 && cfg.low_cluster_min_columns <= 9))
    throw std::invalid_argument("Invalid structured obstacle parameters");
  if (!(cfg.layer_match_xy > 0 && cfg.layer_match_xy <= 5 && cfg.layer_match_z > 0))
    throw std::invalid_argument("Invalid layer match limits");
  for (double w : {cfg.layer_traj_weight, cfg.layer_match_weight, cfg.layer_z_penalty, cfg.layer_xy_penalty, cfg.layer_neighbor_weight, cfg.layer_ground_weight, cfg.layer_chart_weight, cfg.layer_raw_weight, cfg.layer_slope_limit, cfg.layer_slope_penalty, cfg.layer_area_weight, cfg.layer_elevation_penalty})
    if (!(std::isfinite(w) && w >= 0)) throw std::invalid_argument("Invalid layer weight");
  if (!(cfg.walk_dense_stair_window>0 && cfg.walk_dense_stair_window<=2 &&
        cfg.walk_dense_stair_max_step>0 && cfg.walk_dense_stair_max_step<=0.30 &&
        cfg.walk_dense_stair_min_rise>0 && cfg.walk_dense_stair_residual>0 &&
        cfg.walk_dense_stair_max_error>=cfg.walk_dense_stair_residual && cfg.walk_dense_stair_max_error<=0.5))
    throw std::invalid_argument("Invalid dense stair limits");
  if (cfg.threads < 1 || cfg.threads > 64)
    throw std::invalid_argument("threads must be in 1..64");
  if (!(std::isfinite(cfg.min_layer_separation) && cfg.min_layer_separation >= 0.0))
    throw std::invalid_argument("min_layer_separation must be non-negative");
  if (!(std::isfinite(cfg.max_cell_slope) && cfg.max_cell_slope >= 0.0))
    throw std::invalid_argument("max_cell_slope must be non-negative");
  if (!(std::isfinite(cfg.min_partial_support_ratio) && cfg.min_partial_support_ratio >= 0.0 && cfg.min_partial_support_ratio <= 1.0))
    throw std::invalid_argument("min_partial_support_ratio must be in [0, 1]");
  if (cfg.min_component_cells < 0 || cfg.surface_smooth_passes < 0 || cfg.surface_smooth_passes > 20)
    throw std::invalid_argument("Invalid min_component_cells or surface_smooth_passes");
  if (!(std::isfinite(cfg.surface_smooth_max_shift) && cfg.surface_smooth_max_shift >= 0.0))
    throw std::invalid_argument("surface_smooth_max_shift must be non-negative");
  if (!(std::isfinite(cfg.stationary_posture_max_xy) && cfg.stationary_posture_max_xy > 0.0 &&
        std::isfinite(cfg.stationary_posture_min_dz) && cfg.stationary_posture_min_dz > 0.0 &&
        std::isfinite(cfg.stationary_posture_max_dz) && cfg.stationary_posture_max_dz >= cfg.stationary_posture_min_dz))
    throw std::invalid_argument("Invalid stationary posture filter bounds");
  if (!(std::isfinite(cfg.trajectory_keyframe_spacing) && cfg.trajectory_keyframe_spacing >= 0.0))
    throw std::invalid_argument("trajectory_keyframe_spacing must be non-negative");
  if (!(cfg.trajectory_max_segment > 0 && cfg.walk_max_source_step > 0 &&
        cfg.walk_max_source_grade >= 0 && cfg.walk_max_source_height_step >= 0))
    throw std::invalid_argument("Invalid trajectory continuity limits");
  if (cfg.trajectory_smooth_window < 0 || cfg.trajectory_smooth_window > 51)
    throw std::invalid_argument("trajectory_smooth_window must be in 0..51");
}

inline Json::Value ToJson(const Config& cfg) {
  Json::Value j(Json::objectValue);
  j["resolution"] = cfg.resolution;
  j["vertical_bin"] = cfg.vertical_bin;
  j["sensor_height"] = cfg.sensor_height;
  j["robot_half_width"] = cfg.robot_half_width;
  j["support_band"] = cfg.support_band;
  j["max_step"] = cfg.max_step;
  j["smooth_limit"] = cfg.smooth_limit;
  j["corner_spread"] = cfg.corner_spread;
  j["obstacle_min"] = cfg.obstacle_min;
  j["obstacle_max"] = cfg.obstacle_max;
  j["body_return_radius"] = cfg.body_return_radius;
  j["body_return_margin"] = cfg.body_return_margin;
  j["terrain_tolerance"] = cfg.terrain_tolerance;
  j["refine_obstacle_edges"] = cfg.refine_obstacle_edges;
  j["obstacle_edge_subdivision_depth"] = cfg.obstacle_edge_subdivision_depth;
  j["obstacle_edge_margin"] = cfg.obstacle_edge_margin;
  j["allow_flat_quad_merge"] = cfg.allow_flat_quad_merge;
  j["max_gap_span"] = cfg.max_gap_span;
  j["executed_anchor_radius"] = cfg.executed_anchor_radius;
  j["trajectory_max_segment"] = cfg.trajectory_max_segment;
  j["enable_dp_ground_prior"] = cfg.enable_dp_ground_prior;
  j["adapt_sensor_height_prior"] = cfg.adapt_sensor_height_prior;
  j["ground_min_clearance"] = cfg.ground_min_clearance;
  j["ground_max_clearance"] = cfg.ground_max_clearance;
  j["ground_dp_max_gap_distance"] = cfg.ground_dp_max_gap_distance;
  j["ground_dp_max_grade"] = cfg.ground_dp_max_grade;
  j["walk_max_source_grade"] = cfg.walk_max_source_grade;
  j["walk_max_source_height_step"] = cfg.walk_max_source_height_step;
  j["walk_enable_stair_bridge"] = cfg.walk_enable_stair_bridge;
  j["walk_stair_window_max_grade"] = cfg.walk_stair_window_max_grade;
  j["walk_stair_max_single_step_dz"] = cfg.walk_stair_max_single_step_dz;
  j["min_layer_separation"] = cfg.min_layer_separation;
  j["max_cell_slope"] = cfg.max_cell_slope;
  j["clip_partial_domains"] = cfg.clip_partial_domains;
  j["min_partial_support_ratio"] = cfg.min_partial_support_ratio;
  j["fill_enclosed_holes"] = cfg.fill_enclosed_holes;
  j["prune_disconnected_components"] = cfg.prune_disconnected_components;
  j["min_component_cells"] = cfg.min_component_cells;
  j["surface_smooth_passes"] = cfg.surface_smooth_passes;
  j["surface_smooth_max_shift"] = cfg.surface_smooth_max_shift;
  j["filter_extra_stair_returns"] = cfg.filter_extra_stair_returns;
  j["walk_stair_max_span"] = cfg.walk_stair_max_span;
  j["walk_stair_max_shift"] = cfg.walk_stair_max_shift;
  j["walk_stair_min_flank_rise"] = cfg.walk_stair_min_flank_rise;
  j["walk_stair_witness_width"] = cfg.walk_stair_witness_width;
  j["walk_stair_witness_dz"] = cfg.walk_stair_witness_dz;
  j["walk_stair_min_normal_z"] = cfg.walk_stair_min_normal_z;
  j["walk_stair_min_samples"] = cfg.walk_stair_min_samples;
  j["walk_stair_min_lateral"] = cfg.walk_stair_min_lateral;
  j["structure_xy_bin"] = cfg.structure_xy_bin;
  j["structure_z_bin"] = cfg.structure_z_bin;
  j["structure_min_bins"] = cfg.structure_min_bins;
  j["structure_min_span"] = cfg.structure_min_span;
  j["low_cluster_min_height"] = cfg.low_cluster_min_height;
  j["low_cluster_max_slope"] = cfg.low_cluster_max_slope;
  j["low_cluster_min_columns"] = cfg.low_cluster_min_columns;
  j["protect_low_clusters"] = cfg.protect_low_clusters;
  j["layer_match_xy"] = cfg.layer_match_xy;
  j["layer_match_z"] = cfg.layer_match_z;
  j["layer_traj_weight"] = cfg.layer_traj_weight;
  j["layer_match_weight"] = cfg.layer_match_weight;
  j["layer_z_penalty"] = cfg.layer_z_penalty;
  j["layer_xy_penalty"] = cfg.layer_xy_penalty;
  j["layer_neighbor_weight"] = cfg.layer_neighbor_weight;
  j["layer_ground_weight"] = cfg.layer_ground_weight;
  j["layer_chart_weight"] = cfg.layer_chart_weight;
  j["layer_raw_weight"] = cfg.layer_raw_weight;
  j["layer_slope_limit"] = cfg.layer_slope_limit;
  j["layer_slope_penalty"] = cfg.layer_slope_penalty;
  j["layer_area_weight"] = cfg.layer_area_weight;
  j["layer_elevation_penalty"] = cfg.layer_elevation_penalty;
  j["walk_dense_stair_filter"] = cfg.walk_dense_stair_filter;
  j["walk_dense_stair_window"] = cfg.walk_dense_stair_window;
  j["walk_dense_stair_max_step"] = cfg.walk_dense_stair_max_step;
  j["walk_dense_stair_min_rise"] = cfg.walk_dense_stair_min_rise;
  j["walk_dense_stair_max_error"] = cfg.walk_dense_stair_max_error;
  j["walk_dense_stair_residual"] = cfg.walk_dense_stair_residual;
  j["filter_stationary_posture_ends"] = cfg.filter_stationary_posture_ends;
  j["stationary_posture_max_xy"] = cfg.stationary_posture_max_xy;
  j["stationary_posture_min_dz"] = cfg.stationary_posture_min_dz;
  j["stationary_posture_max_dz"] = cfg.stationary_posture_max_dz;
  j["trajectory_keyframe_spacing"] = cfg.trajectory_keyframe_spacing;
  j["trajectory_smooth_window"] = cfg.trajectory_smooth_window;
  j["threads"] = cfg.threads;
  return j;
}

}  // namespace config_io
}  // namespace unified_surface
