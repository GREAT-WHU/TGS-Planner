#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef TGS_HAS_LIVOX_MSG
#include <livox_ros_driver2/CustomMsg.h>
#endif
#include <nav_msgs/Odometry.h>
#include <nav_msgs/Path.h>
#include <pcl/filters/voxel_grid.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <ros/ros.h>
#include <sensor_msgs/PointCloud2.h>
#include <sensor_msgs/point_cloud2_iterator.h>
#include <std_msgs/Bool.h>
#include <std_msgs/Float64MultiArray.h>
#include <std_msgs/String.h>
#include <std_srvs/Trigger.h>
#include <tf2_geometry_msgs/tf2_geometry_msgs.h>
#include <tf2_ros/transform_listener.h>

#include "tgs_core/online_fusion.hpp"
#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"
#include "tgs_planner_ros/route_window.hpp"
#include "tgs_planner_ros/self_filter.hpp"

namespace {

struct RawReturn {
  Eigen::Vector3f body;
  Eigen::Vector3d map;
  std::uint8_t tag = 0;
};

struct CloudJob {
  ros::Time stamp;
  std::string sensor_frame;
  geometry_msgs::TransformStamped map_from_sensor;
  Eigen::Vector3d body_map;
  Eigen::Vector3d sensor_origin_map;
  std::vector<RawReturn> returns;
  bool tagged = false;
  std::uint32_t route_id = 0;
};

class TgsOnlineFusionNode {
 public:
  TgsOnlineFusionNode() : pnh_("~"), tf_listener_(tf_buffer_) {
    pnh_.param<std::string>("surface_map_file", map_file_, "");
    pnh_.param<std::string>("map_frame", map_frame_, "map");
    pnh_.param<std::string>("robot_frame", robot_frame_, "base_link");
    pnh_.param("cloud_voxel", cloud_voxel_, 0.06);
    pnh_.param("cloud_is_registered", cloud_is_registered_, false);
    pnh_.param("prefer_livox_tagged", prefer_livox_tagged_, true);
    pnh_.param("mid360_other_confidence_filter", mid360_filter_, true);
    pnh_.param("livox_fallback_timeout", livox_fallback_timeout_, 1.0);
    pnh_.param("tf_lookup_timeout", tf_lookup_timeout_, 0.02);
    pnh_.param("input_timeout", input_timeout_, 0.60);
    pnh_.param("enforce_input_timeout", enforce_input_timeout_, false);
    pnh_.param("exclusion_pillar_height", exclusion_pillar_height_, 0.15);

    pnh_.param("self_filter_half_x", self_filter_.half_x, 0.20);
    pnh_.param("self_filter_half_y", self_filter_.half_y, 0.11);
    pnh_.param("self_filter_half_z", self_filter_.half_z, 0.08);
    pnh_.param("self_filter_go2_head", self_filter_.filter_go2_head, true);
    pnh_.param("self_filter_leg_echo", self_filter_.filter_leg_echo, true);
    pnh_.param("path_is_support_height", path_is_support_height_, true);
    pnh_.param("require_localization_gate", require_loc_gate_, false);
    pnh_.param<std::string>("localization_gate_topic", loc_gate_topic_, "/localization/ready");

    // Paper Sec. IV-B & Sec. V parameters (every FusionConfig & AlignmentConfig field configurable).
    pnh_.param("path_base_height", fusion_cfg_.base_height, 0.48);
    pnh_.param("route_densify_step", fusion_cfg_.route_densify_step, 0.10);
    pnh_.param("route_window_half", fusion_cfg_.route_window_half, 5.5);
    pnh_.param("roi_radius", fusion_cfg_.roi_radius, 4.5);
    pnh_.param("roi_half_z", fusion_cfg_.roi_half_z, 2.0);
    pnh_.param("corridor_lateral", fusion_cfg_.corridor_lateral, 2.5);
    pnh_.param("flat_corridor_lateral", fusion_cfg_.flat_corridor_lateral, 4.5);
    pnh_.param("tau_p", fusion_cfg_.tau_p, 0.16);
    pnh_.param("tau_obs", fusion_cfg_.tau_obs, 0.05);
    pnh_.param("low_obstacle_max_height", fusion_cfg_.low_obs_max_height, 0.30);
    pnh_.param("flat_span_thresh", fusion_cfg_.flat_span_thresh, 0.07);
    pnh_.param("svd_lateral_limit", fusion_cfg_.svd_lateral_limit, 1.25);
    pnh_.param("r_ray", fusion_cfg_.r_ray, 0.08);
    pnh_.param("ray_lip_radius", fusion_cfg_.ray_lip_radius, 0.20);
    pnh_.param("ray_min_rays_per_cell", fusion_cfg_.ray_min_rays_per_cell, 2);
    pnh_.param("ray_min_confirm_frames", fusion_cfg_.ray_min_confirm_frames, 3);
    pnh_.param("ray_vote_window_sec", fusion_cfg_.ray_vote_window_sec, 0.45);
    pnh_.param("ray_vote_gap_sec", fusion_cfg_.ray_vote_gap_sec, 0.25);
    pnh_.param("enable_ray_drops", fusion_cfg_.enable_ray_drops, true);
    pnh_.param("riser_history_frames", fusion_cfg_.riser_history_frames, 2);
    pnh_.param("riser_history_max_age", fusion_cfg_.riser_history_max_age, 0.25);
    pnh_.param("enable_landing_handoff", fusion_cfg_.enable_landing_handoff, true);
    pnh_.param("landing_min_sectors", fusion_cfg_.landing_min_sectors, 8);
    pnh_.param("landing_min_confirm_frames", fusion_cfg_.landing_min_confirm_frames, 2);
    pnh_.param("landing_max_residual", fusion_cfg_.landing_max_residual, 0.045);
    pnh_.param("enable_interior_bridge", fusion_cfg_.enable_interior_bridge, true);
    pnh_.param("enable_step_link_risers", fusion_cfg_.enable_step_link_risers, true);
    pnh_.param("enable_offroute_sheet_fallback", fusion_cfg_.enable_offroute_sheet_fallback, true);
    pnh_.param("enable_speckle_filter", fusion_cfg_.enable_speckle_filter, true);
    pnh_.param("terrain_direct_exit_frames", terrain_direct_exit_frames_, 4);

    pnh_.param("align_cell_size", fusion_cfg_.align.cell_size, 0.15);
    pnh_.param("align_local_radius", fusion_cfg_.align.local_radius, 4.5);
    pnh_.param("align_lateral_limit", fusion_cfg_.align.lateral_limit, 2.5);
    pnh_.param("align_prior_query_tolerance", fusion_cfg_.align.prior_query_tolerance, 0.20);
    pnh_.param("align_max_candidate_residual", fusion_cfg_.align.max_candidate_residual, 0.35);
    pnh_.param("align_max_cell_residual_spread", fusion_cfg_.align.max_cell_residual_spread, 0.045);
    pnh_.param("align_max_cell_prior_spread", fusion_cfg_.align.max_cell_prior_spread, 0.045);
    pnh_.param("align_inlier_threshold", fusion_cfg_.align.inlier_threshold, 0.022);
    pnh_.param("align_max_tilt_deg", fusion_cfg_.align.max_tilt_deg, 4.0);
    pnh_.param("align_max_abs_bz", fusion_cfg_.align.max_abs_bz, 0.14);
    pnh_.param("align_min_inliers_3dof", fusion_cfg_.align.min_inliers_3dof, 35);
    pnh_.param("align_min_inlier_ratio_3dof", fusion_cfg_.align.min_inlier_ratio_3dof, 0.45);
    pnh_.param("align_min_cov_eig_3dof", fusion_cfg_.align.min_cov_eig_3dof, 0.08);
    pnh_.param("align_max_mad_3dof", fusion_cfg_.align.max_mad_3dof, 0.018);
    pnh_.param("align_min_inliers_1dof", fusion_cfg_.align.min_inliers_1dof, 20);
    pnh_.param("align_ema_alpha", fusion_cfg_.align.ema_alpha, 0.60);
    pnh_.param("align_deadband_bz", fusion_cfg_.align.deadband_bz, 0.006);
    pnh_.param("align_deadband_grad", fusion_cfg_.align.deadband_grad, 0.0025);
    pnh_.param("align_n_triplets", fusion_cfg_.align.n_triplets, 72);

    if (!map_file_.empty()) {
      LoadSurface(map_file_);
    } else {
      ROS_WARN("TGS online fusion started without surface_map_file (passthrough obstacle mode)");
    }

    cloud_pub_ = nh_.advertise<sensor_msgs::PointCloud2>("/tgs/cloud", 2);
    obstacles_pub_ = nh_.advertise<sensor_msgs::PointCloud2>("/tgs/obstacles", 2);
    exclusions_pub_ = nh_.advertise<sensor_msgs::PointCloud2>("/tgs/exclusions", 2);
    ref_pub_ = nh_.advertise<nav_msgs::Path>("/tgs/reference", 2);
    terrain_direct_pub_ = nh_.advertise<std_msgs::Bool>("/tgs/terrain_direct", 1, true);
    sensor_pub_ = nh_.advertise<nav_msgs::Odometry>("/tgs/sensor_pose", 5);
    body_pub_ = nh_.advertise<nav_msgs::Odometry>("/tgs/body_pose", 5);
    diag_pub_ = pnh_.advertise<std_msgs::String>("diagnostics", 10);
    timing_pub_ = pnh_.advertise<std_msgs::Float64MultiArray>("cloud_timing", 10);

    path_sub_ = nh_.subscribe("/tgs/path", 1, &TgsOnlineFusionNode::PathCallback, this);
    odom_sub_ = nh_.subscribe("/odom", 5, &TgsOnlineFusionNode::OdomCallback, this);
    cloud_sub_ = nh_.subscribe("/points", 2, &TgsOnlineFusionNode::CloudCallback, this);
    if (require_loc_gate_) {
      loc_gate_sub_ = nh_.subscribe(loc_gate_topic_, 2, &TgsOnlineFusionNode::LocGateCallback, this);
    }
#ifdef TGS_HAS_LIVOX_MSG
    livox_sub_ = nh_.subscribe("/livox/lidar", 2, &TgsOnlineFusionNode::LivoxCallback, this);
#endif
    reload_srv_ = pnh_.advertiseService("reload_map", &TgsOnlineFusionNode::ReloadMapCallback, this);

    worker_ = std::thread(&TgsOnlineFusionNode::WorkerLoop, this);
  }

  ~TgsOnlineFusionNode() {
    {
      std::lock_guard<std::mutex> lock(worker_mutex_);
      stopping_ = true;
    }
    worker_cv_.notify_all();
    if (worker_.joinable()) worker_.join();
  }

 private:
  bool LoadSurface(const std::string& path) {
    try {
      auto surf = tgs_core::Surface::Load(path, map_frame_);
      auto pl = std::make_unique<tgs_core::SurfacePlanner>(std::move(surf));
      auto eng = std::make_unique<tgs_core::OnlineFusionEngine>(*pl, fusion_cfg_);
      std::lock_guard<std::mutex> lock(fusion_mutex_);
      if (!active_route_.empty()) eng->SetRoute(active_route_);
      fusion_ = std::move(eng);
      planner_ = std::move(pl);
      ROS_INFO("TGS online fusion loaded surface '%s' (%zu cells, res=%.2fm)",
               path.c_str(), planner_->surface().cells.size(), planner_->surface().resolution);
      return true;
    } catch (const std::exception& e) {
      ROS_ERROR("TGS online fusion failed to load '%s': %s", path.c_str(), e.what());
      return false;
    }
  }

  bool ReloadMapCallback(std_srvs::Trigger::Request&, std_srvs::Trigger::Response& res) {
    std::string target = map_file_;
    pnh_.param<std::string>("surface_map_file", target, map_file_);
    map_file_ = target;
    if (map_file_.empty()) {
      res.success = false;
      res.message = "surface_map_file is empty";
      return true;
    }
    const bool ok = LoadSurface(map_file_);
    res.success = ok;
    res.message = ok ? ("Reloaded fusion surface: " + map_file_) : ("Failed to reload: " + map_file_);
    return true;
  }

  void LocGateCallback(const std_msgs::Bool::ConstPtr& msg) {
    if (!msg) return;
    std::lock_guard<std::mutex> lock(state_mutex_);
    loc_gate_ready_ = msg->data;
  }

  void PathCallback(const nav_msgs::Path::ConstPtr& msg) {
    if (!msg) return;
    std::lock_guard<std::mutex> lock(state_mutex_);
    ++route_id_;
    terrain_direct_ = false;
    flat_exit_streak_ = 0;

    if (msg->poses.size() < 2) {
      pending_support_route_.clear();
      route_dirty_ = true;
      nav_msgs::Path empty;
      empty.header = msg->header;
      ref_pub_.publish(empty);
      std_msgs::Bool terrain;
      terrain.data = false;
      terrain_direct_pub_.publish(terrain);
      return;
    }

    std::vector<Eigen::Vector3d> support_route;
    support_route.reserve(msg->poses.size());
    const double z_offset = path_is_support_height_ ? 0.0 : fusion_cfg_.base_height;
    for (const auto& ps : msg->poses) {
      support_route.emplace_back(ps.pose.position.x, ps.pose.position.y,
                                 ps.pose.position.z - z_offset);
    }
    pending_support_route_ = std::move(support_route);
    route_dirty_ = true;
    ROS_INFO("TGS online fusion bound global route #%u (%zu waypoints)",
             route_id_, pending_support_route_.size());
  }

  void OdomCallback(const nav_msgs::Odometry::ConstPtr& msg) {
    if (!msg) return;
    nav_msgs::Odometry out = *msg;
    out.header.frame_id = map_frame_;
    body_pub_.publish(out);

    std::lock_guard<std::mutex> lock(state_mutex_);
    last_odom_ = out;
    last_odom_rx_ = ros::Time::now();
    have_odom_ = true;
  }

  void EnqueueJob(CloudJob&& job) {
    {
      std::lock_guard<std::mutex> lock(state_mutex_);
      job.route_id = route_id_;
    }
    {
      std::lock_guard<std::mutex> lock(worker_mutex_);
      pending_job_ = std::move(job);
      has_pending_job_ = true;
    }
    worker_cv_.notify_one();
  }

  bool LookupSensorTransforms(const std::string& sensor_frame, const ros::Time& stamp,
                              geometry_msgs::TransformStamped& map_from_sensor,
                              geometry_msgs::TransformStamped& robot_from_sensor) {
    auto try_frame = [&](const std::string& frame) -> bool {
      try {
        map_from_sensor = tf_buffer_.lookupTransform(map_frame_, frame, stamp, ros::Duration(tf_lookup_timeout_));
        robot_from_sensor = tf_buffer_.lookupTransform(robot_frame_, frame, stamp, ros::Duration(tf_lookup_timeout_));
        return true;
      } catch (const tf2::TransformException&) {
        try {
          map_from_sensor = tf_buffer_.lookupTransform(map_frame_, frame, ros::Time(0));
          robot_from_sensor = tf_buffer_.lookupTransform(robot_frame_, frame, ros::Time(0));
          return true;
        } catch (const tf2::TransformException&) {
          return false;
        }
      }
    };
    if (try_frame(sensor_frame)) return true;
    if (sensor_frame == "livox_frame" && try_frame("body")) return true;
    ROS_WARN_THROTTLE(2.0, "TGS fusion TF lookup failed for frame '%s'", sensor_frame.c_str());
    return false;
  }

  void CloudCallback(const sensor_msgs::PointCloud2::ConstPtr& msg) {
    if (!msg || !msg->width || !msg->height || msg->is_bigendian) return;
    const std::size_t point_step = msg->point_step;
    const std::size_t row_step = msg->row_step;
    if (point_step < sizeof(float) || !row_step || msg->width > row_step / point_step ||
        msg->height > msg->data.size() / row_step) return;
#ifdef TGS_HAS_LIVOX_MSG
    if (prefer_livox_tagged_) {
      std::lock_guard<std::mutex> lock(state_mutex_);
      if (!last_livox_rx_.isZero()) {
        const double age = (ros::Time::now() - last_livox_rx_).toSec();
        if (age >= -0.05 && age <= livox_fallback_timeout_) return;
      }
    }
#endif
    std::size_t off_x = point_step, off_y = point_step, off_z = point_step, off_tag = point_step;
    for (const auto& f : msg->fields) {
      if (f.name == "tag" && f.datatype == sensor_msgs::PointField::UINT8) {
        if (f.count != 1 || f.offset >= point_step) return;
        off_tag = f.offset;
      }
      if (f.datatype != sensor_msgs::PointField::FLOAT32 || f.count != 1 ||
          f.offset > point_step - sizeof(float)) continue;
      if (f.name == "x") off_x = f.offset;
      else if (f.name == "y") off_y = f.offset;
      else if (f.name == "z") off_z = f.offset;
    }
    if (off_x == point_step || off_y == point_step || off_z == point_step) return;

    CloudJob job;
    job.stamp = msg->header.stamp;
    job.sensor_frame = msg->header.frame_id;
    job.tagged = off_tag != point_step;

    tf2::Transform t_map = tf2::Transform::getIdentity();
    tf2::Transform t_robot = tf2::Transform::getIdentity();
    bool apply_tf = false;
    if (cloud_is_registered_ || msg->header.frame_id == map_frame_) {
      std::lock_guard<std::mutex> lock(state_mutex_);
      if (!have_odom_) return;
      if (enforce_input_timeout_ && input_timeout_ > 0.0 && !last_odom_rx_.isZero() &&
          (ros::Time::now() - last_odom_rx_).toSec() > input_timeout_) {
        ROS_WARN_THROTTLE(2.0, "TGS fusion skipped cloud: odom older than input_timeout=%.2fs", input_timeout_);
        return;
      }
      job.body_map = Eigen::Vector3d(last_odom_.pose.pose.position.x,
                                     last_odom_.pose.pose.position.y,
                                     last_odom_.pose.pose.position.z);
      job.sensor_origin_map = job.body_map;
      job.map_from_sensor.transform.translation.x = job.sensor_origin_map.x();
      job.map_from_sensor.transform.translation.y = job.sensor_origin_map.y();
      job.map_from_sensor.transform.translation.z = job.sensor_origin_map.z();
      job.map_from_sensor.transform.rotation = last_odom_.pose.pose.orientation;
    } else {
      geometry_msgs::TransformStamped tf_map, tf_robot;
      if (!LookupSensorTransforms(msg->header.frame_id, msg->header.stamp, tf_map, tf_robot)) return;
      tf2::fromMsg(tf_map.transform, t_map);
      tf2::fromMsg(tf_robot.transform, t_robot);
      const tf2::Vector3 body_in_map = t_map * t_robot.inverse().getOrigin();
      job.map_from_sensor = tf_map;
      job.body_map = Eigen::Vector3d(body_in_map.x(), body_in_map.y(), body_in_map.z());
      job.sensor_origin_map = Eigen::Vector3d(tf_map.transform.translation.x,
                                              tf_map.transform.translation.y,
                                              tf_map.transform.translation.z);
      apply_tf = true;
    }

    const std::size_t n = static_cast<std::size_t>(msg->width) * msg->height;
    job.returns.reserve(n);
    for (std::size_t row = 0; row < msg->height; ++row) {
      const auto* row_data = msg->data.data() + row * row_step;
      for (std::size_t col = 0; col < msg->width; ++col) {
        const auto* ptr = row_data + col * point_step;
        float x, y, z;
        std::memcpy(&x, ptr + off_x, sizeof(float));
        std::memcpy(&y, ptr + off_y, sizeof(float));
        std::memcpy(&z, ptr + off_z, sizeof(float));
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) continue;
        const std::uint8_t tag = job.tagged ? ptr[off_tag] : 0U;
        if (apply_tf) {
          const tf2::Vector3 src(x, y, z);
          const tf2::Vector3 bp = t_robot * src;
          const tf2::Vector3 mp = t_map * src;
          job.returns.push_back({Eigen::Vector3f(bp.x(), bp.y(), bp.z()),
                                 Eigen::Vector3d(mp.x(), mp.y(), mp.z()), tag});
        } else {
          job.returns.push_back({Eigen::Vector3f(static_cast<float>(x - job.body_map.x()),
                                                 static_cast<float>(y - job.body_map.y()),
                                                 static_cast<float>(z - job.body_map.z())),
                                 Eigen::Vector3d(x, y, z), tag});
        }
      }
    }
    EnqueueJob(std::move(job));
  }

#ifdef TGS_HAS_LIVOX_MSG
  void LivoxCallback(const livox_ros_driver2::CustomMsg::ConstPtr& msg) {
    if (!msg || msg->points.empty()) return;
    {
      std::lock_guard<std::mutex> lock(state_mutex_);
      last_livox_rx_ = ros::Time::now();
    }
    geometry_msgs::TransformStamped tf_map, tf_robot;
    if (!LookupSensorTransforms(msg->header.frame_id, msg->header.stamp, tf_map, tf_robot)) return;

    tf2::Transform t_map, t_robot;
    tf2::fromMsg(tf_map.transform, t_map);
    tf2::fromMsg(tf_robot.transform, t_robot);
    const tf2::Vector3 body_in_map = t_map * t_robot.inverse().getOrigin();

    CloudJob job;
    job.stamp = msg->header.stamp;
    job.sensor_frame = msg->header.frame_id;
    job.map_from_sensor = tf_map;
    job.body_map = Eigen::Vector3d(body_in_map.x(), body_in_map.y(), body_in_map.z());
    job.sensor_origin_map = Eigen::Vector3d(tf_map.transform.translation.x,
                                            tf_map.transform.translation.y,
                                            tf_map.transform.translation.z);
    job.tagged = true;
    job.returns.reserve(msg->points.size());
    for (const auto& pt : msg->points) {
      if (!std::isfinite(pt.x) || !std::isfinite(pt.y) || !std::isfinite(pt.z)) continue;
      if (pt.x == 0.0f && pt.y == 0.0f && pt.z == 0.0f) continue;
      const tf2::Vector3 src(pt.x, pt.y, pt.z);
      const tf2::Vector3 bp = t_robot * src;
      const tf2::Vector3 mp = t_map * src;
      job.returns.push_back({Eigen::Vector3f(bp.x(), bp.y(), bp.z()),
                             Eigen::Vector3d(mp.x(), mp.y(), mp.z()), pt.tag});
    }
    EnqueueJob(std::move(job));
  }
#endif

  void WorkerLoop() {
    while (true) {
      CloudJob job;
      {
        std::unique_lock<std::mutex> lock(worker_mutex_);
        worker_cv_.wait(lock, [&]() { return stopping_ || has_pending_job_; });
        if (stopping_) break;
        job = std::move(pending_job_);
        has_pending_job_ = false;
      }
      ProcessJob(job);
    }
  }

  void ProcessJob(const CloudJob& job) {
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<Eigen::Vector3d> route;
    bool changed = false;
    bool loc_ok = true;
    {
      std::lock_guard<std::mutex> lock(state_mutex_);
      if (job.route_id != route_id_) return;
      if (require_loc_gate_ && !loc_gate_ready_) loc_ok = false;
      if (route_dirty_) {
        route.swap(pending_support_route_);
        route_dirty_ = false;
        changed = true;
      }
    }

    std::vector<Eigen::Vector3d> roi_points;
    roi_points.reserve(job.returns.size());
    pcl::PointCloud<pcl::PointXYZ>::Ptr occupied_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::PointCloud<pcl::PointXYZ>::Ptr support_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::PointCloud<pcl::PointXYZ>::Ptr low_cloud(new pcl::PointCloud<pcl::PointXYZ>);

    for (const auto& r : job.returns) {
      if (mid360_filter_ && job.tagged && tgs_planner_ros::IsMid360LowConfidence(r.tag)) continue;
      if (self_filter_.Contains(r.body.x(), r.body.y(), r.body.z())) continue;

      const double dxy = std::hypot(r.map.x() - job.body_map.x(), r.map.y() - job.body_map.y());
      if (dxy <= fusion_cfg_.roi_radius &&
          std::abs(r.map.z() - job.body_map.z()) <= fusion_cfg_.roi_half_z) {
        roi_points.push_back(r.map);
      } else {
        occupied_cloud->push_back(pcl::PointXYZ(r.map.x(), r.map.y(), r.map.z()));
      }
    }

    tgs_core::FusionOutput out;
    bool next_terrain_direct = false;
    {
      std::lock_guard<std::mutex> flock(fusion_mutex_);
      if (changed) {
        active_route_ = route;
        if (fusion_) fusion_->SetRoute(active_route_);
      }
      if (loc_ok && fusion_ && fusion_->HasRoute() && !roi_points.empty()) {
        out = fusion_->Update(roi_points, job.body_map, job.sensor_origin_map, job.stamp.toSec());
        for (std::size_t i = 0; i < roi_points.size(); ++i) {
          const auto& p = roi_points[i];
          if (out.support_mask[i]) {
            support_cloud->push_back(pcl::PointXYZ(p.x(), p.y(), p.z()));
          } else if (out.low_obstacle_mask[i]) {
            low_cloud->push_back(pcl::PointXYZ(p.x(), p.y(), p.z()));
          } else if (!out.speckle_mask[i]) {
            occupied_cloud->push_back(pcl::PointXYZ(p.x(), p.y(), p.z()));
          }
        }
        for (const auto& ex : out.exclusions_odom) {
          occupied_cloud->push_back(pcl::PointXYZ(ex.x(), ex.y(), ex.z()));
          if (exclusion_pillar_height_ > 0.0) {
            occupied_cloud->push_back(pcl::PointXYZ(ex.x(), ex.y(), ex.z() + exclusion_pillar_height_));
          }
        }
        next_terrain_direct = out.on_non_flat;
      } else {
        for (const auto& p : roi_points) {
          occupied_cloud->push_back(pcl::PointXYZ(p.x(), p.y(), p.z()));
        }
      }
    }

    pcl::VoxelGrid<pcl::PointXYZ> voxel;
    voxel.setLeafSize(cloud_voxel_, cloud_voxel_, cloud_voxel_);
    pcl::PointCloud<pcl::PointXYZ> free_ds, occ_ds, low_ds;
    if (!support_cloud->empty()) {
      voxel.setInputCloud(support_cloud);
      voxel.filter(free_ds);
    }
    if (!occupied_cloud->empty()) {
      voxel.setInputCloud(occupied_cloud);
      voxel.filter(occ_ds);
    }
    if (!low_cloud->empty()) {
      voxel.setInputCloud(low_cloud);
      voxel.filter(low_ds);
    }

    sensor_msgs::PointCloud2 out_msg;
    out_msg.header.stamp = job.stamp;
    out_msg.header.frame_id = map_frame_;
    sensor_msgs::PointCloud2Modifier mod(out_msg);
    mod.setPointCloud2Fields(5,
        "x", 1, sensor_msgs::PointField::FLOAT32,
        "y", 1, sensor_msgs::PointField::FLOAT32,
        "z", 1, sensor_msgs::PointField::FLOAT32,
        "support", 1, sensor_msgs::PointField::FLOAT32,
        "low_obstacle", 1, sensor_msgs::PointField::FLOAT32);
    mod.resize(free_ds.size() + occ_ds.size() + low_ds.size());
    if (!out_msg.data.empty()) {
      sensor_msgs::PointCloud2Iterator<float> ix(out_msg, "x"), iy(out_msg, "y"), iz(out_msg, "z"),
          isup(out_msg, "support"), ilow(out_msg, "low_obstacle");
      for (int g = 0; g < 3; ++g) {
        const auto& pts = (g == 0) ? free_ds : (g == 1 ? occ_ds : low_ds);
        for (const auto& p : pts) {
          *ix = p.x; *iy = p.y; *iz = p.z;
          *isup = (g == 0) ? 1.0f : 0.0f;
          *ilow = (g == 2) ? 1.0f : 0.0f;
          ++ix; ++iy; ++iz; ++isup; ++ilow;
        }
      }
    }

    nav_msgs::Odometry sensor_odom;
    sensor_odom.header = out_msg.header;
    sensor_odom.child_frame_id = job.sensor_frame;
    sensor_odom.pose.pose.position.x = job.map_from_sensor.transform.translation.x;
    sensor_odom.pose.pose.position.y = job.map_from_sensor.transform.translation.y;
    sensor_odom.pose.pose.position.z = job.map_from_sensor.transform.translation.z;
    sensor_odom.pose.pose.orientation = job.map_from_sensor.transform.rotation;

    sensor_msgs::PointCloud2 obs_msg;
    obs_msg.header = out_msg.header;
    sensor_msgs::PointCloud2Modifier omod(obs_msg);
    omod.setPointCloud2FieldsByString(1, "xyz");
    omod.resize(occ_ds.size() + low_ds.size());
    if (!obs_msg.data.empty()) {
      sensor_msgs::PointCloud2Iterator<float> ox(obs_msg, "x"), oy(obs_msg, "y"), oz(obs_msg, "z");
      for (const auto& p : occ_ds) { *ox = p.x; *oy = p.y; *oz = p.z; ++ox; ++oy; ++oz; }
      for (const auto& p : low_ds) { *ox = p.x; *oy = p.y; *oz = p.z; ++ox; ++oy; ++oz; }
    }

    sensor_msgs::PointCloud2 ex_msg;
    if (!out.exclusions_odom.empty()) {
      ex_msg.header = out_msg.header;
      sensor_msgs::PointCloud2Modifier emod(ex_msg);
      emod.setPointCloud2FieldsByString(1, "xyz");
      emod.resize(out.exclusions_odom.size());
      sensor_msgs::PointCloud2Iterator<float> ex(ex_msg, "x"), ey(ex_msg, "y"), ez(ex_msg, "z");
      for (const auto& q : out.exclusions_odom) {
        *ex = static_cast<float>(q.x());
        *ey = static_cast<float>(q.y());
        *ez = static_cast<float>(q.z());
        ++ex; ++ey; ++ez;
      }
    }

    nav_msgs::Path rpath;
    if (out.reference_odom.size() >= 2) {
      rpath.header = out_msg.header;
      rpath.poses.reserve(out.reference_odom.size());
      for (std::size_t i = 0; i < out.reference_odom.size(); ++i) {
        geometry_msgs::PoseStamped ps;
        ps.header = out_msg.header;
        ps.pose.position.x = out.reference_odom[i].x();
        ps.pose.position.y = out.reference_odom[i].y();
        ps.pose.position.z = out.reference_odom[i].z();
        const std::size_t j = (i + 1 < out.reference_odom.size()) ? i + 1 : i;
        const std::size_t k = (i + 1 < out.reference_odom.size()) ? i : i - 1;
        const double yaw = std::atan2(out.reference_odom[j].y() - out.reference_odom[k].y(),
                                      out.reference_odom[j].x() - out.reference_odom[k].x());
        ps.pose.orientation.z = std::sin(0.5 * yaw);
        ps.pose.orientation.w = std::cos(0.5 * yaw);
        rpath.poses.push_back(ps);
      }
    }

    {
      std::lock_guard<std::mutex> lock(state_mutex_);
      if (job.route_id != route_id_) return;
      sensor_pub_.publish(sensor_odom);
      cloud_pub_.publish(out_msg);
      obstacles_pub_.publish(obs_msg);
      if (!out.exclusions_odom.empty()) exclusions_pub_.publish(ex_msg);
      if (!rpath.poses.empty()) ref_pub_.publish(rpath);

      if (next_terrain_direct) {
        terrain_direct_ = true;
        flat_exit_streak_ = 0;
      } else if (terrain_direct_) {
        if (++flat_exit_streak_ >= std::max(1, terrain_direct_exit_frames_)) {
          terrain_direct_ = false;
          flat_exit_streak_ = 0;
        }
      }
      std_msgs::Bool td;
      td.data = terrain_direct_;
      terrain_direct_pub_.publish(td);
    }

    const double total_ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - t0)
                                .count();
    std_msgs::Float64MultiArray tm;
    tm.data = {total_ms, out.compute_ms, static_cast<double>(roi_points.size()),
               static_cast<double>(out.ground_hits), static_cast<double>(out.low_obstacle_hits),
               static_cast<double>(out.exclusions_odom.size())};
    timing_pub_.publish(tm);

    std::ostringstream ds;
    ds << std::fixed << std::setprecision(3)
       << "{\"mode\":\"" << (loc_ok ? out.align.mode : std::string("gated"))
       << "\",\"loc_ok\":" << (loc_ok ? "true" : "false")
       << ",\"bz\":" << out.align.bz
       << ",\"tilt_deg\":" << out.align.tilt_deg << ",\"ground\":" << out.ground_hits
       << ",\"obs\":" << out.obstacle_hits << ",\"low\":" << out.low_obstacle_hits
       << ",\"risers\":" << out.riser_hits << ",\"step_risers\":" << out.step_link_riser_hits
       << ",\"offroute\":" << out.offroute_hits << ",\"speckles\":" << out.speckle_hits
       << ",\"handoff\":" << out.landing_handoff_hits
       << ",\"pits\":" << out.exclusions_odom.size()
       << ",\"fusion_ms\":" << out.compute_ms << ",\"total_ms\":" << total_ms << "}";
    std_msgs::String dmsg;
    dmsg.data = ds.str();
    diag_pub_.publish(dmsg);
  }

  ros::NodeHandle nh_, pnh_;
  tf2_ros::Buffer tf_buffer_;
  tf2_ros::TransformListener tf_listener_;

  ros::Publisher cloud_pub_, obstacles_pub_, exclusions_pub_, ref_pub_,
      terrain_direct_pub_, sensor_pub_, body_pub_, diag_pub_, timing_pub_;
  ros::Subscriber path_sub_, odom_sub_, cloud_sub_, loc_gate_sub_;
  ros::ServiceServer reload_srv_;
#ifdef TGS_HAS_LIVOX_MSG
  ros::Subscriber livox_sub_;
  ros::Time last_livox_rx_;
#endif

  std::string map_file_, map_frame_, robot_frame_, loc_gate_topic_;
  double cloud_voxel_ = 0.06;
  bool cloud_is_registered_ = false;
  bool prefer_livox_tagged_ = true;
  bool mid360_filter_ = true;
  double livox_fallback_timeout_ = 1.0;
  double tf_lookup_timeout_ = 0.02;
  double input_timeout_ = 0.60;
  bool enforce_input_timeout_ = false;
  double exclusion_pillar_height_ = 0.15;
  bool path_is_support_height_ = true;
  bool require_loc_gate_ = false;
  bool loc_gate_ready_ = true;
  tgs_planner_ros::RobotSelfFilter self_filter_;
  tgs_core::FusionConfig fusion_cfg_;

  std::mutex fusion_mutex_;
  std::unique_ptr<tgs_core::SurfacePlanner> planner_;
  std::unique_ptr<tgs_core::OnlineFusionEngine> fusion_;
  std::vector<Eigen::Vector3d> active_route_;

  std::mutex state_mutex_;
  bool terrain_direct_ = false;
  int terrain_direct_exit_frames_ = 4;
  int flat_exit_streak_ = 0;
  bool have_odom_ = false;
  ros::Time last_odom_rx_;
  bool route_dirty_ = false;
  std::uint32_t route_id_ = 0;
  std::vector<Eigen::Vector3d> pending_support_route_;
  nav_msgs::Odometry last_odom_;

  std::mutex worker_mutex_;
  std::condition_variable worker_cv_;
  bool stopping_ = false;
  bool has_pending_job_ = false;
  CloudJob pending_job_;
  std::thread worker_;
};

}  // namespace

int main(int argc, char** argv) {
  ros::init(argc, argv, "tgs_online_fusion_node");
  TgsOnlineFusionNode node;
  ros::spin();
  return 0;
}
