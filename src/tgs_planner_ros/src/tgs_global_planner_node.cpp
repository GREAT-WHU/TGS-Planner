#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

#include <geometry_msgs/PointStamped.h>
#include <geometry_msgs/PoseStamped.h>
#include <geometry_msgs/PoseWithCovarianceStamped.h>
#include <nav_msgs/Path.h>
#include <ros/ros.h>
#include <std_msgs/Empty.h>
#include <std_msgs/String.h>
#include <std_msgs/Time.h>
#include <std_srvs/Trigger.h>
#include <tf2_ros/transform_listener.h>
#include <visualization_msgs/Marker.h>
#include <visualization_msgs/MarkerArray.h>

#include "tgs_core/surface.hpp"
#include "tgs_core/surface_markers.hpp"
#include "tgs_core/surface_planner.hpp"

namespace {

bool IsFinite(const geometry_msgs::Point& p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}

bool StampStrictlyOlder(const ros::Time& candidate, const ros::Time& reference) {
  if (candidate.isZero() || reference.isZero() || candidate >= reference) return false;
  return (reference - candidate).toSec() <= 60.0;
}

class TgsGlobalPlannerNode {
 public:
  TgsGlobalPlannerNode() : pnh_("~"), tf_listener_(tf_buffer_) {
    pnh_.param<std::string>("map_file", map_file_, "");
    pnh_.param<std::string>("map_frame", map_frame_, "map");
    pnh_.param<std::string>("robot_frame", robot_frame_, "base_link");
    pnh_.param("base_height", base_height_, 0.48);
    pnh_.param("goal_z_is_base_height", goal_z_is_base_height_, false);

    pnh_.param("robot_radius", policy_.robot_radius, 0.30);
    pnh_.param("allow_radius_fallback", allow_radius_fallback_, false);
    pnh_.param("min_fallback_radius", min_fallback_radius_, 0.15);
    pnh_.param("height_tolerance", policy_.height_tolerance, 0.16);
    pnh_.param("boundary_range", policy_.boundary_range, 0.60);
    pnh_.param("boundary_weight", policy_.boundary_weight, 2.0);
    pnh_.param("max_expansions", policy_.max_expansions, 80000);
    pnh_.param("time_budget_ms", policy_.time_budget_ms, 800.0);
    pnh_.param("path_densify_step", path_densify_step_, 0.10);

    pnh_.param("lock_goal_xy", lock_goal_xy_, true);
    pnh_.param("use_goal_region_search", use_goal_region_search_, false);
    pnh_.param("goal_region_xy", goal_region_xy_, 0.30);
    pnh_.param("goal_region_z", goal_region_z_, 0.16);
    pnh_.param("max_goal_snap_z", max_goal_snap_z_, 0.25);
    pnh_.param("max_goal_snap_offset", max_goal_snap_offset_, 0.45);
    pnh_.param("max_path_start_offset", max_path_start_offset_, 0.35);
    pnh_.param("clicked_point_query_tol", clicked_point_query_tol_, 0.35);

    pnh_.param("max_robot_tf_age", max_tf_age_, 0.50);
    pnh_.param("max_robot_tf_future_skew", max_tf_future_skew_, 0.20);
    pnh_.param("robot_tf_wait_timeout", tf_wait_timeout_, 0.30);
    pnh_.param("enforce_tf_freshness", enforce_tf_freshness_, true);

    pnh_.param("default_start_z", default_start_z_, 0.0);
    pnh_.param("default_goal_z", default_goal_z_, 0.0);
    pnh_.param("contour_step", contour_step_, 0.0);
    pnh_.param("prewarm_clearance", prewarm_clearance_, true);
    pnh_.param("publish_surface_markers", publish_surface_markers_, true);
    pnh_.param("marker_z_offset", marker_z_offset_, 0.12);
    pnh_.param("path_marker_width", path_marker_width_, 0.07);

    path_pub_ = nh_.advertise<nav_msgs::Path>("/tgs/body_path", 1, true);
    support_path_pub_ = nh_.advertise<nav_msgs::Path>("/tgs/path", 1, true);
    path_marker_pub_ = nh_.advertise<visualization_msgs::Marker>("/tgs/path_marker", 1, true);
    surface_pub_ = nh_.advertise<visualization_msgs::MarkerArray>("/tgs/surface_markers", 1, true);
    interact_pub_ = nh_.advertise<visualization_msgs::MarkerArray>("/tgs/interaction_markers", 1, true);
    status_pub_ = pnh_.advertise<std_msgs::String>("status", 1, true);
    config_pub_ = pnh_.advertise<std_msgs::String>("runtime_config", 1, true);
    cancel_stamp_pub_ = nh_.advertise<std_msgs::Time>("/tgs/cancel_stamp", 4, true);

    goal_sub_ = nh_.subscribe("/goal", 4, &TgsGlobalPlannerNode::GoalCallback, this);
    rviz_goal_sub_ = nh_.subscribe("/move_base_simple/goal", 4, &TgsGlobalPlannerNode::RvizGoalCallback, this);
    init_pose_sub_ = nh_.subscribe("/initialpose", 4, &TgsGlobalPlannerNode::InitialPoseCallback, this);
    click_sub_ = nh_.subscribe("/clicked_point", 8, &TgsGlobalPlannerNode::ClickedPointCallback, this);
    clear_sub_ = nh_.subscribe("/tgs/clear", 2, &TgsGlobalPlannerNode::ClearCallback, this);
    cancel_srv_ = pnh_.advertiseService("cancel", &TgsGlobalPlannerNode::CancelCallback, this);
    cancel_goal_srv_ = pnh_.advertiseService("cancel_goal", &TgsGlobalPlannerNode::CancelCallback, this);
    reload_srv_ = pnh_.advertiseService("reload_map", &TgsGlobalPlannerNode::ReloadMapCallback, this);

    PublishRuntimeConfig();
    if (!map_file_.empty()) {
      LoadMap(map_file_);
    } else {
      PublishStatus("error", "map_file parameter is empty");
    }
  }

 private:
  void PublishRuntimeConfig() {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(3)
       << "{\"map_frame\":\"" << map_frame_ << "\",\"robot_frame\":\"" << robot_frame_ << "\""
       << ",\"base_height\":" << base_height_
       << ",\"robot_radius\":" << policy_.robot_radius
       << ",\"allow_radius_fallback\":" << (allow_radius_fallback_ ? "true" : "false")
       << ",\"min_fallback_radius\":" << min_fallback_radius_
       << ",\"lock_goal_xy\":" << (lock_goal_xy_ ? "true" : "false")
       << ",\"use_goal_region_search\":" << (use_goal_region_search_ ? "true" : "false")
       << ",\"max_goal_snap_z\":" << max_goal_snap_z_
       << ",\"max_goal_snap_offset\":" << max_goal_snap_offset_
       << ",\"max_path_start_offset\":" << max_path_start_offset_
       << ",\"height_tolerance\":" << policy_.height_tolerance
       << ",\"boundary_range\":" << policy_.boundary_range
       << ",\"boundary_weight\":" << policy_.boundary_weight
       << ",\"max_expansions\":" << policy_.max_expansions
       << ",\"time_budget_ms\":" << policy_.time_budget_ms
       << ",\"enforce_tf_freshness\":" << (enforce_tf_freshness_ ? "true" : "false")
       << "}";
    std_msgs::String msg;
    msg.data = ss.str();
    config_pub_.publish(msg);
  }

  void PublishStatus(const std::string& state, const std::string& detail,
                     double plan_ms = -1.0, std::size_t waypoints = 0, double used_r = -1.0,
                     double goal_shift_xy = -1.0, double goal_shift_z = 0.0) {
    std::ostringstream ss;
    ss << "{\"state\":\"" << state << "\",\"detail\":\"" << detail << "\"";
    if (plan_ms >= 0.0) ss << ",\"plan_ms\":" << std::fixed << std::setprecision(2) << plan_ms;
    if (waypoints > 0) ss << ",\"waypoints\":" << waypoints;
    if (used_r > 0.0) ss << ",\"radius\":" << std::fixed << std::setprecision(2) << used_r;
    if (goal_shift_xy >= 0.0) {
      ss << ",\"goal_shift_xy\":" << std::fixed << std::setprecision(3) << goal_shift_xy
         << ",\"goal_shift_z\":" << std::fixed << std::setprecision(3) << goal_shift_z;
    }
    ss << "}";
    std_msgs::String msg;
    msg.data = ss.str();
    status_pub_.publish(msg);
  }

  bool LoadMap(const std::string& path) {
    try {
      const auto t0 = std::chrono::steady_clock::now();
      auto surface = tgs_core::Surface::Load(path, map_frame_);
      auto planner = std::make_unique<tgs_core::SurfacePlanner>(std::move(surface));
      if (prewarm_clearance_) planner->PrewarmClearance(policy_);
      const double ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t0)
                            .count();
      std::lock_guard<std::mutex> lock(mutex_);
      planner_ = std::move(planner);
      ROS_INFO("TGS global planner ready: %zu verts, %zu faces, %zu cells, %zu links, res=%.2fm, max_step=%.2fm (%.1f ms) [%s]",
               planner_->surface().vertices.size(), planner_->surface().faces.size(),
               planner_->surface().cells.size(), planner_->surface().links.size(),
               planner_->surface().resolution, planner_->surface().max_step, ms, path.c_str());
      if (publish_surface_markers_) PublishSurfaceMarkers(*planner_);
      PublishStatus("ready", "surface map loaded");
      return true;
    } catch (const std::exception& e) {
      ROS_ERROR("Failed to load TGS surface map '%s': %s", path.c_str(), e.what());
      PublishStatus("error", e.what());
      return false;
    }
  }

  bool ReloadMapCallback(std_srvs::Trigger::Request&, std_srvs::Trigger::Response& res) {
    std::string target = map_file_;
    pnh_.param<std::string>("map_file", target, map_file_);
    map_file_ = target;
    if (map_file_.empty()) {
      res.success = false;
      res.message = "map_file is empty";
      return true;
    }
    const bool ok = LoadMap(map_file_);
    res.success = ok;
    res.message = ok ? ("Reloaded surface map: " + map_file_) : ("Failed to reload map: " + map_file_);
    return true;
  }

  void PublishSurfaceMarkers(const tgs_core::SurfacePlanner& planner) {
    surface_pub_.publish(tgs_core::MakeSurfaceMarkers<visualization_msgs::MarkerArray>(
        planner.surface(), map_frame_, ros::Time::now(), contour_step_));
  }

  void PublishInteractionMarkers(const Eigen::Vector3d* start, const Eigen::Vector3d* goal,
                                 const std::string& label_text) {
    visualization_msgs::MarkerArray arr;
    const ros::Time now = ros::Time::now();
    auto del = [&](int id, const std::string& ns) {
      visualization_msgs::Marker m;
      m.header.frame_id = map_frame_;
      m.header.stamp = now;
      m.ns = ns;
      m.id = id;
      m.action = visualization_msgs::Marker::DELETE;
      return m;
    };
    if (start) {
      visualization_msgs::Marker m;
      m.header.frame_id = map_frame_; m.header.stamp = now;
      m.ns = "tgs_endpoints"; m.id = 0; m.type = visualization_msgs::Marker::SPHERE;
      m.action = visualization_msgs::Marker::ADD;
      m.pose.position.x = start->x(); m.pose.position.y = start->y(); m.pose.position.z = start->z() + 0.14;
      m.pose.orientation.w = 1.0;
      m.scale.x = m.scale.y = m.scale.z = 0.24;
      m.color.r = 0.15f; m.color.g = 0.92f; m.color.b = 0.32f; m.color.a = 0.95f;
      arr.markers.push_back(m);
    } else {
      arr.markers.push_back(del(0, "tgs_endpoints"));
    }
    if (goal) {
      visualization_msgs::Marker m;
      m.header.frame_id = map_frame_; m.header.stamp = now;
      m.ns = "tgs_endpoints"; m.id = 1; m.type = visualization_msgs::Marker::SPHERE;
      m.action = visualization_msgs::Marker::ADD;
      m.pose.position.x = goal->x(); m.pose.position.y = goal->y(); m.pose.position.z = goal->z() + 0.14;
      m.pose.orientation.w = 1.0;
      m.scale.x = m.scale.y = m.scale.z = 0.24;
      m.color.r = 1.00f; m.color.g = 0.52f; m.color.b = 0.10f; m.color.a = 0.95f;
      arr.markers.push_back(m);
    } else {
      arr.markers.push_back(del(1, "tgs_endpoints"));
    }
    if (!label_text.empty() && (goal || start)) {
      const Eigen::Vector3d& p = goal ? *goal : *start;
      visualization_msgs::Marker t;
      t.header.frame_id = map_frame_; t.header.stamp = now;
      t.ns = "tgs_endpoints"; t.id = 2; t.type = visualization_msgs::Marker::TEXT_VIEW_FACING;
      t.action = visualization_msgs::Marker::ADD;
      t.pose.position.x = p.x(); t.pose.position.y = p.y(); t.pose.position.z = p.z() + 0.55;
      t.pose.orientation.w = 1.0;
      t.scale.z = 0.22;
      t.color.r = 1.0f; t.color.g = 0.98f; t.color.b = 0.85f; t.color.a = 0.95f;
      t.text = label_text;
      arr.markers.push_back(t);
    } else {
      arr.markers.push_back(del(2, "tgs_endpoints"));
    }
    interact_pub_.publish(arr);
  }

  void PublishEmptyPath(const ros::Time& stamp) {
    nav_msgs::Path empty;
    empty.header.frame_id = map_frame_;
    empty.header.stamp = stamp;
    path_pub_.publish(empty);
    support_path_pub_.publish(empty);
    visualization_msgs::Marker line;
    line.header = empty.header;
    line.ns = "tgs_global_path";
    line.id = 0;
    line.action = visualization_msgs::Marker::DELETE;
    path_marker_pub_.publish(line);
  }

  void ClearCallback(const std_msgs::Empty::ConstPtr&) {
    std::lock_guard<std::mutex> lock(mutex_);
    has_custom_start_ = false;
    click_expect_start_ = true;
    PublishEmptyPath(ros::Time::now());
    PublishInteractionMarkers(nullptr, nullptr, "");
    PublishStatus("ready", "interactive endpoints cleared");
  }

  bool CancelCallback(std_srvs::Trigger::Request&, std_srvs::Trigger::Response& res) {
    const ros::Time now = ros::Time::now();
    {
      std::lock_guard<std::mutex> lock(mutex_);
      cancel_cutoff_ = now;
    }
    std_msgs::Time ts;
    ts.data = now;
    cancel_stamp_pub_.publish(ts);
    PublishEmptyPath(now);
    PublishInteractionMarkers(has_custom_start_ ? &custom_start_ : nullptr, nullptr, "");
    PublishStatus("cancelled", "goal cancelled");
    res.success = true;
    res.message = "TGS global plan cancelled";
    return true;
  }

  void InitialPoseCallback(const geometry_msgs::PoseWithCovarianceStamped::ConstPtr& msg) {
    if (!msg || !IsFinite(msg->pose.pose.position)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) {
      ROS_WARN("TGS ignored /initialpose in frame '%s' (expected '%s')",
               msg->header.frame_id.c_str(), map_frame_.c_str());
      return;
    }
    std::lock_guard<std::mutex> lock(mutex_);
    if (!planner_) return;
    const bool is_2d = std::abs(msg->pose.pose.position.z) < 1e-4;
    const double raw_z = is_2d ? default_start_z_ : (msg->pose.pose.position.z - base_height_);
    const auto res = planner_->ResolveGoal(
        Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, raw_z),
        std::max(max_goal_snap_z_, policy_.height_tolerance), policy_, is_2d, default_start_z_);
    has_custom_start_ = false;
    click_expect_start_ = true;
    PublishEmptyPath(ros::Time::now());
    if (!res.ok) {
      PublishInteractionMarkers(nullptr, nullptr, "");
      PublishStatus("error", "initial pose rejected: " + res.status);
      return;
    }
    custom_start_ = res.resolved;
    has_custom_start_ = true;
    click_expect_start_ = false;
    PublishInteractionMarkers(&custom_start_, nullptr, "START set (click goal)");
    PublishStatus("waiting_for_goal", "interactive start set via /initialpose");
    ROS_INFO("TGS interactive start set: (%.2f, %.2f, %.2f) [%s]",
             custom_start_.x(), custom_start_.y(), custom_start_.z(), res.status.c_str());
  }

  void ClickedPointCallback(const geometry_msgs::PointStamped::ConstPtr& msg) {
    if (!msg || !IsFinite(msg->point)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) {
      ROS_WARN("TGS ignored /clicked_point in frame '%s' (expected '%s')",
               msg->header.frame_id.c_str(), map_frame_.c_str());
      return;
    }
    Eigen::Vector3d clicked(msg->point.x, msg->point.y, msg->point.z);
    Eigen::Vector3d start_to_plan;
    bool run_plan = false;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) return;
      const auto res = planner_->ResolveGoal(clicked, clicked_point_query_tol_, policy_, false, clicked.z());
      if (res.ok) clicked = res.resolved;
      if (click_expect_start_) {
        custom_start_ = clicked;
        has_custom_start_ = true;
        click_expect_start_ = false;
        PublishInteractionMarkers(&custom_start_, nullptr, "START (click 3D goal)");
        PublishStatus("waiting_for_goal", "3D start selected via Publish Point");
        ROS_INFO("TGS 3D Publish Point START: (%.2f, %.2f, %.2f)",
                 clicked.x(), clicked.y(), clicked.z());
      } else {
        start_to_plan = custom_start_;
        click_expect_start_ = true;
        run_plan = true;
      }
    }
    if (run_plan) {
      geometry_msgs::Quaternion q;
      const double yaw = std::atan2(clicked.y() - start_to_plan.y(), clicked.x() - start_to_plan.x());
      q.z = std::sin(0.5 * yaw);
      q.w = std::cos(0.5 * yaw);
      ExecutePlan(start_to_plan, clicked, q, ros::Time::now(), false);
    }
  }

  void RvizGoalCallback(const geometry_msgs::PoseStamped::ConstPtr& msg) {
    HandleGoal(msg, true);
  }

  void GoalCallback(const geometry_msgs::PoseStamped::ConstPtr& msg) {
    HandleGoal(msg, false);
  }

  void HandleGoal(const geometry_msgs::PoseStamped::ConstPtr& msg, bool is_rviz_2d) {
    if (!msg || !IsFinite(msg->pose.position)) {
      ROS_WARN("TGS global planner ignored invalid goal");
      return;
    }
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) {
      ROS_WARN("TGS global planner rejected goal in frame '%s' (expected '%s')",
               msg->header.frame_id.c_str(), map_frame_.c_str());
      return;
    }

    const ros::Time goal_stamp = msg->header.stamp.isZero() ? ros::Time::now() : msg->header.stamp;
    Eigen::Vector3d start;
    bool have_start = false;

    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) {
        PublishStatus("error", "no surface map loaded");
        return;
      }
      if (!cancel_cutoff_.isZero() && goal_stamp <= cancel_cutoff_) return;
      if (StampStrictlyOlder(goal_stamp, latest_goal_stamp_)) return;
      latest_goal_stamp_ = goal_stamp;
    }

    // Prefer live robot TF when present; fall back seamlessly to RViz /initialpose start offline.
    try {
      const auto tf_robot = tf_buffer_.lookupTransform(
          map_frame_, robot_frame_, ros::Time(0), ros::Duration(tf_wait_timeout_));
      if (!tf_robot.header.stamp.isZero()) {
        const double tf_age = (ros::Time::now() - tf_robot.header.stamp).toSec();
        if (max_tf_age_ > 0.0 && tf_age > max_tf_age_) {
          ROS_WARN("TGS global planner robot TF stale (%.2fs > %.2fs)", tf_age, max_tf_age_);
          if (enforce_tf_freshness_) {
            PublishEmptyPath(ros::Time::now());
            PublishStatus("no_path", "robot_tf_stale");
            return;
          }
        }
        if (max_tf_future_skew_ > 0.0 && tf_age < -max_tf_future_skew_) {
          ROS_WARN("TGS global planner robot TF future skew (%.2fs < -%.2fs)", tf_age, max_tf_future_skew_);
          if (enforce_tf_freshness_) {
            PublishEmptyPath(ros::Time::now());
            PublishStatus("no_path", "robot_tf_future_skew");
            return;
          }
        }
      }
      start = Eigen::Vector3d(tf_robot.transform.translation.x,
                              tf_robot.transform.translation.y,
                              tf_robot.transform.translation.z - base_height_);
      have_start = true;
    } catch (const tf2::TransformException&) {
      std::lock_guard<std::mutex> lock(mutex_);
      if (has_custom_start_) {
        start = custom_start_;
        have_start = true;
      }
    }

    if (!have_start) {
      PublishEmptyPath(ros::Time::now());
      PublishInteractionMarkers(nullptr, nullptr, "");
      ROS_WARN("TGS global planner: neither TF (%s -> %s) nor RViz /initialpose is set",
               map_frame_.c_str(), robot_frame_.c_str());
      PublishStatus("error", "robot TF unavailable and no /initialpose set");
      return;
    }

    const bool treat_as_2d = is_rviz_2d && std::abs(msg->pose.position.z) < 1e-4;
    const double gz = msg->pose.position.z - (goal_z_is_base_height_ ? base_height_ : 0.0);
    const Eigen::Vector3d goal(msg->pose.position.x, msg->pose.position.y, gz);
    ExecutePlan(start, goal, msg->pose.orientation, goal_stamp, treat_as_2d);
  }

  void ExecutePlan(const Eigen::Vector3d& start, const Eigen::Vector3d& raw_goal,
                   const geometry_msgs::Quaternion& goal_quat, const ros::Time& goal_stamp,
                   bool treat_goal_as_2d) {
    std::vector<Eigen::Vector3d> raw_path;
    double plan_ms = 0.0;
    double used_radius = policy_.robot_radius;
    std::string diag_status = "ok";
    Eigen::Vector3d resolved_goal = raw_goal;

    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) return;
      const auto t0 = std::chrono::steady_clock::now();

      // 0) Exact-XY multi-floor resolution (ClosestLayer semantics).
      const double hint_z = (std::abs(default_goal_z_) > 1e-4) ? default_goal_z_ : start.z();
      const double snap_z = std::max(max_goal_snap_z_, policy_.height_tolerance);
      const auto gres = planner_->ResolveGoal(raw_goal, snap_z, policy_, treat_goal_as_2d, hint_z);
      if (gres.ok) {
        resolved_goal = gres.resolved;
      } else if (gres.status == "blocked_surface" && lock_goal_xy_) {
        diag_status = "goal_blocked_surface";
      } else if (lock_goal_xy_) {
        diag_status = gres.status;
      } else if (treat_goal_as_2d && std::isfinite(gres.resolved.z())) {
        resolved_goal = gres.resolved;
      }

      if (diag_status == "ok") {
        // 1) Try strict nominal radius (exact resolved goal first, then optional goal region).
        if (!lock_goal_xy_ && use_goal_region_search_ && goal_region_xy_ > 0.0) {
          raw_path = planner_->PlanInGoalRegion(start, resolved_goal, goal_region_xy_, goal_region_z_, policy_);
        } else {
          raw_path = planner_->Plan(start, resolved_goal, policy_);
        }

        // 2) Optional narrow-passage fallback (guarded by allow_radius_fallback_ + vertical/XY caps).
        if (raw_path.size() < 2 && allow_radius_fallback_ && min_fallback_radius_ > 0.0) {
          auto fb = planner_->PlanWithFallback(start, resolved_goal, policy_, min_fallback_radius_, &used_radius);
          if (fb.size() >= 2) {
            const double dz = std::abs(fb.back().z() - resolved_goal.z());
            const double dxy = (fb.back().head<2>() - resolved_goal.head<2>()).norm();
            if ((max_goal_snap_z_ > 0.0 && dz > max_goal_snap_z_ + 1e-4) ||
                (lock_goal_xy_ && dxy > 0.05) ||
                (max_goal_snap_offset_ > 0.0 && dxy > max_goal_snap_offset_ + 1e-4)) {
              ROS_WARN("TGS global planner rejected fallback route (dxy=%.3fm, dz=%.3fm)", dxy, dz);
              diag_status = "goal_snap_offset_exceeded";
            } else {
              raw_path = std::move(fb);
            }
          }
        }

        // 3) Endpoint drift safety check (start & goal must match requested pose within configured guards).
        if (raw_path.size() >= 2) {
          const double start_off = (raw_path.front().head<2>() - start.head<2>()).norm();
          const double goal_off = (raw_path.back().head<2>() - resolved_goal.head<2>()).norm();
          if (max_path_start_offset_ > 0.0 && start_off > max_path_start_offset_ + 1e-4) {
            ROS_WARN("TGS global planner rejected route with start offset %.3fm > %.2fm",
                     start_off, max_path_start_offset_);
            raw_path.clear();
            diag_status = "start_offset_exceeded";
          } else if (max_goal_snap_offset_ > 0.0 && goal_off > max_goal_snap_offset_ + 1e-4) {
            ROS_WARN("TGS global planner rejected route with goal offset %.3fm > %.2fm",
                     goal_off, max_goal_snap_offset_);
            raw_path.clear();
            diag_status = "goal_offset_exceeded";
          }
        }

        if (raw_path.size() < 2 && diag_status == "ok") {
          diag_status = planner_->Diagnose(start, resolved_goal, policy_).status;
        }
      }
      plan_ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t0)
                    .count();
    }

    const ros::Time pub_stamp = ros::Time::now();
    if (raw_path.size() < 2) {
      ROS_WARN("TGS global planner failed [%s] (%.1f ms)", diag_status.c_str(), plan_ms);
      PublishEmptyPath(pub_stamp);
      PublishInteractionMarkers(&start, &resolved_goal, "NO PATH (" + diag_status + ")");
      PublishStatus("no_path", diag_status, plan_ms, 0);
      return;
    }

    const auto dense = tgs_core::SurfacePlanner::DensifyPath(raw_path, path_densify_step_);
    double total_len = 0.0;
    for (std::size_t i = 1; i < dense.size(); ++i) total_len += (dense[i] - dense[i - 1]).norm();

    nav_msgs::Path body_path_msg, support_path_msg;
    body_path_msg.header.frame_id = support_path_msg.header.frame_id = map_frame_;
    body_path_msg.header.stamp = support_path_msg.header.stamp = pub_stamp;
    body_path_msg.poses.reserve(dense.size());
    support_path_msg.poses.reserve(dense.size());

    visualization_msgs::Marker line;
    line.header = body_path_msg.header;
    line.ns = "tgs_global_path";
    line.id = 0;
    line.type = visualization_msgs::Marker::LINE_STRIP;
    line.action = visualization_msgs::Marker::ADD;
    line.pose.orientation.w = 1.0;
    line.scale.x = path_marker_width_;
    line.color.r = 1.00f; line.color.g = 0.88f; line.color.b = 0.12f; line.color.a = 0.96f;

    for (std::size_t i = 0; i < dense.size(); ++i) {
      geometry_msgs::PoseStamped ps;
      ps.header.frame_id = map_frame_;
      ps.header.stamp = (i + 1 == dense.size()) ? goal_stamp : pub_stamp;
      ps.pose.position.x = dense[i].x();
      ps.pose.position.y = dense[i].y();
      ps.pose.position.z = dense[i].z();
      if (i + 1 == dense.size()) {
        ps.pose.orientation = goal_quat;
      } else {
        const double yaw = std::atan2(dense[i + 1].y() - dense[i].y(), dense[i + 1].x() - dense[i].x());
        ps.pose.orientation.z = std::sin(0.5 * yaw);
        ps.pose.orientation.w = std::cos(0.5 * yaw);
      }
      support_path_msg.poses.push_back(ps);

      geometry_msgs::PoseStamped pb = ps;
      pb.pose.position.z = dense[i].z() + base_height_;
      body_path_msg.poses.push_back(pb);

      geometry_msgs::Point vis_pt = ps.pose.position;
      vis_pt.z += marker_z_offset_;
      line.points.push_back(vis_pt);
    }

    path_pub_.publish(body_path_msg);
    support_path_pub_.publish(support_path_msg);
    path_marker_pub_.publish(line);

    const double shift_xy = (raw_path.back().head<2>() - raw_goal.head<2>()).norm();
    const double shift_z = raw_path.back().z() - raw_goal.z();
    std::ostringstream lbl;
    lbl << std::fixed << std::setprecision(2) << total_len << " m | r=" << used_radius
        << " m | " << std::setprecision(1) << plan_ms << " ms";
    PublishInteractionMarkers(&raw_path.front(), &raw_path.back(), lbl.str());
    ROS_INFO("TGS global plan succeeded: %zu -> %zu wp, %.2f m in %.2f ms (r=%.2fm, dxy=%.3fm, dz=%.3fm)",
             raw_path.size(), dense.size(), total_len, plan_ms, used_radius, shift_xy, shift_z);
    PublishStatus("planned", "route published", plan_ms, dense.size(), used_radius, shift_xy, shift_z);
  }

  ros::NodeHandle nh_, pnh_;
  tf2_ros::Buffer tf_buffer_;
  tf2_ros::TransformListener tf_listener_;

  ros::Publisher path_pub_, support_path_pub_, path_marker_pub_, surface_pub_,
      interact_pub_, status_pub_, config_pub_, cancel_stamp_pub_;
  ros::Subscriber goal_sub_, rviz_goal_sub_, init_pose_sub_, click_sub_, clear_sub_;
  ros::ServiceServer cancel_srv_, cancel_goal_srv_, reload_srv_;

  std::string map_file_, map_frame_, robot_frame_;
  double base_height_ = 0.48;
  bool goal_z_is_base_height_ = false;
  tgs_core::PlanningPolicy policy_;
  bool allow_radius_fallback_ = false;
  double min_fallback_radius_ = 0.15;
  bool lock_goal_xy_ = true;
  bool use_goal_region_search_ = false;
  double goal_region_xy_ = 0.30;
  double goal_region_z_ = 0.16;
  double max_goal_snap_z_ = 0.25;
  double max_goal_snap_offset_ = 0.45;
  double max_path_start_offset_ = 0.35;
  double clicked_point_query_tol_ = 0.35;
  double path_densify_step_ = 0.10;
  double max_tf_age_ = 0.50;
  double max_tf_future_skew_ = 0.20;
  double tf_wait_timeout_ = 0.30;
  bool enforce_tf_freshness_ = true;
  double default_start_z_ = 0.0;
  double default_goal_z_ = 0.0;
  double contour_step_ = 0.0;
  bool prewarm_clearance_ = true;
  bool publish_surface_markers_ = true;
  double marker_z_offset_ = 0.12;
  double path_marker_width_ = 0.07;

  std::mutex mutex_;
  std::unique_ptr<tgs_core::SurfacePlanner> planner_;
  ros::Time latest_goal_stamp_, cancel_cutoff_;
  Eigen::Vector3d custom_start_ = Eigen::Vector3d::Zero();
  bool has_custom_start_ = false;
  bool click_expect_start_ = true;
};

}  // namespace

int main(int argc, char** argv) {
  ros::init(argc, argv, "tgs_global_planner_node");
  TgsGlobalPlannerNode node;
  ros::spin();
  return 0;
}
