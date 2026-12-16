#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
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
#include <std_msgs/ColorRGBA.h>
#include <std_msgs/Empty.h>
#include <std_msgs/String.h>
#include <std_msgs/Time.h>
#include <std_srvs/Trigger.h>
#include <tf2_ros/transform_listener.h>
#include <visualization_msgs/Marker.h>
#include <visualization_msgs/MarkerArray.h>

#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"

namespace {

bool IsFinite(const geometry_msgs::Point& p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}

bool StampStrictlyOlder(const ros::Time& candidate, const ros::Time& reference) {
  if (candidate.isZero() || reference.isZero() || candidate >= reference) return false;
  return (reference - candidate).toSec() <= 60.0;
}

std_msgs::ColorRGBA ElevationColor(double z, double z_min, double z_max, float alpha) {
  double t = (z_max > z_min + 1e-4) ? std::clamp((z - z_min) / (z_max - z_min), 0.0, 1.0) : 0.5;
  std_msgs::ColorRGBA c;
  // Perceptual cyan -> azure -> violet gradient for instant multi-floor height readability.
  if (t < 0.5) {
    const double u = t * 2.0;
    c.r = static_cast<float>(0.08 + 0.08 * u);
    c.g = static_cast<float>(0.80 - 0.25 * u);
    c.b = static_cast<float>(0.78 + 0.18 * u);
  } else {
    const double u = (t - 0.5) * 2.0;
    c.r = static_cast<float>(0.16 + 0.52 * u);
    c.g = static_cast<float>(0.55 - 0.25 * u);
    c.b = static_cast<float>(0.96 - 0.06 * u);
  }
  c.a = alpha;
  return c;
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
    pnh_.param("min_fallback_radius", min_fallback_radius_, 0.15);
    pnh_.param("goal_region_xy", goal_region_xy_, 0.30);
    pnh_.param("goal_region_z", goal_region_z_, 0.16);
    pnh_.param("max_goal_snap_z", max_goal_snap_z_, 0.16);
    pnh_.param("height_tolerance", policy_.height_tolerance, 0.16);
    pnh_.param("boundary_range", policy_.boundary_range, 0.60);
    pnh_.param("boundary_weight", policy_.boundary_weight, 2.0);
    pnh_.param("path_densify_step", path_densify_step_, 0.10);
    pnh_.param("max_robot_tf_age", max_tf_age_, 0.50);
    pnh_.param("robot_tf_wait_timeout", tf_wait_timeout_, 0.20);
    pnh_.param("default_start_z", default_start_z_, 0.0);
    pnh_.param("default_goal_z", default_goal_z_, 0.0);
    pnh_.param("contour_step", contour_step_, 0.25);
    pnh_.param("prewarm_clearance", prewarm_clearance_, true);
    pnh_.param("publish_surface_markers", publish_surface_markers_, true);

    path_pub_ = nh_.advertise<nav_msgs::Path>("/tgs/body_path", 1, true);
    support_path_pub_ = nh_.advertise<nav_msgs::Path>("/tgs/path", 1, true);
    path_marker_pub_ = nh_.advertise<visualization_msgs::Marker>("/tgs/path_marker", 1, true);
    surface_pub_ = nh_.advertise<visualization_msgs::MarkerArray>("/tgs/surface_markers", 1, true);
    interact_pub_ = nh_.advertise<visualization_msgs::MarkerArray>("/tgs/interaction_markers", 1, true);
    status_pub_ = pnh_.advertise<std_msgs::String>("status", 1, true);
    cancel_stamp_pub_ = nh_.advertise<std_msgs::Time>("/tgs/cancel_stamp", 4, true);

    goal_sub_ = nh_.subscribe("/goal", 4, &TgsGlobalPlannerNode::GoalCallback, this);
    rviz_goal_sub_ = nh_.subscribe("/move_base_simple/goal", 4, &TgsGlobalPlannerNode::RvizGoalCallback, this);
    init_pose_sub_ = nh_.subscribe("/initialpose", 4, &TgsGlobalPlannerNode::InitialPoseCallback, this);
    click_sub_ = nh_.subscribe("/clicked_point", 8, &TgsGlobalPlannerNode::ClickedPointCallback, this);
    clear_sub_ = nh_.subscribe("/tgs/clear", 2, &TgsGlobalPlannerNode::ClearCallback, this);
    cancel_srv_ = pnh_.advertiseService("cancel", &TgsGlobalPlannerNode::CancelCallback, this);

    if (!map_file_.empty()) {
      LoadMap(map_file_);
    } else {
      PublishStatus("error", "map_file parameter is empty");
    }
  }

 private:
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
      ROS_INFO("TGS global planner ready: %zu verts, %zu faces, %zu cells, %zu links, res=%.2fm (%.1f ms) [%s]",
               planner_->surface().vertices.size(), planner_->surface().faces.size(),
               planner_->surface().cells.size(), planner_->surface().links.size(),
               planner_->surface().resolution, ms, path.c_str());
      if (publish_surface_markers_) PublishSurfaceMarkers(*planner_);
      PublishStatus("ready", "surface map loaded");
      return true;
    } catch (const std::exception& e) {
      ROS_ERROR("Failed to load TGS surface map '%s': %s", path.c_str(), e.what());
      PublishStatus("error", e.what());
      return false;
    }
  }

  void PublishSurfaceMarkers(const tgs_core::SurfacePlanner& planner) {
    const auto& s = planner.surface();
    double z_min = std::numeric_limits<double>::infinity();
    double z_max = -std::numeric_limits<double>::infinity();
    for (const auto& v : s.vertices) {
      z_min = std::min(z_min, v.z());
      z_max = std::max(z_max, v.z());
    }
    if (!std::isfinite(z_min)) { z_min = 0.0; z_max = 1.0; }

    visualization_msgs::MarkerArray arr;
    auto make_marker = [&](int id, const std::string& ns, int type, double sx) {
      visualization_msgs::Marker m;
      m.header.frame_id = map_frame_;
      m.header.stamp = ros::Time::now();
      m.ns = ns;
      m.id = id;
      m.type = type;
      m.action = visualization_msgs::Marker::ADD;
      m.pose.orientation.w = 1.0;
      m.scale.x = sx;
      m.scale.y = (type == visualization_msgs::Marker::TRIANGLE_LIST) ? sx : 0.0;
      m.scale.z = (type == visualization_msgs::Marker::TRIANGLE_LIST) ? sx : 0.0;
      return m;
    };

    auto free_m = make_marker(0, "tgs_traversable", visualization_msgs::Marker::TRIANGLE_LIST, 1.0);
    free_m.color.a = 0.88f;
    auto blk_m = make_marker(1, "tgs_blocked", visualization_msgs::Marker::TRIANGLE_LIST, 1.0);
    blk_m.color.r = 0.92f; blk_m.color.g = 0.36f; blk_m.color.b = 0.14f; blk_m.color.a = 0.72f;
    auto contour_m = make_marker(2, "tgs_contours", visualization_msgs::Marker::LINE_LIST, 0.015);
    contour_m.color.r = 0.95f; contour_m.color.g = 0.98f; contour_m.color.b = 1.0f; contour_m.color.a = 0.55f;

    const double c_step = std::max(0.05, contour_step_);
    for (const auto& f : s.faces) {
      const Eigen::Vector3d& v0 = s.vertices[f.vertices[0]];
      const Eigen::Vector3d& v1 = s.vertices[f.vertices[1]];
      const Eigen::Vector3d& v2 = s.vertices[f.vertices[2]];
      if (f.IsTraversable()) {
        for (const Eigen::Vector3d* vp : {&v0, &v1, &v2}) {
          geometry_msgs::Point pt;
          pt.x = vp->x(); pt.y = vp->y(); pt.z = vp->z();
          free_m.points.push_back(pt);
          free_m.colors.push_back(ElevationColor(vp->z(), z_min, z_max, 0.88f));
        }
        // Slice horizontal contour lines across triangle.
        const double tmin = std::min({v0.z(), v1.z(), v2.z()});
        const double tmax = std::max({v0.z(), v1.z(), v2.z()});
        if (tmax - tmin > 1e-4) {
          const int k0 = static_cast<int>(std::ceil((tmin - 0.5 * c_step) / c_step));
          const int k1 = static_cast<int>(std::floor((tmax - 0.5 * c_step) / c_step));
          const Eigen::Vector3d* vs[3] = {&v0, &v1, &v2};
          for (int k = k0; k <= k1; ++k) {
            const double level = (k + 0.5) * c_step;
            std::vector<Eigen::Vector3d> hits;
            for (int e = 0; e < 3; ++e) {
              const auto& a = *vs[e];
              const auto& b = *vs[(e + 1) % 3];
              if ((a.z() - level) * (b.z() - level) <= 0.0 && std::abs(b.z() - a.z()) > 1e-9) {
                const double u = (level - a.z()) / (b.z() - a.z());
                if (u >= 0.0 && u <= 1.0) hits.push_back(a + u * (b - a));
              }
            }
            if (hits.size() >= 2 && (hits[0] - hits[1]).norm() > 1e-4) {
              geometry_msgs::Point p0, p1;
              p0.x = hits[0].x(); p0.y = hits[0].y(); p0.z = hits[0].z() + 0.012;
              p1.x = hits[1].x(); p1.y = hits[1].y(); p1.z = hits[1].z() + 0.012;
              contour_m.points.push_back(p0);
              contour_m.points.push_back(p1);
            }
          }
        }
      } else {
        for (const Eigen::Vector3d* vp : {&v0, &v1, &v2}) {
          geometry_msgs::Point pt;
          pt.x = vp->x(); pt.y = vp->y(); pt.z = vp->z();
          blk_m.points.push_back(pt);
        }
      }
    }
    if (!free_m.points.empty()) arr.markers.push_back(std::move(free_m));
    if (!blk_m.points.empty()) arr.markers.push_back(std::move(blk_m));
    if (!contour_m.points.empty()) arr.markers.push_back(std::move(contour_m));
    surface_pub_.publish(arr);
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

  double Resolve2DHeightLocked(double x, double y, double hint_z) const {
    if (!planner_) return hint_z;
    const auto zs = planner_->QueryAllHeights(x, y);
    if (zs.empty()) return hint_z;
    if (zs.size() == 1) return zs.front();
    double best = zs.front();
    double best_dz = std::abs(best - hint_z);
    for (double z : zs) {
      if (std::abs(z - hint_z) < best_dz) {
        best_dz = std::abs(z - hint_z);
        best = z;
      }
    }
    ROS_INFO("TGS 2D click at (%.2f, %.2f) matched %zu floors; picked z=%.2f (closest to hint %.2f). "
             "Use RViz Publish Point (/clicked_point) for explicit 3D floor selection.",
             x, y, zs.size(), best, hint_z);
    return best;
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
    const double z = Resolve2DHeightLocked(msg->pose.pose.position.x,
                                           msg->pose.pose.position.y, default_start_z_);
    custom_start_ = Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, z);
    has_custom_start_ = true;
    click_expect_start_ = false;
    PublishInteractionMarkers(&custom_start_, nullptr, "START set (click goal)");
    PublishStatus("waiting_for_goal", "interactive start set via /initialpose");
    ROS_INFO("TGS interactive start set: (%.2f, %.2f, %.2f)",
             custom_start_.x(), custom_start_.y(), custom_start_.z());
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
      auto hit = planner_->Query(clicked, 0.35);
      if (hit.traversable) clicked.z() = hit.z;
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
      ExecutePlan(start_to_plan, clicked, q, ros::Time::now());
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
      const double tf_age = (ros::Time::now() - tf_robot.header.stamp).toSec();
      if (tf_age > max_tf_age_ && max_tf_age_ > 0.0) {
        ROS_WARN("TGS global planner robot TF stale (%.2fs > %.2fs)", tf_age, max_tf_age_);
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

    double gz = msg->pose.position.z - (goal_z_is_base_height_ ? base_height_ : 0.0);
    if (is_rviz_2d && std::abs(msg->pose.position.z) < 1e-4) {
      std::lock_guard<std::mutex> lock(mutex_);
      const double hint = (std::abs(default_goal_z_) > 1e-4) ? default_goal_z_ : start.z();
      gz = Resolve2DHeightLocked(msg->pose.position.x, msg->pose.position.y, hint);
    }
    const Eigen::Vector3d goal(msg->pose.position.x, msg->pose.position.y, gz);
    ExecutePlan(start, goal, msg->pose.orientation, goal_stamp);
  }

  void ExecutePlan(const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
                   const geometry_msgs::Quaternion& goal_quat, const ros::Time& goal_stamp) {
    std::vector<Eigen::Vector3d> raw_path;
    double plan_ms = 0.0;
    double used_radius = policy_.robot_radius;
    std::string diag_status = "ok";
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) return;
      const auto t0 = std::chrono::steady_clock::now();
      // 1) Try strict nominal radius (exact goal first, then optional goal region without shrinking radius).
      if (goal_region_xy_ > 0.0) {
        raw_path = planner_->PlanInGoalRegion(start, goal, goal_region_xy_, goal_region_z_, policy_);
      } else {
        raw_path = planner_->Plan(start, goal, policy_);
      }
      // 2) Graceful real-robot narrow-passage fallback if strict radius failed,
      //    guarded by max_goal_snap_z_ so goals never silently drop to another step/floor.
      if (raw_path.size() < 2 && min_fallback_radius_ > 0.0) {
        auto fb = planner_->PlanWithFallback(start, goal, policy_, min_fallback_radius_, &used_radius);
        if (fb.size() >= 2 &&
            (max_goal_snap_z_ <= 0.0 || std::abs(fb.back().z() - goal.z()) <= max_goal_snap_z_ + 1e-4)) {
          raw_path = std::move(fb);
        } else if (fb.size() >= 2) {
          ROS_WARN("TGS global planner rejected fallback route with excessive vertical goal shift (dz=%.3fm > max_goal_snap_z=%.2fm)",
                   fb.back().z() - goal.z(), max_goal_snap_z_);
          diag_status = "goal_vertical_shift_exceeded";
        }
      }
      if (raw_path.size() < 2 && diag_status == "ok") {
        diag_status = planner_->Diagnose(start, goal, policy_).status;
      }
      plan_ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t0)
                    .count();
    }

    const ros::Time pub_stamp = ros::Time::now();
    if (raw_path.size() < 2) {
      ROS_WARN("TGS global planner failed [%s] (%.1f ms)", diag_status.c_str(), plan_ms);
      PublishEmptyPath(pub_stamp);
      PublishInteractionMarkers(&start, &goal, "NO PATH (" + diag_status + ")");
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
    line.scale.x = 0.07;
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
      vis_pt.z += 0.12;
      line.points.push_back(vis_pt);
    }

    path_pub_.publish(body_path_msg);
    support_path_pub_.publish(support_path_msg);
    path_marker_pub_.publish(line);

    const double shift_xy = (raw_path.back().head<2>() - goal.head<2>()).norm();
    const double shift_z = raw_path.back().z() - goal.z();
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
      interact_pub_, status_pub_, cancel_stamp_pub_;
  ros::Subscriber goal_sub_, rviz_goal_sub_, init_pose_sub_, click_sub_, clear_sub_;
  ros::ServiceServer cancel_srv_;

  std::string map_file_, map_frame_, robot_frame_;
  double base_height_ = 0.48;
  bool goal_z_is_base_height_ = false;
  tgs_core::PlanningPolicy policy_;
  double min_fallback_radius_ = 0.15;
  double goal_region_xy_ = 0.30;
  double goal_region_z_ = 0.16;
  double max_goal_snap_z_ = 0.16;
  double path_densify_step_ = 0.10;
  double max_tf_age_ = 0.50;
  double tf_wait_timeout_ = 0.20;
  double default_start_z_ = 0.0;
  double default_goal_z_ = 0.0;
  double contour_step_ = 0.25;
  bool prewarm_clearance_ = true;
  bool publish_surface_markers_ = true;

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
