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

#include <geometry_msgs/msg/point_stamped.hpp>
#include <geometry_msgs/msg/pose_stamped.hpp>
#include <geometry_msgs/msg/pose_with_covariance_stamped.hpp>
#include <nav_msgs/msg/path.hpp>
#include <rclcpp/rclcpp.hpp>
#include <std_msgs/msg/color_rgba.hpp>
#include <std_msgs/msg/empty.hpp>
#include <std_msgs/msg/string.hpp>
#include <tf2_ros/buffer.h>
#include <tf2_ros/transform_listener.h>
#include <visualization_msgs/msg/marker.hpp>
#include <visualization_msgs/msg/marker_array.hpp>

#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"

namespace {

bool IsFinite(const geometry_msgs::msg::Point& p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}

std_msgs::msg::ColorRGBA ElevationColor(double z, double z_min, double z_max, float alpha) {
  const double t = (z_max > z_min + 1e-4) ? std::clamp((z - z_min) / (z_max - z_min), 0.0, 1.0) : 0.5;
  std_msgs::msg::ColorRGBA c;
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

class TgsGlobalPlannerRos2Node : public rclcpp::Node {
 public:
  TgsGlobalPlannerRos2Node()
      : Node("tgs_global_planner"),
        tf_buffer_(this->get_clock()),
        tf_listener_(tf_buffer_) {
    map_file_ = declare_parameter<std::string>("map_file", "");
    map_frame_ = declare_parameter<std::string>("map_frame", "map");
    robot_frame_ = declare_parameter<std::string>("robot_frame", "base_link");
    base_height_ = declare_parameter<double>("base_height", 0.48);
    policy_.robot_radius = declare_parameter<double>("robot_radius", 0.30);
    min_fallback_radius_ = declare_parameter<double>("min_fallback_radius", 0.15);
    goal_region_xy_ = declare_parameter<double>("goal_region_xy", 0.30);
    goal_region_z_ = declare_parameter<double>("goal_region_z", 0.16);
    max_goal_snap_z_ = declare_parameter<double>("max_goal_snap_z", 0.16);
    policy_.height_tolerance = declare_parameter<double>("height_tolerance", 0.16);
    policy_.boundary_range = declare_parameter<double>("boundary_range", 0.60);
    policy_.boundary_weight = declare_parameter<double>("boundary_weight", 2.0);
    path_densify_step_ = declare_parameter<double>("path_densify_step", 0.10);
    default_start_z_ = declare_parameter<double>("default_start_z", 0.0);
    default_goal_z_ = declare_parameter<double>("default_goal_z", 0.0);
    contour_step_ = declare_parameter<double>("contour_step", 0.25);
    prewarm_clearance_ = declare_parameter<bool>("prewarm_clearance", true);

    auto latched = rclcpp::QoS(1).transient_local().reliable();
    support_path_pub_ = create_publisher<nav_msgs::msg::Path>("/tgs/path", latched);
    body_path_pub_ = create_publisher<nav_msgs::msg::Path>("/tgs/body_path", latched);
    path_marker_pub_ = create_publisher<visualization_msgs::msg::Marker>("/tgs/path_marker", latched);
    surface_pub_ = create_publisher<visualization_msgs::msg::MarkerArray>("/tgs/surface_markers", latched);
    interact_pub_ = create_publisher<visualization_msgs::msg::MarkerArray>("/tgs/interaction_markers", latched);
    status_pub_ = create_publisher<std_msgs::msg::String>("/tgs/status", latched);

    goal_pose_sub_ = create_subscription<geometry_msgs::msg::PoseStamped>(
        "/goal_pose", 4, [this](geometry_msgs::msg::PoseStamped::ConstSharedPtr m) { HandleGoal(m, true); });
    goal_sub_ = create_subscription<geometry_msgs::msg::PoseStamped>(
        "/goal", 4, [this](geometry_msgs::msg::PoseStamped::ConstSharedPtr m) { HandleGoal(m, false); });
    init_pose_sub_ = create_subscription<geometry_msgs::msg::PoseWithCovarianceStamped>(
        "/initialpose", 4, [this](geometry_msgs::msg::PoseWithCovarianceStamped::ConstSharedPtr m) { InitialPoseCallback(m); });
    click_sub_ = create_subscription<geometry_msgs::msg::PointStamped>(
        "/clicked_point", 8, [this](geometry_msgs::msg::PointStamped::ConstSharedPtr m) { ClickedPointCallback(m); });
    clear_sub_ = create_subscription<std_msgs::msg::Empty>(
        "/tgs/clear", 2, [this](std_msgs::msg::Empty::ConstSharedPtr) { ClearCallback(); });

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
    std_msgs::msg::String msg;
    msg.data = ss.str();
    status_pub_->publish(msg);
  }

  void LoadMap(const std::string& path) {
    try {
      const auto t0 = std::chrono::steady_clock::now();
      auto surf = tgs_core::Surface::Load(path, map_frame_);
      auto pl = std::make_unique<tgs_core::SurfacePlanner>(std::move(surf));
      if (prewarm_clearance_) pl->PrewarmClearance(policy_);
      const double ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t0)
                            .count();
      std::lock_guard<std::mutex> lock(mutex_);
      planner_ = std::move(pl);
      RCLCPP_INFO(get_logger(), "TGS ROS2 planner ready: %zu verts, %zu faces, %zu cells (%.1f ms) [%s]",
                  planner_->surface().vertices.size(), planner_->surface().faces.size(),
                  planner_->surface().cells.size(), ms, path.c_str());
      PublishSurfaceMarkers(*planner_);
      PublishStatus("ready", "surface map loaded");
    } catch (const std::exception& e) {
      RCLCPP_ERROR(get_logger(), "Failed to load surface '%s': %s", path.c_str(), e.what());
      PublishStatus("error", e.what());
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

    visualization_msgs::msg::MarkerArray arr;
    const auto stamp = this->now();
    auto make_marker = [&](int id, const std::string& ns, int type, double sx) {
      visualization_msgs::msg::Marker m;
      m.header.frame_id = map_frame_;
      m.header.stamp = stamp;
      m.ns = ns;
      m.id = id;
      m.type = type;
      m.action = visualization_msgs::msg::Marker::ADD;
      m.pose.orientation.w = 1.0;
      m.scale.x = sx;
      m.scale.y = (type == visualization_msgs::msg::Marker::TRIANGLE_LIST) ? sx : 0.0;
      m.scale.z = (type == visualization_msgs::msg::Marker::TRIANGLE_LIST) ? sx : 0.0;
      return m;
    };

    auto free_m = make_marker(0, "tgs_traversable", visualization_msgs::msg::Marker::TRIANGLE_LIST, 1.0);
    free_m.color.a = 0.88f;
    auto blk_m = make_marker(1, "tgs_blocked", visualization_msgs::msg::Marker::TRIANGLE_LIST, 1.0);
    blk_m.color.r = 0.92f; blk_m.color.g = 0.36f; blk_m.color.b = 0.14f; blk_m.color.a = 0.72f;
    auto contour_m = make_marker(2, "tgs_contours", visualization_msgs::msg::Marker::LINE_LIST, 0.015);
    contour_m.color.r = 0.95f; contour_m.color.g = 0.98f; contour_m.color.b = 1.0f; contour_m.color.a = 0.55f;

    const double c_step = std::max(0.05, contour_step_);
    for (const auto& f : s.faces) {
      const Eigen::Vector3d& v0 = s.vertices[f.vertices[0]];
      const Eigen::Vector3d& v1 = s.vertices[f.vertices[1]];
      const Eigen::Vector3d& v2 = s.vertices[f.vertices[2]];
      if (f.IsTraversable()) {
        for (const Eigen::Vector3d* vp : {&v0, &v1, &v2}) {
          geometry_msgs::msg::Point pt;
          pt.x = vp->x(); pt.y = vp->y(); pt.z = vp->z();
          free_m.points.push_back(pt);
          free_m.colors.push_back(ElevationColor(vp->z(), z_min, z_max, 0.88f));
        }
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
              geometry_msgs::msg::Point p0, p1;
              p0.x = hits[0].x(); p0.y = hits[0].y(); p0.z = hits[0].z() + 0.012;
              p1.x = hits[1].x(); p1.y = hits[1].y(); p1.z = hits[1].z() + 0.012;
              contour_m.points.push_back(p0);
              contour_m.points.push_back(p1);
            }
          }
        }
      } else {
        for (const Eigen::Vector3d* vp : {&v0, &v1, &v2}) {
          geometry_msgs::msg::Point pt;
          pt.x = vp->x(); pt.y = vp->y(); pt.z = vp->z();
          blk_m.points.push_back(pt);
        }
      }
    }
    if (!free_m.points.empty()) arr.markers.push_back(std::move(free_m));
    if (!blk_m.points.empty()) arr.markers.push_back(std::move(blk_m));
    if (!contour_m.points.empty()) arr.markers.push_back(std::move(contour_m));
    surface_pub_->publish(arr);
  }

  void PublishInteractionMarkers(const Eigen::Vector3d* start, const Eigen::Vector3d* goal,
                                 const std::string& label_text) {
    visualization_msgs::msg::MarkerArray arr;
    const auto stamp = this->now();
    auto del = [&](int id) {
      visualization_msgs::msg::Marker m;
      m.header.frame_id = map_frame_; m.header.stamp = stamp;
      m.ns = "tgs_endpoints"; m.id = id;
      m.action = visualization_msgs::msg::Marker::DELETE;
      return m;
    };
    if (start) {
      visualization_msgs::msg::Marker m;
      m.header.frame_id = map_frame_; m.header.stamp = stamp;
      m.ns = "tgs_endpoints"; m.id = 0; m.type = visualization_msgs::msg::Marker::SPHERE;
      m.action = visualization_msgs::msg::Marker::ADD;
      m.pose.position.x = start->x(); m.pose.position.y = start->y(); m.pose.position.z = start->z() + 0.14;
      m.pose.orientation.w = 1.0;
      m.scale.x = m.scale.y = m.scale.z = 0.24;
      m.color.r = 0.15f; m.color.g = 0.92f; m.color.b = 0.32f; m.color.a = 0.95f;
      arr.markers.push_back(m);
    } else {
      arr.markers.push_back(del(0));
    }
    if (goal) {
      visualization_msgs::msg::Marker m;
      m.header.frame_id = map_frame_; m.header.stamp = stamp;
      m.ns = "tgs_endpoints"; m.id = 1; m.type = visualization_msgs::msg::Marker::SPHERE;
      m.action = visualization_msgs::msg::Marker::ADD;
      m.pose.position.x = goal->x(); m.pose.position.y = goal->y(); m.pose.position.z = goal->z() + 0.14;
      m.pose.orientation.w = 1.0;
      m.scale.x = m.scale.y = m.scale.z = 0.24;
      m.color.r = 1.00f; m.color.g = 0.52f; m.color.b = 0.10f; m.color.a = 0.95f;
      arr.markers.push_back(m);
    } else {
      arr.markers.push_back(del(1));
    }
    if (!label_text.empty() && (goal || start)) {
      const Eigen::Vector3d& p = goal ? *goal : *start;
      visualization_msgs::msg::Marker t;
      t.header.frame_id = map_frame_; t.header.stamp = stamp;
      t.ns = "tgs_endpoints"; t.id = 2; t.type = visualization_msgs::msg::Marker::TEXT_VIEW_FACING;
      t.action = visualization_msgs::msg::Marker::ADD;
      t.pose.position.x = p.x(); t.pose.position.y = p.y(); t.pose.position.z = p.z() + 0.55;
      t.pose.orientation.w = 1.0;
      t.scale.z = 0.22;
      t.color.r = 1.0f; t.color.g = 0.98f; t.color.b = 0.85f; t.color.a = 0.95f;
      t.text = label_text;
      arr.markers.push_back(t);
    } else {
      arr.markers.push_back(del(2));
    }
    interact_pub_->publish(arr);
  }

  void PublishEmptyPath() {
    nav_msgs::msg::Path empty;
    empty.header.frame_id = map_frame_;
    empty.header.stamp = this->now();
    support_path_pub_->publish(empty);
    body_path_pub_->publish(empty);
    visualization_msgs::msg::Marker line;
    line.header = empty.header;
    line.ns = "tgs_global_path";
    line.id = 0;
    line.action = visualization_msgs::msg::Marker::DELETE;
    path_marker_pub_->publish(line);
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
    return best;
  }

  void ClearCallback() {
    std::lock_guard<std::mutex> lock(mutex_);
    has_custom_start_ = false;
    click_expect_start_ = true;
    PublishEmptyPath();
    PublishInteractionMarkers(nullptr, nullptr, "");
    PublishStatus("ready", "cleared");
  }

  void InitialPoseCallback(const geometry_msgs::msg::PoseWithCovarianceStamped::ConstSharedPtr& msg) {
    if (!msg || !IsFinite(msg->pose.pose.position)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) return;
    std::lock_guard<std::mutex> lock(mutex_);
    if (!planner_) return;
    const double z = Resolve2DHeightLocked(msg->pose.pose.position.x,
                                           msg->pose.pose.position.y, default_start_z_);
    custom_start_ = Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, z);
    has_custom_start_ = true;
    click_expect_start_ = false;
    PublishInteractionMarkers(&custom_start_, nullptr, "START set (click goal)");
    PublishStatus("waiting_for_goal", "interactive start set");
  }

  void ClickedPointCallback(const geometry_msgs::msg::PointStamped::ConstSharedPtr& msg) {
    if (!msg || !IsFinite(msg->point)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) return;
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
        PublishStatus("waiting_for_goal", "3D start selected");
      } else {
        start_to_plan = custom_start_;
        click_expect_start_ = true;
        run_plan = true;
      }
    }
    if (run_plan) {
      geometry_msgs::msg::Quaternion q;
      const double yaw = std::atan2(clicked.y() - start_to_plan.y(), clicked.x() - start_to_plan.x());
      q.z = std::sin(0.5 * yaw);
      q.w = std::cos(0.5 * yaw);
      ExecutePlan(start_to_plan, clicked, q);
    }
  }

  void HandleGoal(const geometry_msgs::msg::PoseStamped::ConstSharedPtr& msg, bool is_rviz_2d) {
    if (!msg || !IsFinite(msg->pose.position)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) return;

    Eigen::Vector3d start;
    bool have_start = false;
    try {
      const auto tf_robot = tf_buffer_.lookupTransform(map_frame_, robot_frame_, tf2::TimePointZero);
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
      PublishEmptyPath();
      PublishInteractionMarkers(nullptr, nullptr, "");
      PublishStatus("error", "no TF and no /initialpose");
      return;
    }
    double gz = msg->pose.position.z;
    if (is_rviz_2d && std::abs(gz) < 1e-4) {
      std::lock_guard<std::mutex> lock(mutex_);
      const double hint = (std::abs(default_goal_z_) > 1e-4) ? default_goal_z_ : start.z();
      gz = Resolve2DHeightLocked(msg->pose.position.x, msg->pose.position.y, hint);
    }
    ExecutePlan(start, Eigen::Vector3d(msg->pose.position.x, msg->pose.position.y, gz),
                msg->pose.orientation);
  }

  void ExecutePlan(const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
                   const geometry_msgs::msg::Quaternion& goal_quat) {
    std::vector<Eigen::Vector3d> raw_path;
    double plan_ms = 0.0;
    double used_radius = policy_.robot_radius;
    std::string diag_status = "ok";
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) return;
      const auto t0 = std::chrono::steady_clock::now();
      if (goal_region_xy_ > 0.0) {
        raw_path = planner_->PlanInGoalRegion(start, goal, goal_region_xy_, goal_region_z_, policy_);
      } else {
        raw_path = planner_->Plan(start, goal, policy_);
      }
      if (raw_path.size() < 2 && min_fallback_radius_ > 0.0) {
        auto fb = planner_->PlanWithFallback(start, goal, policy_, min_fallback_radius_, &used_radius);
        if (fb.size() >= 2 &&
            (max_goal_snap_z_ <= 0.0 || std::abs(fb.back().z() - goal.z()) <= max_goal_snap_z_ + 1e-4)) {
          raw_path = std::move(fb);
        } else if (fb.size() >= 2) {
          RCLCPP_WARN(get_logger(), "TGS ROS2 rejected fallback with excessive vertical goal shift (dz=%.3fm > %.2fm)",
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
    if (raw_path.size() < 2) {
      PublishEmptyPath();
      PublishInteractionMarkers(&start, &goal, "NO PATH (" + diag_status + ")");
      PublishStatus("no_path", diag_status, plan_ms, 0);
      return;
    }

    const auto dense = tgs_core::SurfacePlanner::DensifyPath(raw_path, path_densify_step_);
    double total_len = 0.0;
    for (std::size_t i = 1; i < dense.size(); ++i) total_len += (dense[i] - dense[i - 1]).norm();

    const auto stamp = this->now();
    nav_msgs::msg::Path sup_msg, body_msg;
    sup_msg.header.frame_id = body_msg.header.frame_id = map_frame_;
    sup_msg.header.stamp = body_msg.header.stamp = stamp;

    visualization_msgs::msg::Marker line;
    line.header = sup_msg.header;
    line.ns = "tgs_global_path";
    line.id = 0;
    line.type = visualization_msgs::msg::Marker::LINE_STRIP;
    line.action = visualization_msgs::msg::Marker::ADD;
    line.pose.orientation.w = 1.0;
    line.scale.x = 0.07;
    line.color.r = 1.00f; line.color.g = 0.88f; line.color.b = 0.12f; line.color.a = 0.96f;

    for (std::size_t i = 0; i < dense.size(); ++i) {
      geometry_msgs::msg::PoseStamped ps;
      ps.header = sup_msg.header;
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
      sup_msg.poses.push_back(ps);
      auto pb = ps;
      pb.pose.position.z = dense[i].z() + base_height_;
      body_msg.poses.push_back(pb);

      auto vp = ps.pose.position;
      vp.z += 0.12;
      line.points.push_back(vp);
    }

    support_path_pub_->publish(sup_msg);
    body_path_pub_->publish(body_msg);
    path_marker_pub_->publish(line);

    const double shift_xy = (raw_path.back().head<2>() - goal.head<2>()).norm();
    const double shift_z = raw_path.back().z() - goal.z();
    std::ostringstream lbl;
    lbl << std::fixed << std::setprecision(2) << total_len << " m | r=" << used_radius
        << " m | " << std::setprecision(1) << plan_ms << " ms";
    PublishInteractionMarkers(&raw_path.front(), &raw_path.back(), lbl.str());
    RCLCPP_INFO(get_logger(), "TGS ROS2 plan ok: %zu -> %zu wp, %.2f m in %.2f ms (r=%.2fm, dxy=%.3fm, dz=%.3fm)",
                raw_path.size(), dense.size(), total_len, plan_ms, used_radius, shift_xy, shift_z);
    PublishStatus("planned", "route published", plan_ms, dense.size(), used_radius, shift_xy, shift_z);
  }

  tf2_ros::Buffer tf_buffer_;
  tf2_ros::TransformListener tf_listener_;

  rclcpp::Publisher<nav_msgs::msg::Path>::SharedPtr support_path_pub_, body_path_pub_;
  rclcpp::Publisher<visualization_msgs::msg::Marker>::SharedPtr path_marker_pub_;
  rclcpp::Publisher<visualization_msgs::msg::MarkerArray>::SharedPtr surface_pub_, interact_pub_;
  rclcpp::Publisher<std_msgs::msg::String>::SharedPtr status_pub_;

  rclcpp::Subscription<geometry_msgs::msg::PoseStamped>::SharedPtr goal_pose_sub_, goal_sub_;
  rclcpp::Subscription<geometry_msgs::msg::PoseWithCovarianceStamped>::SharedPtr init_pose_sub_;
  rclcpp::Subscription<geometry_msgs::msg::PointStamped>::SharedPtr click_sub_;
  rclcpp::Subscription<std_msgs::msg::Empty>::SharedPtr clear_sub_;

  std::string map_file_, map_frame_, robot_frame_;
  double base_height_ = 0.48;
  tgs_core::PlanningPolicy policy_;
  double min_fallback_radius_ = 0.15;
  double goal_region_xy_ = 0.30;
  double goal_region_z_ = 0.16;
  double max_goal_snap_z_ = 0.16;
  double path_densify_step_ = 0.10;
  double default_start_z_ = 0.0;
  double default_goal_z_ = 0.0;
  double contour_step_ = 0.25;
  bool prewarm_clearance_ = true;

  std::mutex mutex_;
  std::unique_ptr<tgs_core::SurfacePlanner> planner_;
  Eigen::Vector3d custom_start_ = Eigen::Vector3d::Zero();
  bool has_custom_start_ = false;
  bool click_expect_start_ = true;
};

}  // namespace

int main(int argc, char** argv) {
  rclcpp::init(argc, argv);
  rclcpp::spin(std::make_shared<TgsGlobalPlannerRos2Node>());
  rclcpp::shutdown();
  return 0;
}
