#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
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
#include <std_msgs/msg/empty.hpp>
#include <std_msgs/msg/string.hpp>
#include <std_srvs/srv/trigger.hpp>
#include <tf2_ros/buffer.h>
#include <tf2_ros/transform_listener.h>
#include <visualization_msgs/msg/marker.hpp>
#include <visualization_msgs/msg/marker_array.hpp>

#include "tgs_core/surface.hpp"
#include "tgs_core/surface_markers.hpp"
#include "tgs_core/surface_planner.hpp"

namespace {

bool IsFinite(const geometry_msgs::msg::Point& p) {
  return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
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
    goal_z_is_base_height_ = declare_parameter<bool>("goal_z_is_base_height", false);

    policy_.robot_radius = declare_parameter<double>("robot_radius", 0.30);
    allow_radius_fallback_ = declare_parameter<bool>("allow_radius_fallback", false);
    min_fallback_radius_ = declare_parameter<double>("min_fallback_radius", 0.15);
    policy_.height_tolerance = declare_parameter<double>("height_tolerance", 0.16);
    policy_.boundary_range = declare_parameter<double>("boundary_range", 0.60);
    policy_.boundary_weight = declare_parameter<double>("boundary_weight", 2.0);
    policy_.max_expansions = declare_parameter<int>("max_expansions", 80000);
    policy_.time_budget_ms = declare_parameter<double>("time_budget_ms", 800.0);
    path_densify_step_ = declare_parameter<double>("path_densify_step", 0.10);

    lock_goal_xy_ = declare_parameter<bool>("lock_goal_xy", true);
    use_goal_region_search_ = declare_parameter<bool>("use_goal_region_search", false);
    goal_region_xy_ = declare_parameter<double>("goal_region_xy", 0.30);
    goal_region_z_ = declare_parameter<double>("goal_region_z", 0.16);
    max_goal_snap_z_ = declare_parameter<double>("max_goal_snap_z", 0.25);
    max_goal_snap_offset_ = declare_parameter<double>("max_goal_snap_offset", 0.45);
    max_path_start_offset_ = declare_parameter<double>("max_path_start_offset", 0.35);
    clicked_point_query_tol_ = declare_parameter<double>("clicked_point_query_tol", 0.35);
    max_tf_age_ = declare_parameter<double>("max_robot_tf_age", 0.50);
    max_tf_future_skew_ = declare_parameter<double>("max_robot_tf_future_skew", 0.20);
    enforce_tf_freshness_ = declare_parameter<bool>("enforce_tf_freshness", true);

    default_start_z_ = declare_parameter<double>("default_start_z", 0.0);
    default_goal_z_ = declare_parameter<double>("default_goal_z", 0.0);
    contour_step_ = declare_parameter<double>("contour_step", 0.0);
    prewarm_clearance_ = declare_parameter<bool>("prewarm_clearance", true);
    publish_surface_markers_ = declare_parameter<bool>("publish_surface_markers", true);
    marker_z_offset_ = declare_parameter<double>("marker_z_offset", 0.12);
    path_marker_width_ = declare_parameter<double>("path_marker_width", 0.07);

    auto latched = rclcpp::QoS(1).transient_local().reliable();
    support_path_pub_ = create_publisher<nav_msgs::msg::Path>("/tgs/path", latched);
    body_path_pub_ = create_publisher<nav_msgs::msg::Path>("/tgs/body_path", latched);
    path_marker_pub_ = create_publisher<visualization_msgs::msg::Marker>("/tgs/path_marker", latched);
    surface_pub_ = create_publisher<visualization_msgs::msg::MarkerArray>("/tgs/surface_markers", latched);
    interact_pub_ = create_publisher<visualization_msgs::msg::MarkerArray>("/tgs/interaction_markers", latched);
    status_pub_ = create_publisher<std_msgs::msg::String>("/tgs/status", latched);
    config_pub_ = create_publisher<std_msgs::msg::String>("/tgs/runtime_config", latched);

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

    cancel_srv_ = create_service<std_srvs::srv::Trigger>(
        "~/cancel_goal",
        [this](const std::shared_ptr<std_srvs::srv::Trigger::Request>,
               std::shared_ptr<std_srvs::srv::Trigger::Response> res) {
          ClearCallback();
          PublishStatus("cancelled", "goal cancelled");
          res->success = true;
          res->message = "TGS ROS2 global plan cancelled";
        });
    reload_srv_ = create_service<std_srvs::srv::Trigger>(
        "~/reload_map",
        [this](const std::shared_ptr<std_srvs::srv::Trigger::Request>,
               std::shared_ptr<std_srvs::srv::Trigger::Response> res) {
          map_file_ = get_parameter("map_file").as_string();
          const bool ok = !map_file_.empty() && LoadMap(map_file_);
          res->success = ok;
          res->message = ok ? ("Reloaded surface: " + map_file_) : "Failed to reload surface map";
        });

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
       << ",\"lock_goal_xy\":" << (lock_goal_xy_ ? "true" : "false")
       << ",\"max_goal_snap_z\":" << max_goal_snap_z_
       << ",\"max_expansions\":" << policy_.max_expansions
       << ",\"time_budget_ms\":" << policy_.time_budget_ms << "}";
    std_msgs::msg::String msg;
    msg.data = ss.str();
    config_pub_->publish(msg);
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
    std_msgs::msg::String msg;
    msg.data = ss.str();
    status_pub_->publish(msg);
  }

  bool LoadMap(const std::string& path) {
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
      if (publish_surface_markers_) PublishSurfaceMarkers(*planner_);
      PublishStatus("ready", "surface map loaded");
      return true;
    } catch (const std::exception& e) {
      RCLCPP_ERROR(get_logger(), "Failed to load surface '%s': %s", path.c_str(), e.what());
      PublishStatus("error", e.what());
      return false;
    }
  }

  void PublishSurfaceMarkers(const tgs_core::SurfacePlanner& planner) {
    surface_pub_->publish(tgs_core::MakeSurfaceMarkers<visualization_msgs::msg::MarkerArray>(
        planner.surface(), map_frame_, this->now(), contour_step_));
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
    const bool is_2d = std::abs(msg->pose.pose.position.z) < 1e-4;
    const double raw_z = is_2d ? default_start_z_ : (msg->pose.pose.position.z - base_height_);
    const auto res = planner_->ResolveGoal(
        Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, raw_z),
        std::max(max_goal_snap_z_, policy_.height_tolerance), policy_, is_2d, default_start_z_);
    has_custom_start_ = false;
    click_expect_start_ = true;
    PublishEmptyPath();
    if (!res.ok) {
      PublishInteractionMarkers(nullptr, nullptr, "");
      PublishStatus("error", "initial pose rejected: " + res.status);
      return;
    }
    custom_start_ = res.resolved;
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
      const auto res = planner_->ResolveGoal(clicked, clicked_point_query_tol_, policy_, false, clicked.z());
      if (res.ok) clicked = res.resolved;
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
      ExecutePlan(start_to_plan, clicked, q, false);
    }
  }

  void HandleGoal(const geometry_msgs::msg::PoseStamped::ConstSharedPtr& msg, bool is_rviz_2d) {
    if (!msg || !IsFinite(msg->pose.position)) return;
    if (!msg->header.frame_id.empty() && msg->header.frame_id != map_frame_) return;

    Eigen::Vector3d start;
    bool have_start = false;
    try {
      const auto tf_robot = tf_buffer_.lookupTransform(map_frame_, robot_frame_, tf2::TimePointZero);
      if (enforce_tf_freshness_ && (tf_robot.header.stamp.sec != 0 || tf_robot.header.stamp.nanosec != 0)) {
        const double tf_age = (this->now() - rclcpp::Time(tf_robot.header.stamp)).seconds();
        if ((max_tf_age_ > 0.0 && tf_age > max_tf_age_) ||
            (max_tf_future_skew_ > 0.0 && tf_age < -max_tf_future_skew_)) {
          PublishEmptyPath();
          PublishStatus("no_path", tf_age > 0 ? "robot_tf_stale" : "robot_tf_future_skew");
          return;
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
      PublishEmptyPath();
      PublishInteractionMarkers(nullptr, nullptr, "");
      PublishStatus("error", "no TF and no /initialpose");
      return;
    }
    const bool treat_as_2d = is_rviz_2d && std::abs(msg->pose.position.z) < 1e-4;
    const double gz = msg->pose.position.z - (goal_z_is_base_height_ ? base_height_ : 0.0);
    ExecutePlan(start, Eigen::Vector3d(msg->pose.position.x, msg->pose.position.y, gz),
                msg->pose.orientation, treat_as_2d);
  }

  void ExecutePlan(const Eigen::Vector3d& start, const Eigen::Vector3d& raw_goal,
                   const geometry_msgs::msg::Quaternion& goal_quat, bool treat_goal_as_2d) {
    std::vector<Eigen::Vector3d> raw_path;
    double plan_ms = 0.0;
    double used_radius = policy_.robot_radius;
    std::string diag_status = "ok";
    Eigen::Vector3d resolved_goal = raw_goal;

    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!planner_) return;
      const auto t0 = std::chrono::steady_clock::now();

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
        if (!lock_goal_xy_ && use_goal_region_search_ && goal_region_xy_ > 0.0) {
          raw_path = planner_->PlanInGoalRegion(start, resolved_goal, goal_region_xy_, goal_region_z_, policy_);
        } else {
          raw_path = planner_->Plan(start, resolved_goal, policy_);
        }
        if (raw_path.size() < 2 && allow_radius_fallback_ && min_fallback_radius_ > 0.0) {
          auto fb = planner_->PlanWithFallback(start, resolved_goal, policy_, min_fallback_radius_, &used_radius);
          if (fb.size() >= 2) {
            const double dz = std::abs(fb.back().z() - resolved_goal.z());
            const double dxy = (fb.back().head<2>() - resolved_goal.head<2>()).norm();
            if ((max_goal_snap_z_ > 0.0 && dz > max_goal_snap_z_ + 1e-4) ||
                (lock_goal_xy_ && dxy > 0.05) ||
                (max_goal_snap_offset_ > 0.0 && dxy > max_goal_snap_offset_ + 1e-4)) {
              diag_status = "goal_snap_offset_exceeded";
            } else {
              raw_path = std::move(fb);
            }
          }
        }
        if (raw_path.size() >= 2) {
          const double start_off = (raw_path.front().head<2>() - start.head<2>()).norm();
          const double goal_off = (raw_path.back().head<2>() - resolved_goal.head<2>()).norm();
          if (max_path_start_offset_ > 0.0 && start_off > max_path_start_offset_ + 1e-4) {
            raw_path.clear();
            diag_status = "start_offset_exceeded";
          } else if (max_goal_snap_offset_ > 0.0 && goal_off > max_goal_snap_offset_ + 1e-4) {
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

    if (raw_path.size() < 2) {
      PublishEmptyPath();
      PublishInteractionMarkers(&start, &resolved_goal, "NO PATH (" + diag_status + ")");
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
    line.scale.x = path_marker_width_;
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
      vp.z += marker_z_offset_;
      line.points.push_back(vp);
    }

    support_path_pub_->publish(sup_msg);
    body_path_pub_->publish(body_msg);
    path_marker_pub_->publish(line);

    const double shift_xy = (raw_path.back().head<2>() - raw_goal.head<2>()).norm();
    const double shift_z = raw_path.back().z() - raw_goal.z();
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
  rclcpp::Publisher<std_msgs::msg::String>::SharedPtr status_pub_, config_pub_;

  rclcpp::Subscription<geometry_msgs::msg::PoseStamped>::SharedPtr goal_pose_sub_, goal_sub_;
  rclcpp::Subscription<geometry_msgs::msg::PoseWithCovarianceStamped>::SharedPtr init_pose_sub_;
  rclcpp::Subscription<geometry_msgs::msg::PointStamped>::SharedPtr click_sub_;
  rclcpp::Subscription<std_msgs::msg::Empty>::SharedPtr clear_sub_;
  rclcpp::Service<std_srvs::srv::Trigger>::SharedPtr cancel_srv_, reload_srv_;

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
