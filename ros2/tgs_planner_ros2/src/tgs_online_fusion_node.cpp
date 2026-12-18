#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

#include <nav_msgs/msg/odometry.hpp>
#include <nav_msgs/msg/path.hpp>
#include <rclcpp/rclcpp.hpp>
#include <sensor_msgs/msg/point_cloud2.hpp>
#include <sensor_msgs/point_cloud2_iterator.hpp>
#include <std_msgs/msg/string.hpp>
#include <std_srvs/srv/trigger.hpp>
#include <tf2/LinearMath/Transform.h>
#include <tf2_geometry_msgs/tf2_geometry_msgs.hpp>
#include <tf2_ros/buffer.h>
#include <tf2_ros/transform_listener.h>

#include "tgs_core/online_fusion.hpp"
#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"

namespace {

class TgsOnlineFusionRos2Node : public rclcpp::Node {
 public:
  TgsOnlineFusionRos2Node()
      : Node("tgs_online_fusion"),
        tf_buffer_(this->get_clock()),
        tf_listener_(tf_buffer_) {
    map_file_ = declare_parameter<std::string>("surface_map_file", "");
    map_frame_ = declare_parameter<std::string>("map_frame", "map");
    robot_frame_ = declare_parameter<std::string>("robot_frame", "base_link");
    cloud_topic_ = declare_parameter<std::string>("cloud_topic", "/points");
    odom_topic_ = declare_parameter<std::string>("odom_topic", "/odom");
    cloud_is_registered_ = declare_parameter<bool>("cloud_is_registered", false);

    cfg_.base_height = declare_parameter<double>("base_height", 0.48);
    cfg_.route_densify_step = declare_parameter<double>("route_densify_step", 0.10);
    cfg_.route_window_half = declare_parameter<double>("route_window_half", 5.5);
    cfg_.roi_radius = declare_parameter<double>("roi_radius", 4.5);
    cfg_.roi_half_z = declare_parameter<double>("roi_half_z", 2.0);
    cfg_.corridor_lateral = declare_parameter<double>("corridor_lateral", 2.5);
    cfg_.flat_corridor_lateral = declare_parameter<double>("flat_corridor_lateral", 4.5);
    cfg_.tau_p = declare_parameter<double>("tau_p", 0.16);
    cfg_.tau_obs = declare_parameter<double>("tau_obs", 0.05);
    cfg_.low_obs_max_height = declare_parameter<double>("low_obstacle_max_height", 0.30);
    cfg_.flat_span_thresh = declare_parameter<double>("flat_span_thresh", 0.07);
    cfg_.svd_lateral_limit = declare_parameter<double>("svd_lateral_limit", 1.25);
    cfg_.r_ray = declare_parameter<double>("r_ray", 0.08);
    cfg_.ray_lip_radius = declare_parameter<double>("ray_lip_radius", 0.20);
    cfg_.ray_min_rays_per_cell = declare_parameter<int>("ray_min_rays_per_cell", 2);
    cfg_.ray_min_confirm_frames = declare_parameter<int>("ray_min_confirm_frames", 3);
    cfg_.ray_vote_window_sec = declare_parameter<double>("ray_vote_window_sec", 0.45);
    cfg_.ray_vote_gap_sec = declare_parameter<double>("ray_vote_gap_sec", 0.25);
    cfg_.enable_ray_drops = declare_parameter<bool>("enable_ray_drops", true);
    cfg_.riser_history_frames = declare_parameter<int>("riser_history_frames", 2);
    cfg_.riser_history_max_age = declare_parameter<double>("riser_history_max_age", 0.25);
    cfg_.enable_landing_handoff = declare_parameter<bool>("enable_landing_handoff", true);
    cfg_.landing_min_sectors = declare_parameter<int>("landing_min_sectors", 8);
    cfg_.landing_min_confirm_frames = declare_parameter<int>("landing_min_confirm_frames", 2);
    cfg_.landing_max_residual = declare_parameter<double>("landing_max_residual", 0.045);
    cfg_.enable_interior_bridge = declare_parameter<bool>("enable_interior_bridge", true);
    cfg_.enable_step_link_risers = declare_parameter<bool>("enable_step_link_risers", true);
    cfg_.enable_offroute_sheet_fallback = declare_parameter<bool>("enable_offroute_sheet_fallback", true);
    cfg_.enable_speckle_filter = declare_parameter<bool>("enable_speckle_filter", true);

    cfg_.align.cell_size = declare_parameter<double>("align_cell_size", 0.15);
    cfg_.align.local_radius = declare_parameter<double>("align_local_radius", 4.5);
    cfg_.align.lateral_limit = declare_parameter<double>("align_lateral_limit", 2.5);
    cfg_.align.prior_query_tolerance = declare_parameter<double>("align_prior_query_tolerance", 0.20);
    cfg_.align.max_candidate_residual = declare_parameter<double>("align_max_candidate_residual", 0.35);
    cfg_.align.max_cell_residual_spread = declare_parameter<double>("align_max_cell_residual_spread", 0.045);
    cfg_.align.max_cell_prior_spread = declare_parameter<double>("align_max_cell_prior_spread", 0.045);
    cfg_.align.inlier_threshold = declare_parameter<double>("align_inlier_threshold", 0.022);
    cfg_.align.max_abs_bz = declare_parameter<double>("align_max_abs_bz", 0.14);
    cfg_.align.max_tilt_deg = declare_parameter<double>("align_max_tilt_deg", 4.0);
    cfg_.align.min_inliers_3dof = declare_parameter<int>("align_min_inliers_3dof", 35);
    cfg_.align.min_inlier_ratio_3dof = declare_parameter<double>("align_min_inlier_ratio_3dof", 0.45);
    cfg_.align.min_cov_eig_3dof = declare_parameter<double>("align_min_cov_eig_3dof", 0.08);
    cfg_.align.max_mad_3dof = declare_parameter<double>("align_max_mad_3dof", 0.018);
    cfg_.align.min_inliers_1dof = declare_parameter<int>("align_min_inliers_1dof", 20);
    cfg_.align.ema_alpha = declare_parameter<double>("align_ema_alpha", 0.60);
    cfg_.align.deadband_bz = declare_parameter<double>("align_deadband_bz", 0.006);
    cfg_.align.deadband_grad = declare_parameter<double>("align_deadband_grad", 0.0025);
    cfg_.align.n_triplets = declare_parameter<int>("align_n_triplets", 72);

    if (!map_file_.empty()) {
      LoadSurface(map_file_);
    }

    auto sensor_qos = rclcpp::SensorDataQoS();
    auto latched = rclcpp::QoS(1).transient_local().reliable();
    cloud_pub_ = create_publisher<sensor_msgs::msg::PointCloud2>("/tgs/cloud", 5);
    obstacles_pub_ = create_publisher<sensor_msgs::msg::PointCloud2>("/tgs/obstacles", 5);
    exclusions_pub_ = create_publisher<sensor_msgs::msg::PointCloud2>("/tgs/exclusions", 5);
    ref_pub_ = create_publisher<nav_msgs::msg::Path>("/tgs/reference", 5);
    diag_pub_ = create_publisher<std_msgs::msg::String>("/tgs/fusion_diagnostics", 10);

    path_sub_ = create_subscription<nav_msgs::msg::Path>(
        "/tgs/path", latched,
        [this](nav_msgs::msg::Path::ConstSharedPtr m) { PathCallback(m); });
    odom_sub_ = create_subscription<nav_msgs::msg::Odometry>(
        odom_topic_, sensor_qos,
        [this](nav_msgs::msg::Odometry::ConstSharedPtr m) { OdomCallback(m); });
    cloud_sub_ = create_subscription<sensor_msgs::msg::PointCloud2>(
        cloud_topic_, sensor_qos,
        [this](sensor_msgs::msg::PointCloud2::ConstSharedPtr m) { CloudCallback(m); });
    reload_srv_ = create_service<std_srvs::srv::Trigger>(
        "~/reload_map",
        [this](const std::shared_ptr<std_srvs::srv::Trigger::Request>,
               std::shared_ptr<std_srvs::srv::Trigger::Response> res) {
          map_file_ = get_parameter("surface_map_file").as_string();
          const bool ok = !map_file_.empty() && LoadSurface(map_file_);
          res->success = ok;
          res->message = ok ? ("Reloaded fusion surface: " + map_file_) : "Failed to reload surface";
        });
  }

 private:
  bool LoadSurface(const std::string& path) {
    try {
      auto surf = tgs_core::Surface::Load(path, map_frame_);
      auto pl = std::make_unique<tgs_core::SurfacePlanner>(std::move(surf));
      auto eng = std::make_unique<tgs_core::OnlineFusionEngine>(*pl, cfg_);
      std::lock_guard<std::mutex> lock(mutex_);
      if (!active_route_.empty()) eng->SetRoute(active_route_);
      fusion_ = std::move(eng);
      planner_ = std::move(pl);
      RCLCPP_INFO(get_logger(), "TGS ROS2 online fusion loaded '%s' (%zu cells)",
                  path.c_str(), planner_->surface().cells.size());
      return true;
    } catch (const std::exception& e) {
      RCLCPP_ERROR(get_logger(), "Failed to load surface '%s': %s", path.c_str(), e.what());
      return false;
    }
  }

  void PathCallback(const nav_msgs::msg::Path::ConstSharedPtr& msg) {
    if (!msg) return;
    std::lock_guard<std::mutex> lock(mutex_);
    if (msg->poses.size() < 2) {
      active_route_.clear();
      if (fusion_) fusion_->SetRoute({});
      nav_msgs::msg::Path empty;
      empty.header = msg->header;
      ref_pub_->publish(empty);
      return;
    }
    std::vector<Eigen::Vector3d> route;
    route.reserve(msg->poses.size());
    for (const auto& ps : msg->poses) {
      route.emplace_back(ps.pose.position.x, ps.pose.position.y, ps.pose.position.z);
    }
    active_route_ = route;
    if (fusion_) fusion_->SetRoute(active_route_);
    RCLCPP_INFO(get_logger(), "TGS ROS2 fusion bound route with %zu waypoints", route.size());
  }

  void OdomCallback(const nav_msgs::msg::Odometry::ConstSharedPtr& msg) {
    if (!msg) return;
    std::lock_guard<std::mutex> lock(mutex_);
    last_body_ = Eigen::Vector3d(msg->pose.pose.position.x,
                                 msg->pose.pose.position.y,
                                 msg->pose.pose.position.z);
    have_odom_ = true;
  }

  void CloudCallback(const sensor_msgs::msg::PointCloud2::ConstSharedPtr& msg) {
    if (!msg || !msg->width || !msg->height || msg->is_bigendian) return;
    const std::size_t point_step = msg->point_step;
    const std::size_t row_step = msg->row_step;
    if (point_step < sizeof(float) || !row_step || msg->width > row_step / point_step ||
        msg->height > msg->data.size() / row_step) return;

    std::size_t ox = point_step, oy = point_step, oz = point_step;
    for (const auto& f : msg->fields) {
      if (f.datatype != sensor_msgs::msg::PointField::FLOAT32 || f.count != 1 ||
          f.offset > point_step - sizeof(float)) continue;
      if (f.name == "x") ox = f.offset;
      else if (f.name == "y") oy = f.offset;
      else if (f.name == "z") oz = f.offset;
    }
    if (ox == point_step || oy == point_step || oz == point_step) return;

    Eigen::Vector3d body_map, sensor_origin_map;
    tf2::Transform t_map;
    bool apply_tf = false;

    if (cloud_is_registered_ || msg->header.frame_id == map_frame_) {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!have_odom_) return;
      body_map = last_body_;
      sensor_origin_map = last_body_;
    } else {
      try {
        const auto tf_s = tf_buffer_.lookupTransform(map_frame_, msg->header.frame_id, tf2::TimePointZero);
        tf2::fromMsg(tf_s.transform, t_map);
        sensor_origin_map = Eigen::Vector3d(tf_s.transform.translation.x,
                                            tf_s.transform.translation.y,
                                            tf_s.transform.translation.z);
        apply_tf = true;
        try {
          const auto tf_b = tf_buffer_.lookupTransform(map_frame_, robot_frame_, tf2::TimePointZero);
          body_map = Eigen::Vector3d(tf_b.transform.translation.x,
                                     tf_b.transform.translation.y,
                                     tf_b.transform.translation.z);
        } catch (const tf2::TransformException&) {
          std::lock_guard<std::mutex> lock(mutex_);
          body_map = have_odom_ ? last_body_ : sensor_origin_map;
        }
      } catch (const tf2::TransformException& ex) {
        RCLCPP_WARN_THROTTLE(get_logger(), *get_clock(), 2000, "TF lookup failed: %s", ex.what());
        return;
      }
    }

    const std::size_t n = static_cast<std::size_t>(msg->width) * msg->height;
    std::vector<Eigen::Vector3d> pts;
    pts.reserve(n);
    for (std::size_t row = 0; row < msg->height; ++row) {
      const auto* row_data = msg->data.data() + row * row_step;
      for (std::size_t col = 0; col < msg->width; ++col) {
        const auto* ptr = row_data + col * point_step;
        float x, y, z;
        std::memcpy(&x, ptr + ox, sizeof(float));
        std::memcpy(&y, ptr + oy, sizeof(float));
        std::memcpy(&z, ptr + oz, sizeof(float));
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) continue;
        if (apply_tf) {
          const tf2::Vector3 mp = t_map * tf2::Vector3(x, y, z);
          pts.emplace_back(mp.x(), mp.y(), mp.z());
        } else {
          pts.emplace_back(x, y, z);
        }
      }
    }
    if (pts.empty()) return;

    tgs_core::FusionOutput out;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!fusion_ || !fusion_->HasRoute()) return;
      const double stamp_sec = static_cast<double>(msg->header.stamp.sec) +
                               static_cast<double>(msg->header.stamp.nanosec) * 1e-9;
      out = fusion_->Update(pts, body_map, sensor_origin_map, stamp_sec);
    }

    sensor_msgs::msg::PointCloud2 cmsg;
    cmsg.header.stamp = msg->header.stamp;
    cmsg.header.frame_id = map_frame_;
    sensor_msgs::PointCloud2Modifier cmod(cmsg);
    cmod.setPointCloud2Fields(5,
        "x", 1, sensor_msgs::msg::PointField::FLOAT32,
        "y", 1, sensor_msgs::msg::PointField::FLOAT32,
        "z", 1, sensor_msgs::msg::PointField::FLOAT32,
        "support", 1, sensor_msgs::msg::PointField::FLOAT32,
        "low_obstacle", 1, sensor_msgs::msg::PointField::FLOAT32);
    cmod.resize(pts.size());
    sensor_msgs::PointCloud2Iterator<float> ix(cmsg, "x"), iy(cmsg, "y"), iz(cmsg, "z"),
        isup(cmsg, "support"), ilow(cmsg, "low_obstacle");
    std::vector<Eigen::Vector3d> obs_pts;
    obs_pts.reserve(pts.size() / 2 + out.exclusions_odom.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
      *ix = static_cast<float>(pts[i].x());
      *iy = static_cast<float>(pts[i].y());
      *iz = static_cast<float>(pts[i].z());
      *isup = out.support_mask[i] ? 1.0f : 0.0f;
      *ilow = out.low_obstacle_mask[i] ? 1.0f : 0.0f;
      ++ix; ++iy; ++iz; ++isup; ++ilow;
      if (!out.support_mask[i] && !out.speckle_mask[i]) obs_pts.push_back(pts[i]);
    }
    for (const auto& q : out.exclusions_odom) obs_pts.push_back(q);
    cloud_pub_->publish(cmsg);

    auto pub_xyz = [&](const rclcpp::Publisher<sensor_msgs::msg::PointCloud2>::SharedPtr& pub,
                       const std::vector<Eigen::Vector3d>& arr) {
      sensor_msgs::msg::PointCloud2 m;
      m.header = cmsg.header;
      sensor_msgs::PointCloud2Modifier mod(m);
      mod.setPointCloud2FieldsByString(1, "xyz");
      mod.resize(arr.size());
      if (!arr.empty()) {
        sensor_msgs::PointCloud2Iterator<float> px(m, "x"), py(m, "y"), pz(m, "z");
        for (const auto& q : arr) {
          *px = static_cast<float>(q.x());
          *py = static_cast<float>(q.y());
          *pz = static_cast<float>(q.z());
          ++px; ++py; ++pz;
        }
      }
      pub->publish(m);
    };
    pub_xyz(obstacles_pub_, obs_pts);
    if (!out.exclusions_odom.empty()) pub_xyz(exclusions_pub_, out.exclusions_odom);

    if (out.reference_odom.size() >= 2) {
      nav_msgs::msg::Path rpath;
      rpath.header = cmsg.header;
      rpath.poses.reserve(out.reference_odom.size());
      for (std::size_t i = 0; i < out.reference_odom.size(); ++i) {
        geometry_msgs::msg::PoseStamped ps;
        ps.header = cmsg.header;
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
      ref_pub_->publish(rpath);
    }

    std::ostringstream ds;
    ds << std::fixed << std::setprecision(3)
       << "{\"mode\":\"" << out.align.mode << "\",\"bz\":" << out.align.bz
       << ",\"tilt_deg\":" << out.align.tilt_deg << ",\"ground\":" << out.ground_hits
       << ",\"obs\":" << out.obstacle_hits << ",\"low\":" << out.low_obstacle_hits
       << ",\"risers\":" << out.riser_hits << ",\"step_risers\":" << out.step_link_riser_hits
       << ",\"offroute\":" << out.offroute_hits << ",\"speckles\":" << out.speckle_hits
       << ",\"handoff\":" << out.landing_handoff_hits
       << ",\"pits\":" << out.exclusions_odom.size()
       << ",\"compute_ms\":" << out.compute_ms << "}";
    std_msgs::msg::String dmsg;
    dmsg.data = ds.str();
    diag_pub_->publish(dmsg);
  }

  tf2_ros::Buffer tf_buffer_;
  tf2_ros::TransformListener tf_listener_;

  rclcpp::Publisher<sensor_msgs::msg::PointCloud2>::SharedPtr cloud_pub_, obstacles_pub_, exclusions_pub_;
  rclcpp::Publisher<nav_msgs::msg::Path>::SharedPtr ref_pub_;
  rclcpp::Publisher<std_msgs::msg::String>::SharedPtr diag_pub_;
  rclcpp::Subscription<nav_msgs::msg::Path>::SharedPtr path_sub_;
  rclcpp::Subscription<nav_msgs::msg::Odometry>::SharedPtr odom_sub_;
  rclcpp::Subscription<sensor_msgs::msg::PointCloud2>::SharedPtr cloud_sub_;
  rclcpp::Service<std_srvs::srv::Trigger>::SharedPtr reload_srv_;

  std::string map_file_, map_frame_, robot_frame_, cloud_topic_, odom_topic_;
  bool cloud_is_registered_ = false;
  tgs_core::FusionConfig cfg_;
  std::unique_ptr<tgs_core::SurfacePlanner> planner_;
  std::unique_ptr<tgs_core::OnlineFusionEngine> fusion_;
  std::vector<Eigen::Vector3d> active_route_;

  std::mutex mutex_;
  Eigen::Vector3d last_body_ = Eigen::Vector3d::Zero();
  bool have_odom_ = false;
};

}  // namespace

int main(int argc, char** argv) {
  rclcpp::init(argc, argv);
  rclcpp::spin(std::make_shared<TgsOnlineFusionRos2Node>());
  rclcpp::shutdown();
  return 0;
}
