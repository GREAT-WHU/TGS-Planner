// Offline C++17 rosbag regression & timing benchmark directly on Jetson Orin Nano.
// Evaluates Gate 1 (global surface planning), Gate 2 (online prior-live fusion vs
// recorded labels, drift stress, and zero false-pit audit) using real ROS1 bags.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <vector>

#ifdef TGS_HAS_LIVOX_MSG
#include <livox_ros_driver2/CustomMsg.h>
#endif
#include <nav_msgs/Odometry.h>
#include <nav_msgs/Path.h>
#include <rosbag/bag.h>
#include <rosbag/view.h>
#include <sensor_msgs/PointCloud2.h>
#include <tf2_geometry_msgs/tf2_geometry_msgs.h>
#include <tf2_msgs/TFMessage.h>
#include <tf2_ros/buffer.h>

#include "tgs_core/online_fusion.hpp"
#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"
#include "tgs_planner_ros/self_filter.hpp"

namespace {

double Percentile(std::vector<double> v, double p) {
  if (v.empty()) return 0.0;
  std::sort(v.begin(), v.end());
  const std::size_t idx = std::min(v.size() - 1, static_cast<std::size_t>(p * (v.size() - 1)));
  return v[idx];
}

struct Options {
  std::string map_path;
  std::vector<std::string> bags;
  std::string mode = "pointcloud";  // "pointcloud" (or alias "scan_cloud") or "raw_livox"
  std::string path_topic = "/tgs/body_path";
  std::string body_pose_topic = "/tgs/body_pose";
  std::string sensor_pose_topic = "/tgs/sensor_pose";
  std::string cloud_topic = "/tgs/cloud";
  std::string livox_topic = "/livox/lidar";
  double base_height = 0.48;
  double tau_obs = tgs_core::FusionConfig{}.tau_obs;
  double inject_dz = 0.0;
  double inject_pitch_deg = 0.0;
  int max_frames = std::numeric_limits<int>::max();
  int expect_frames = 0;
  bool require_labels = false;
  bool dump_disagreements = false;
  int ray_min_rays = 2;
  int ray_min_frames = 3;
  int riser_history = 2;
  bool enable_landing_handoff = true;
  bool replan_from_tgs = true;
  bool dump_zero = false;
  bool inject_pit = false;
  double pit_ahead_m = 1.6;
  double pit_radius_m = 0.35;
  double pit_depth_m = 0.45;
};

Options ParseArgs(int argc, char** argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() {
      if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
      return std::string(argv[++i]);
    };
    auto positive = [&]() {
      const auto value = next();
      std::size_t used = 0;
      const int n = std::stoi(value, &used);
      if (used != value.size() || n <= 0) throw std::runtime_error("Expected a positive count for " + a);
      return n;
    };
    if (a == "--map") opt.map_path = next();
    else if (a == "--bag") opt.bags.push_back(next());
    else if (a == "--mode") opt.mode = next();
    else if (a == "--path-topic") opt.path_topic = next();
    else if (a == "--body-pose-topic") opt.body_pose_topic = next();
    else if (a == "--sensor-pose-topic") opt.sensor_pose_topic = next();
    else if (a == "--cloud-topic") opt.cloud_topic = next();
    else if (a == "--livox-topic") opt.livox_topic = next();
    else if (a == "--base-height") opt.base_height = std::stod(next());
    else if (a == "--tau-obs") {
      const auto value = next();
      std::size_t end = 0;
      opt.tau_obs = std::stod(value, &end);
      if (end != value.size() || !(opt.tau_obs > 0.0 && opt.tau_obs <= tgs_core::FusionConfig{}.tau_p))
        throw std::runtime_error("Invalid --tau-obs in metres");
    }
    else if (a == "--inject-dz") opt.inject_dz = std::stod(next());
    else if (a == "--inject-pitch-deg") opt.inject_pitch_deg = std::stod(next());
    else if (a == "--max-frames") opt.max_frames = positive();
    else if (a == "--expect-frames") opt.expect_frames = positive();
    else if (a == "--require-labels") opt.require_labels = true;
    else if (a == "--dump-disagreements") opt.dump_disagreements = true;
    else if (a == "--ray-min-rays") opt.ray_min_rays = std::stoi(next());
    else if (a == "--ray-min-frames") opt.ray_min_frames = std::stoi(next());
    else if (a == "--riser-history") opt.riser_history = std::stoi(next());
    else if (a == "--no-landing-handoff") opt.enable_landing_handoff = false;
    else if (a == "--use-recorded-route") opt.replan_from_tgs = false;
    else if (a == "--dump-zero") opt.dump_zero = true;
    else if (a == "--inject-pit-ahead") {
      opt.inject_pit = true;
      opt.pit_ahead_m = std::stod(next());
    } else if (a == "--pit-radius") opt.pit_radius_m = std::stod(next());
    else if (a == "--pit-depth") opt.pit_depth_m = std::stod(next());
    else throw std::runtime_error("Unknown option " + a);
  }
  if (opt.mode != "pointcloud" && opt.mode != "scan_cloud" && opt.mode != "raw_livox")
    throw std::runtime_error("Unknown cloud mode " + opt.mode);
  if (opt.expect_frames > opt.max_frames)
    throw std::runtime_error("Expected frame count exceeds --max-frames");
  if (opt.require_labels && opt.mode == "raw_livox")
    throw std::runtime_error("Raw sensor packets have no recorded support labels");
  if (opt.map_path.empty() || opt.bags.empty()) {
    throw std::runtime_error(
        "Usage: tgs_bag_bench --map <map.tgs> --bag <file.bag> [--bag ...] "
        "[--mode pointcloud|raw_livox] [--path-topic /tgs/body_path] "
        "[--body-pose-topic /tgs/body_pose] [--sensor-pose-topic /tgs/sensor_pose] "
        "[--cloud-topic /tgs/cloud] [--base-height 0.48] [--inject-dz 0.0] "
        "[--inject-pitch-deg 0.0] [--tau-obs M] [--max-frames N] [--expect-frames N] [--require-labels] [--dump-disagreements]");
  }
  return opt;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const Options opt = ParseArgs(argc, argv);

    const auto t_load0 = std::chrono::steady_clock::now();
    auto surface = tgs_core::Surface::Load(opt.map_path, "map");
    tgs_core::SurfacePlanner planner(std::move(surface));
    tgs_core::PlanningPolicy pol;
    planner.PrewarmClearance(pol);
    const double load_ms = std::chrono::duration<double, std::milli>(
                               std::chrono::steady_clock::now() - t_load0)
                               .count();
    std::cout << "Loaded surface (" << planner.surface().cells.size() << " cells) + prewarm in "
              << std::fixed << std::setprecision(1) << load_ms << " ms\n";

    tgs_core::FusionConfig fcfg;
    fcfg.base_height = opt.base_height;
    fcfg.tau_obs = opt.tau_obs;
    std::cout << "Fusion tau_obs_m=" << std::setprecision(5) << fcfg.tau_obs
              << " route=" << (opt.replan_from_tgs ? "replanned" : "recorded")
              << std::setprecision(1) << "\n";
    fcfg.ray_min_rays_per_cell = opt.ray_min_rays;
    fcfg.ray_min_confirm_frames = opt.ray_min_frames;
    fcfg.riser_history_frames = opt.riser_history;
    fcfg.enable_landing_handoff = opt.enable_landing_handoff;
    tgs_core::OnlineFusionEngine engine(planner, fcfg);
    tgs_planner_ros::RobotSelfFilter self_filter;

    const double pitch_rad = opt.inject_pitch_deg * 3.14159265358979323846 / 180.0;
    const double cp = std::cos(pitch_rad), sp = std::sin(pitch_rad);

    // Collect poses, routes, TF, and clouds across provided bags in chronological order.
    tf2_ros::Buffer tf_buf(ros::Duration(3600.0));
    std::vector<std::pair<double, Eigen::Vector3d>> body_poses, sensor_poses;
    std::vector<std::pair<double, std::vector<Eigen::Vector3d>>> recorded_routes;

    for (const auto& bag_file : opt.bags) {
      rosbag::Bag bag;
      bag.open(bag_file, rosbag::bagmode::Read);
      std::vector<std::string> topics = {opt.path_topic, opt.body_pose_topic,
                                         opt.sensor_pose_topic, "/tf", "/tf_static"};
      rosbag::View view(bag, rosbag::TopicQuery(topics));
      for (const auto& m : view) {
        if (m.getTopic() == "/tf" || m.getTopic() == "/tf_static") {
          auto tfm = m.instantiate<tf2_msgs::TFMessage>();
          if (!tfm) continue;
          const bool is_static = (m.getTopic() == "/tf_static");
          for (const auto& tr : tfm->transforms) tf_buf.setTransform(tr, "bag", is_static);
        } else if (m.getTopic() == opt.path_topic) {
          auto p = m.instantiate<nav_msgs::Path>();
          if (!p || p->poses.size() < 2) continue;
          std::vector<Eigen::Vector3d> r;
          r.reserve(p->poses.size());
          for (const auto& ps : p->poses) {
            r.emplace_back(ps.pose.position.x, ps.pose.position.y,
                           ps.pose.position.z - opt.base_height);
          }
          const double t = p->header.stamp.isZero() ? m.getTime().toSec() : p->header.stamp.toSec();
          if (recorded_routes.empty() ||
              (recorded_routes.back().second.front() - r.front()).norm() > 0.05 ||
              (recorded_routes.back().second.back() - r.back()).norm() > 0.05) {
            recorded_routes.emplace_back(t, std::move(r));
          }
        } else if (m.getTopic() == opt.body_pose_topic) {
          auto o = m.instantiate<nav_msgs::Odometry>();
          if (o && o->header.frame_id == "map") {
            body_poses.emplace_back(o->header.stamp.toSec(),
                                    Eigen::Vector3d(o->pose.pose.position.x,
                                                    o->pose.pose.position.y,
                                                    o->pose.pose.position.z));
          }
        } else if (m.getTopic() == opt.sensor_pose_topic) {
          auto o = m.instantiate<nav_msgs::Odometry>();
          if (o && o->header.frame_id == "map") {
            sensor_poses.emplace_back(o->header.stamp.toSec(),
                                      Eigen::Vector3d(o->pose.pose.position.x,
                                                      o->pose.pose.position.y,
                                                      o->pose.pose.position.z));
          }
        }
      }
      bag.close();
    }

    if (recorded_routes.empty()) {
      throw std::runtime_error("No usable route on " + opt.path_topic +
                               ". Check --path-topic and include the first bag of a split recording.");
    }
    // Pose lookup relies on chronological order across split bag files.
    const auto earlier = [](const auto& a, const auto& b) { return a.first < b.first; };
    std::stable_sort(body_poses.begin(), body_poses.end(), earlier);
    std::stable_sort(sensor_poses.begin(), sensor_poses.end(), earlier);
    if (!std::is_sorted(recorded_routes.begin(), recorded_routes.end(), earlier))
      throw std::runtime_error("Pass split recordings in chronological order");

    // Gate 1: Evaluate global surface planning on every unique recorded route.
    std::vector<std::pair<double, std::vector<Eigen::Vector3d>>> active_routes;
    int planned_ok = 0;
    std::vector<double> plan_times;
    for (const auto& [rt, rpts] : recorded_routes) {
      double used_rad = pol.robot_radius;
      const auto t0 = std::chrono::steady_clock::now();
      const auto tgs_path = planner.PlanWithFallback(rpts.front(), rpts.back(), pol, 0.15, &used_rad);
      const double ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t0)
                            .count();
      plan_times.push_back(ms);
      if (tgs_path.size() >= 2) {
        ++planned_ok;
        std::cout << "  [Route] planned ok (" << tgs_path.size() << " wp, radius=" << used_rad
                  << " m, " << std::fixed << std::setprecision(1) << ms << " ms)\n";
        active_routes.emplace_back(rt, opt.replan_from_tgs ? tgs_path : rpts);
      } else {
        active_routes.emplace_back(rt, rpts);
      }
    }
    std::cout << "[Gate 1] Routes: " << planned_ok << "/" << recorded_routes.size()
              << " planned on TGS surface, median=" << Percentile(plan_times, 0.5)
              << " ms, max=" << Percentile(plan_times, 1.0) << " ms\n";

    auto nearest_pose = [](const std::vector<std::pair<double, Eigen::Vector3d>>& list,
                           double t, Eigen::Vector3d& out, double max_dt) -> bool {
      if (list.empty()) return false;
      auto it = std::lower_bound(list.begin(), list.end(), t,
                                 [](const auto& a, double v) { return a.first < v; });
      double best_dt = 1e9;
      const Eigen::Vector3d* best = nullptr;
      if (it != list.end() && std::abs(it->first - t) < best_dt) {
        best_dt = std::abs(it->first - t);
        best = &it->second;
      }
      if (it != list.begin() && std::abs((it - 1)->first - t) < best_dt) {
        best_dt = std::abs((it - 1)->first - t);
        best = &(it - 1)->second;
      }
      if (best && best_dt <= max_dt) {
        out = *best;
        return true;
      }
      return false;
    };

    // Gate 2: Replay scans & score.
    std::size_t frames = 0, total_pts = 0, old_sup = 0, new_sup = 0, common_sup = 0;
    std::size_t old_low = 0, recorded_low_as_support = 0, new_low = 0, new_obs = 0;
    std::size_t pit_frames = 0, total_pits = 0, riser_pts = 0, step_riser_pts = 0;
    std::size_t handoff_frames = 0, handoff_pts = 0, offroute_pts = 0, speckle_pts = 0;
    std::size_t zero_support_frames = 0, min_frame_support = 1000000000ULL;
    bool pit_center_set = false;
    Eigen::Vector3d pit_center = Eigen::Vector3d::Zero();
    std::map<std::string, int> mode_counts;
    std::vector<double> latencies;
    int last_route_idx = -1;
    std::size_t labeled_frames = 0, labeled_support = 0;
    double previous_stamp = -std::numeric_limits<double>::infinity();

    for (const auto& bag_file : opt.bags) {
      if (static_cast<int>(frames) >= opt.max_frames) break;
      rosbag::Bag bag;
      bag.open(bag_file, rosbag::bagmode::Read);
      const std::size_t before = frames;
      const std::string topic = (opt.mode == "raw_livox") ? opt.livox_topic : opt.cloud_topic;
      rosbag::View view(bag, rosbag::TopicQuery(std::vector<std::string>{topic}));

      for (const auto& m : view) {
        if (static_cast<int>(frames) >= opt.max_frames) break;
        double stamp = 0.0;
        Eigen::Vector3d body, sensor;
        std::vector<Eigen::Vector3d> pts;
        std::vector<std::uint8_t> rec_sup, rec_low;

        if (opt.mode == "raw_livox") {
#ifdef TGS_HAS_LIVOX_MSG
          auto cm = m.instantiate<livox_ros_driver2::CustomMsg>();
          if (!cm || cm->points.empty()) continue;
          stamp = cm->header.stamp.toSec();
          geometry_msgs::TransformStamped tf_map, tf_robot;
          std::string sframe = cm->header.frame_id;
          if (!tf_buf.canTransform("map", sframe, cm->header.stamp) &&
              tf_buf.canTransform("map", "body", cm->header.stamp)) {
            sframe = "body";
          }
          try {
            tf_map = tf_buf.lookupTransform("map", sframe, cm->header.stamp);
            tf_robot = tf_buf.lookupTransform("base_link", sframe, cm->header.stamp);
          } catch (const tf2::TransformException&) {
            continue;
          }
          tf2::Transform t_map, t_robot;
          tf2::fromMsg(tf_map.transform, t_map);
          tf2::fromMsg(tf_robot.transform, t_robot);
          const auto bm = t_map * t_robot.inverse().getOrigin();
          body = Eigen::Vector3d(bm.x(), bm.y(), bm.z());
          sensor = Eigen::Vector3d(tf_map.transform.translation.x,
                                   tf_map.transform.translation.y,
                                   tf_map.transform.translation.z);
          pts.reserve(cm->points.size());
          for (const auto& p : cm->points) {
            if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) continue;
            if (p.x == 0.0f && p.y == 0.0f && p.z == 0.0f) continue;
            if (tgs_planner_ros::IsMid360LowConfidence(p.tag)) continue;
            const tf2::Vector3 src(p.x, p.y, p.z);
            const auto bp = t_robot * src;
            if (self_filter.Contains(bp.x(), bp.y(), bp.z())) continue;
            const auto mp = t_map * src;
            if (std::hypot(mp.x() - body.x(), mp.y() - body.y()) <= 4.5 &&
                std::abs(mp.z() - body.z()) <= 2.0) {
              pts.emplace_back(mp.x(), mp.y(), mp.z());
            }
          }
#else
          std::cerr << "ERROR: --mode raw_livox requires external livox_ros_driver2 installed at build time. "
                    << "Use --mode scan_cloud for standard PointCloud2 bags.\n";
          return 2;
#endif
        } else {
          auto pc = m.instantiate<sensor_msgs::PointCloud2>();
          if (!pc || pc->width * pc->height == 0 || pc->header.frame_id != "map") continue;
          stamp = pc->header.stamp.toSec();
          if (!nearest_pose(body_poses, stamp, body, 0.06) ||
              !nearest_pose(sensor_poses, stamp, sensor, 0.06)) {
            continue;
          }
          int ox = -1, oy = -1, oz = -1, osup = -1, olow = -1;
          if (pc->is_bigendian ||
              pc->row_step < static_cast<std::size_t>(pc->width) * pc->point_step ||
              pc->data.size() < static_cast<std::size_t>(pc->height) * pc->row_step)
            throw std::runtime_error("Unsupported byte order or truncated PointCloud2 data");
          for (const auto& f : pc->fields) {
            if (f.name != "x" && f.name != "y" && f.name != "z" &&
                f.name != "support" && f.name != "low_obstacle") continue;
            if (f.count != 1 || f.datatype != sensor_msgs::PointField::FLOAT32 ||
                static_cast<std::size_t>(f.offset) + sizeof(float) > pc->point_step)
              throw std::runtime_error("Expected a scalar FLOAT32 field for " + f.name);
            if (f.name == "x") ox = f.offset;
            else if (f.name == "y") oy = f.offset;
            else if (f.name == "z") oz = f.offset;
            else if (f.name == "support") osup = f.offset;
            else if (f.name == "low_obstacle") olow = f.offset;
          }
          if (ox < 0 || oy < 0 || oz < 0) throw std::runtime_error("Missing XYZ field");
          const bool labeled = osup >= 0 && olow >= 0;
          if (!labeled && opt.require_labels)
            throw std::runtime_error("Expected support and low_obstacle labels on " + opt.cloud_topic);
          const std::size_t n = static_cast<std::size_t>(pc->width) * pc->height;
          pts.reserve(n);
          rec_sup.reserve(n);
          rec_low.reserve(n);
          for (std::size_t i = 0; i < n; ++i) {
            const auto* ptr = pc->data.data() + (i / pc->width) * pc->row_step +
                              (i % pc->width) * pc->point_step;
            float x, y, z, s = 0.0f, lo = 0.0f;
            std::memcpy(&x, ptr + ox, 4);
            std::memcpy(&y, ptr + oy, 4);
            std::memcpy(&z, ptr + oz, 4);
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) continue;
            if (osup >= 0) std::memcpy(&s, ptr + osup, 4);
            if (olow >= 0) std::memcpy(&lo, ptr + olow, 4);
            pts.emplace_back(x, y, z);
            if (labeled) {
              if (!std::isfinite(s) || !std::isfinite(lo))
                throw std::runtime_error("Non-finite recorded label");
              rec_sup.push_back(s > 0.5f ? 1 : 0);
              rec_low.push_back(lo > 0.5f ? 1 : 0);
            }
          }
        }

        if (pts.empty() || active_routes.empty()) continue;

        int r_idx = -1;
        for (int i = 0; i < static_cast<int>(active_routes.size()); ++i) {
          if (active_routes[i].first <= stamp + 0.05) r_idx = i;
        }
        if (r_idx < 0) continue;
        if (stamp < previous_stamp)
          throw std::runtime_error("Non-monotonic cloud timestamps. Check the order of split bags.");
        previous_stamp = stamp;
        if (r_idx != last_route_idx) {
          engine.SetRoute(active_routes[r_idx].second);
          last_route_idx = r_idx;
        }

        // Optional synthetic vertical/pitch drift injection around robot body.
        if (opt.inject_dz != 0.0 || opt.inject_pitch_deg != 0.0) {
          for (auto& p : pts) {
            const double dx = p.x() - body.x();
            const double dz = p.z() - body.z();
            p.x() = body.x() + cp * dx + sp * dz;
            p.z() = body.z() - sp * dx + cp * dz + opt.inject_dz;
          }
          sensor.z() += opt.inject_dz;
        }

        // Optional physically exact missing-support pit injection along real LiDAR rays
        // (anchored once at opt.pit_ahead_m ahead along the route from the first frame).
        if (opt.inject_pit) {
          if (!pit_center_set) {
            const auto& r = active_routes[r_idx].second;
            double acc = 0.0;
            pit_center = r.back();
            for (std::size_t k = 0; k + 1 < r.size(); ++k) {
              const double seg = (r[k + 1] - r[k]).head<2>().norm();
              if (acc + seg >= opt.pit_ahead_m) {
                const double t = (seg > 1e-6) ? (opt.pit_ahead_m - acc) / seg : 0.0;
                pit_center = r[k] + t * (r[k + 1] - r[k]);
                break;
              }
              acc += seg;
            }
            pit_center_set = true;
            std::cout << "  [PitInject] center=(" << std::fixed << std::setprecision(2)
                      << pit_center.x() << ", " << pit_center.y() << ", " << pit_center.z()
                      << ") r=" << opt.pit_radius_m << " depth=" << opt.pit_depth_m << "\n";
          }
          for (auto& p : pts) {
            if (std::hypot(p.x() - pit_center.x(), p.y() - pit_center.y()) <= opt.pit_radius_m &&
                std::abs(p.z() - pit_center.z()) <= 0.12) {
              const Eigen::Vector3d ray = p - sensor;
              if (ray.z() < -0.05) {
                const double target_z = pit_center.z() - opt.pit_depth_m;
                const double scale = (target_z - sensor.z()) / ray.z();
                if (scale > 1.0 && scale < 4.0) {
                  p = sensor + scale * ray;
                }
              }
            }
          }
        }

        const auto out = engine.Update(pts, body, sensor, stamp);
        ++frames;
        total_pts += pts.size();
        latencies.push_back(out.compute_ms);
        mode_counts[out.align.mode] += 1;
        riser_pts += out.riser_hits;
        step_riser_pts += static_cast<std::size_t>(out.step_link_riser_hits);
        offroute_pts += static_cast<std::size_t>(out.offroute_hits);
        speckle_pts += static_cast<std::size_t>(out.speckle_hits);
        new_low += out.low_obstacle_hits;
        new_obs += out.obstacle_hits;
        if (out.ground_hits == 0) ++zero_support_frames;
        if (static_cast<std::size_t>(out.ground_hits) < min_frame_support) {
          min_frame_support = static_cast<std::size_t>(out.ground_hits);
        }
        if (opt.dump_zero && out.ground_hits < 15) {
          std::size_t f_old_sup = 0;
          for (auto v : rec_sup) f_old_sup += v;
          std::cout << "  [LOW-SUP] f=" << frames << " body=(" << std::fixed << std::setprecision(2)
                    << body.x() << "," << body.y() << "," << body.z() << ") pts=" << pts.size()
                    << " prior=" << out.prior_hits << " gnd=" << out.ground_hits
                    << " riser=" << out.riser_hits << " old_sup=" << f_old_sup
                    << " mode=" << out.align.mode << " bz=" << std::setprecision(3) << out.align.bz
                    << " tilt=" << out.align.tilt_deg << " nonflat=" << out.on_non_flat << "\n";
        }
        if (!out.exclusions_odom.empty()) {
          ++pit_frames;
          total_pits += out.exclusions_odom.size();
        }
        if (out.landing_handoff_active) {
          ++handoff_frames;
          handoff_pts += static_cast<std::size_t>(out.landing_handoff_hits);
        }
        if (!rec_sup.empty()) {
          ++labeled_frames;
          for (std::size_t i = 0; i < pts.size(); ++i) {
            old_sup += rec_sup[i];
            new_sup += out.support_mask[i];
            labeled_support += out.support_mask[i];
            if (rec_sup[i] && out.support_mask[i]) ++common_sup;
            old_low += rec_low[i];
            if (rec_low[i] && out.support_mask[i]) {
              ++recorded_low_as_support;
              if (opt.dump_disagreements) {
                std::cout << "  [Label difference] frame=" << frames << " point=" << i
                          << " xyz=" << std::setprecision(5) << pts[i].transpose()
                          << " nonflat=" << out.on_non_flat << " alignment=" << out.align.mode << "\n";
              }
            }
          }
        } else {
          new_sup += out.ground_hits;
        }
      }
      bag.close();
      std::cout << "  [Bag] processed=" << frames - before << " cumulative=" << frames << "\n";
      if (before == frames)
        throw std::runtime_error("No synchronized frames in " + bag_file +
                                 ". Check cloud, body/sensor poses, map frame and route timestamps.");
    }

    std::cout << "[Gate 2] mode=" << opt.mode << " frames=" << frames
              << " total_pts=" << total_pts << "\n";
    std::cout << "  labeled_frames=" << labeled_frames << "/" << frames << "\n";
    if (labeled_frames == frames && labeled_frames > 0) {
      const double ret = static_cast<double>(common_sup) / static_cast<double>(std::max<std::size_t>(1, old_sup));
      const double iou = static_cast<double>(common_sup) /
                         static_cast<double>(std::max<std::size_t>(1, old_sup + labeled_support - common_sup));
      std::cout << "  support: old=" << old_sup << " new=" << labeled_support << " common=" << common_sup
                << " retained=" << std::setprecision(4);
      if (old_sup) std::cout << ret; else std::cout << "N/A";
      std::cout << " iou=" << iou
                << " zero_sup_frames=" << zero_support_frames
                << " min_frame_sup=" << (frames ? min_frame_support : 0) << "\n";
      std::cout << "  low_obstacles: old_low=" << old_low << " new_low=" << new_low
                << " recorded_low_as_support=" << recorded_low_as_support;
      if (old_low) std::cout << " disagreement_pct=" << 100.0 * recorded_low_as_support / old_low;
      else std::cout << " disagreement_pct=N/A";
      std::cout << "\n";
    } else {
      std::cout << "  recorded_label_comparison=N/A\n";
      std::cout << "  support_pts=" << new_sup << " low_obs_pts=" << new_low
                << " obs_pts=" << new_obs << " riser_pts=" << riser_pts
                << " zero_sup_frames=" << zero_support_frames
                << " min_frame_sup=" << (frames ? min_frame_support : 0) << "\n";
    }
    std::cout << "  exclusions: frames_with_pits=" << pit_frames
              << " total_cells=" << total_pits << "\n";
    std::cout << "  landing_handoff: enabled=" << (opt.enable_landing_handoff ? 1 : 0)
              << " active_frames=" << handoff_frames << " recovered_pts=" << handoff_pts
              << " | step_risers=" << step_riser_pts << " offroute_pts=" << offroute_pts
              << " speckles_filtered=" << speckle_pts << "\n";
    std::cout << "  latency_ms: p50=" << std::setprecision(3) << Percentile(latencies, 0.50)
              << " p95=" << Percentile(latencies, 0.95)
              << " max=" << Percentile(latencies, 1.00) << "\n";
    std::cout << "  align_modes:";
    for (const auto& kv : mode_counts) std::cout << " " << kv.first << "=" << kv.second;
    std::cout << "\n";
    if (!frames || planned_ok != static_cast<int>(recorded_routes.size()))
      throw std::runtime_error("Replay incomplete or at least one TGS route failed");
    if (opt.expect_frames && frames != static_cast<std::size_t>(opt.expect_frames))
      throw std::runtime_error("Expected " + std::to_string(opt.expect_frames) +
                               " processed frames, got " + std::to_string(frames));
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}
