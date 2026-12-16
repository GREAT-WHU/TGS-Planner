#include "tgs_core/surface_planner.hpp"

#include <chrono>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
  if (argc < 8) {
    std::cerr << "Usage: tgs_plan_cli <map.tgs|v4_dir> sx sy sz gx gy gz [radius=0.30]\n";
    return 1;
  }
  try {
    const auto t_load0 = std::chrono::steady_clock::now();
    auto surface = tgs_core::Surface::Load(argv[1]);
    tgs_core::SurfacePlanner planner(std::move(surface));
    tgs_core::PlanningPolicy policy;
    if (argc >= 9) policy.robot_radius = std::stod(argv[8]);
    planner.PrewarmClearance(policy);
    const double load_ms = std::chrono::duration<double, std::milli>(
                               std::chrono::steady_clock::now() - t_load0)
                               .count();

    const Eigen::Vector3d start(std::stod(argv[2]), std::stod(argv[3]), std::stod(argv[4]));
    const Eigen::Vector3d goal(std::stod(argv[5]), std::stod(argv[6]), std::stod(argv[7]));
    const auto t0 = std::chrono::steady_clock::now();
    const auto path = planner.Plan(start, goal, policy);
    const double plan_ms = std::chrono::duration<double, std::milli>(
                               std::chrono::steady_clock::now() - t0)
                               .count();

    std::cout << "load+prewarm_ms=" << load_ms << " plan_ms=" << plan_ms
              << " waypoints=" << path.size() << "\n";
    if (path.empty()) return 3;
    double len = 0.0;
    for (std::size_t i = 1; i < path.size(); ++i) len += (path[i] - path[i - 1]).norm();
    std::cout << "length_m=" << len << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 2;
  }
}
