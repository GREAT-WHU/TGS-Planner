cmake_minimum_required(VERSION 3.16)
project(tgs_planner_ros2 VERSION 0.3.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

find_package(ament_cmake REQUIRED)
find_package(tgs_core REQUIRED)
find_package(rclcpp REQUIRED)
find_package(geometry_msgs REQUIRED)
find_package(nav_msgs REQUIRED)
find_package(sensor_msgs REQUIRED)
find_package(std_msgs REQUIRED)
find_package(std_srvs REQUIRED)
find_package(visualization_msgs REQUIRED)
find_package(tf2 REQUIRED)
find_package(tf2_ros REQUIRED)
find_package(tf2_geometry_msgs REQUIRED)

add_executable(tgs_global_planner_node src/tgs_global_planner_node.cpp)
ament_target_dependencies(tgs_global_planner_node
  rclcpp geometry_msgs nav_msgs std_msgs std_srvs visualization_msgs tf2 tf2_ros tf2_geometry_msgs
)
target_link_libraries(tgs_global_planner_node tgs_core::tgs_nav_core)
target_compile_options(tgs_global_planner_node PRIVATE -Wall -Wextra -O3)

add_executable(tgs_online_fusion_node src/tgs_online_fusion_node.cpp)
ament_target_dependencies(tgs_online_fusion_node
  rclcpp geometry_msgs nav_msgs sensor_msgs std_msgs std_srvs tf2 tf2_ros tf2_geometry_msgs
)
target_link_libraries(tgs_online_fusion_node tgs_core::tgs_nav_core)
target_compile_options(tgs_online_fusion_node PRIVATE -Wall -Wextra -O3)

install(TARGETS tgs_global_planner_node tgs_online_fusion_node
  DESTINATION lib/${PROJECT_NAME}
)
install(DIRECTORY launch config
  DESTINATION share/${PROJECT_NAME}
)

ament_package()
