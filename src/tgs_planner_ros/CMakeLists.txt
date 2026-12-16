cmake_minimum_required(VERSION 3.16)
project(tgs_planner_ros VERSION 0.3.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_compile_options(-Wall -Wextra -O3)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(OpenMP)
find_package(catkin REQUIRED COMPONENTS
  tgs_core
  roscpp
  rosbag
  geometry_msgs
  nav_msgs
  sensor_msgs
  std_msgs
  std_srvs
  visualization_msgs
  tf2
  tf2_ros
  tf2_eigen
  tf2_geometry_msgs
  pcl_conversions
  pcl_ros
)

# Optional: enable native Livox CustomMsg support when livox_ros_driver2 is
# installed externally in the user's ROS 1 workspace / environment.
find_package(livox_ros_driver2 QUIET)
if(livox_ros_driver2_FOUND)
  message(STATUS "tgs_planner_ros: livox_ros_driver2 detected; enabling optional Livox CustomMsg support.")
  add_definitions(-DTGS_HAS_LIVOX_MSG=1)
else()
  message(STATUS "tgs_planner_ros: building pure standard-ROS1 PointCloud2 interface (livox_ros_driver2 not required).")
endif()

catkin_package(
  INCLUDE_DIRS include
  CATKIN_DEPENDS
    tgs_core
    roscpp rosbag geometry_msgs nav_msgs sensor_msgs std_msgs std_srvs
    visualization_msgs tf2 tf2_ros tf2_eigen tf2_geometry_msgs
    pcl_conversions pcl_ros
)

include_directories(
  include
  ${catkin_INCLUDE_DIRS}
  ${EIGEN3_INCLUDE_DIRS}
)
if(livox_ros_driver2_FOUND)
  include_directories(${livox_ros_driver2_INCLUDE_DIRS})
endif()

add_executable(tgs_global_planner_node src/tgs_global_planner_node.cpp)
add_dependencies(tgs_global_planner_node ${catkin_EXPORTED_TARGETS})
target_link_libraries(tgs_global_planner_node ${catkin_LIBRARIES})

add_executable(tgs_online_fusion_node src/tgs_online_fusion_node.cpp)
add_dependencies(tgs_online_fusion_node ${catkin_EXPORTED_TARGETS})
target_link_libraries(tgs_online_fusion_node ${catkin_LIBRARIES})

add_executable(tgs_bag_bench src/tgs_bag_bench.cpp)
add_dependencies(tgs_bag_bench ${catkin_EXPORTED_TARGETS})
target_link_libraries(tgs_bag_bench ${catkin_LIBRARIES})

install(TARGETS tgs_global_planner_node tgs_online_fusion_node tgs_bag_bench
  RUNTIME DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
)
install(DIRECTORY config launch tools
  DESTINATION ${CATKIN_PACKAGE_SHARE_DESTINATION}
)
