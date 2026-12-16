cmake_minimum_required(VERSION 3.16)
project(tgs_core VERSION 0.3.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(ZLIB REQUIRED)
find_package(OpenMP)

# Auto-detect ROS 2 (ament_cmake), ROS 1 (catkin), or standalone CMake build.
set(TGS_BUILD_MODE "standalone")
if(DEFINED ENV{ROS_VERSION} AND "$ENV{ROS_VERSION}" STREQUAL "2")
  find_package(ament_cmake REQUIRED)
  set(TGS_BUILD_MODE "ament")
else()
  find_package(catkin QUIET)
  if(catkin_FOUND)
    set(TGS_BUILD_MODE "catkin")
    catkin_package(
      INCLUDE_DIRS include
      LIBRARIES tgs_nav_core
    )
  else()
    find_package(ament_cmake QUIET)
    if(ament_cmake_FOUND)
      set(TGS_BUILD_MODE "ament")
    endif()
  endif()
endif()

add_library(tgs_nav_core SHARED
  src/surface.cpp
  src/surface_planner.cpp
  src/online_fusion.cpp
  src/c_api.cpp
)
target_include_directories(tgs_nav_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)
target_link_libraries(tgs_nav_core PUBLIC Eigen3::Eigen PRIVATE ZLIB::ZLIB)
if(OpenMP_CXX_FOUND)
  target_link_libraries(tgs_nav_core PRIVATE OpenMP::OpenMP_CXX)
endif()
target_compile_options(tgs_nav_core PRIVATE -Wall -Wextra -O3)

add_executable(tgs_pack_map src/tgs_pack_map.cpp)
target_link_libraries(tgs_pack_map PRIVATE tgs_nav_core)

add_executable(tgs_plan_cli src/tgs_plan_cli.cpp)
target_link_libraries(tgs_plan_cli PRIVATE tgs_nav_core)

add_executable(tgs_core_tests tests/test_tgs_core.cpp)
target_link_libraries(tgs_core_tests PRIVATE tgs_nav_core)

enable_testing()
add_test(NAME tgs_core_unit_tests COMMAND tgs_core_tests)

if(TGS_BUILD_MODE STREQUAL "catkin")
  install(TARGETS tgs_nav_core tgs_pack_map tgs_plan_cli
    ARCHIVE DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
    LIBRARY DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
    RUNTIME DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
  )
  install(DIRECTORY include/${PROJECT_NAME}/
    DESTINATION ${CATKIN_PACKAGE_INCLUDE_DESTINATION}
  )
elseif(TGS_BUILD_MODE STREQUAL "ament")
  install(TARGETS tgs_nav_core
    EXPORT export_tgs_core
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
  )
  install(TARGETS tgs_pack_map tgs_plan_cli tgs_core_tests
    DESTINATION lib/${PROJECT_NAME}
  )
  install(DIRECTORY include/
    DESTINATION include
  )
  ament_export_include_directories(include)
  ament_export_libraries(tgs_nav_core)
  ament_export_targets(export_tgs_core HAS_LIBRARY_TARGET)
  ament_export_dependencies(Eigen3)
  ament_package()
endif()
