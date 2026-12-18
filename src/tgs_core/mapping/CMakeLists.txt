cmake_minimum_required(VERSION 3.16)
project(TGSPlanner VERSION 0.3.0 LANGUAGES C CXX)

if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
  message(FATAL_ERROR "This release supports Linux (including WSL2); the query backend uses POSIX APIs.")
endif()
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_INSTALL_RPATH "$ORIGIN;$ORIGIN/../lib")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH FALSE)
include(CTest)
include(GNUInstallDirs)
find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(OpenMP REQUIRED)
find_package(Threads REQUIRED)
find_package(OpenSSL REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(JSONCPP REQUIRED IMPORTED_TARGET jsoncpp)
pkg_check_modules(LIBZIP REQUIRED IMPORTED_TARGET libzip)
find_package(PCL 1.10 REQUIRED COMPONENTS common search kdtree)
if(BUILD_TESTING)
  # Match the interpreter used by the CLI, including user-site NumPy on Jetson.
  if(NOT Python3_EXECUTABLE)
    find_program(TGS_PYTHON NAMES python3)
    set(Python3_EXECUTABLE "${TGS_PYTHON}")
  endif()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  execute_process(COMMAND "${Python3_EXECUTABLE}" -c "import numpy"
                  RESULT_VARIABLE numpy_status)
  if(NOT numpy_status EQUAL 0)
    message(FATAL_ERROR "NumPy is required for tests. Set Python3_EXECUTABLE to a Python with NumPy.")
  endif()
endif()

if(DEFINED ENV{TGS_DEPS_PREFIX})
  set(TGS_MAPPER_DEPS "$ENV{TGS_DEPS_PREFIX}")
else()
  set(TGS_MAPPER_DEPS "$ENV{HOME}/.local/tgs-deps/geos-3.13.1-qhull-2019.1")
endif()
list(PREPEND CMAKE_PREFIX_PATH "${TGS_MAPPER_DEPS}")

# The ARM64 reference uses Eigen 3.3.7. Different SVD rounding in 3.4
# can reorder edge candidates on nearly coplanar surfaces.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$")
  set(TGS_ARM_EIGEN "${TGS_MAPPER_DEPS}/include/eigen-3.3.7")
  if(EXISTS "${TGS_ARM_EIGEN}/Eigen/Core")
    # The mapper is a separate CMake project. ROS and the navigation core
    # continue to use the system Eigen installation.
    include_directories(BEFORE "${TGS_ARM_EIGEN}")
  elseif(NOT Eigen3_VERSION VERSION_EQUAL "3.3.7")
    message(FATAL_ERROR "ARM64 mapping requires Eigen 3.3.7. Run bash tools/setup_mapper_deps.sh.")
  endif()
endif()
find_package(GEOS 3.13.1 EXACT CONFIG REQUIRED)
find_path(TGS_QHULL_INCLUDE NAMES libqhull_r/qhull_ra.h)
find_library(TGS_QHULL_LIB NAMES qhull_r)
if(NOT TGS_QHULL_INCLUDE OR NOT TGS_QHULL_LIB)
  message(FATAL_ERROR "Reentrant Qhull is required. Run tools/setup_mapper_deps.sh or set TGS_DEPS_PREFIX.")
endif()

include(cmake/Sources.cmake)
set(TGS_INCLUDE_DIRS
  "${CMAKE_CURRENT_SOURCE_DIR}/src/internal/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/internal"
  "${CMAKE_CURRENT_SOURCE_DIR}/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/common"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/surface")

add_library(tgs_target_search SHARED src/search/target_search.cpp)
add_library(tgs_core SHARED ${TGS_CORE_SOURCES})
target_include_directories(tgs_core PUBLIC include PRIVATE ${TGS_QHULL_INCLUDE})
target_link_libraries(tgs_core PRIVATE ${TGS_QHULL_LIB} PkgConfig::LIBZIP Eigen3::Eigen OpenMP::OpenMP_CXX)
set_source_files_properties(src/common/hybrid_normals.cpp PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")

add_library(tgs_global SHARED ${TGS_GLOBAL_SOURCES})
target_include_directories(tgs_global PUBLIC ${TGS_INCLUDE_DIRS})
target_link_libraries(tgs_global PUBLIC tgs_core GEOS::geos_c PkgConfig::JSONCPP PRIVATE GEOS::geos tgs_target_search Threads::Threads)
target_compile_options(tgs_global PRIVATE -ffp-contract=off)
add_library(tgs_inputs SHARED src/common/input_preparation.cpp src/common/role_cloud.cpp)
target_include_directories(tgs_inputs PUBLIC include PRIVATE ${PCL_INCLUDE_DIRS})
target_link_libraries(tgs_inputs PUBLIC tgs_global PRIVATE ${PCL_LIBRARIES} Eigen3::Eigen OpenMP::OpenMP_CXX OpenSSL::Crypto)
add_library(tgs_mapping SHARED ${TGS_MAPPING_SOURCES})
target_include_directories(tgs_mapping PUBLIC ${TGS_INCLUDE_DIRS})
target_link_libraries(tgs_mapping PUBLIC tgs_inputs PRIVATE Eigen3::Eigen Threads::Threads)
target_compile_options(tgs_mapping PRIVATE -ffp-contract=off)


# Install mapping libraries and CLI executables.
install(TARGETS tgs_mapping tgs_inputs tgs_global tgs_core
  tgs_target_search LIBRARY DESTINATION lib)
install(DIRECTORY include/ DESTINATION include)
install(DIRECTORY src/internal/include/ DESTINATION include)
install(FILES LICENSE THIRD_PARTY_NOTICES.md DESTINATION share/tgs-planner)
install(DIRECTORY docs/ DESTINATION share/tgs-planner/docs)

# Trajectory-guided continuous multi-level surface mapper (tgs_build).
set(TGS_CONTINUOUS_SOURCES
  src/continuous/occupancy/trajectory_labels.cpp
  src/surface_builder/trajectory_ground.cpp
  src/surface_builder/common/topology.cpp
  src/surface_builder/common/canonical_walk.cpp
  src/continuous/stair/main.cpp
  src/continuous/keyframe/keyframe_walk.cpp
  src/continuous/field/mesh.cpp
  src/continuous/field/label_mesh.cpp
  src/continuous/field/io.cpp
  src/continuous/field/finite_measured_domain.cpp
  src/continuous/field/partial_domain_mesh.cpp
  src/continuous/field/finite_domain_raster.cpp
  src/continuous/field/observed_models.cpp
  src/continuous/field/verified_ground_evidence.cpp
  src/continuous/field/finite_domain_boundary_compress.cpp
  src/surface_builder/common/domain_output_precision.cpp
  src/continuous/field/field_authority.cpp
  src/continuous/field/same_surface_gaps.cpp
  src/common/pcd_io.cpp
)
add_executable(tgs_build ${TGS_CONTINUOUS_SOURCES})
set_target_properties(tgs_build PROPERTIES CXX_STANDARD 17)
target_include_directories(tgs_build PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/src/surface_builder"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/surface_builder/common"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/occupancy"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/trajectory"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/conforming"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/lifetime"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/identity"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/stair"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/continuous/static"
  ${TGS_INCLUDE_DIRS})
target_compile_definitions(tgs_build PRIVATE
  TGS_RELEASE_VERSION="${PROJECT_VERSION}" TGS_MAPPING_VARIANT="v4")
target_compile_options(tgs_build PRIVATE -ffp-contract=off)
target_link_libraries(tgs_build PRIVATE tgs_mapping tgs_inputs tgs_global tgs_core
  OpenMP::OpenMP_CXX Eigen3::Eigen PkgConfig::JSONCPP PkgConfig::LIBZIP)
install(TARGETS tgs_build RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_test(NAME bag_import COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bag_import.py")
  add_test(NAME mapping_guards COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mapping_guards.py" "$<TARGET_FILE:tgs_build>")
  add_test(NAME current_cli COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.py" "$<TARGET_FILE:tgs_build>" "${PROJECT_VERSION}")
  add_test(NAME portable_native_contract COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_native_contract.py" "$<TARGET_FILE:tgs_build>")
  add_test(NAME synthetic_source_parity COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/tools/run_smoke.py" --binary "$<TARGET_FILE:tgs_build>"
    --variant "v4" --output "${CMAKE_CURRENT_BINARY_DIR}/smoke-output" --new-attempt)
  set_tests_properties(synthetic_source_parity PROPERTIES TIMEOUT 240 RUN_SERIAL TRUE)
endif()
