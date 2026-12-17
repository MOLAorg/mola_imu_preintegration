# ------------------------------------------------------------------------------
#        A Modular Optimization framework for Localization and mApping
#                               (MOLA)
#
# Copyright (C) 2018-2025, Jose Luis Blanco-Claraco, contributors (AUTHORS.md)
# All rights reserved.
# Released under GNU GPL v3. See LICENSE file
# ------------------------------------------------------------------------------

# Minimum CMake vesion: limited by CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS
cmake_minimum_required(VERSION 3.22...3.31)  # Ubuntu 22.04+

# Tell CMake we'll use C++ for use in its tests/flags
project(mola_imu_preintegration LANGUAGES CXX)

# MOLA CMake scripts: "mola_xxx()"
find_package(mola_common REQUIRED)

# find CMake dependencies:
find_package(mrpt_containers REQUIRED)
find_package(mrpt_poses REQUIRED)
find_package(mrpt_obs REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE)

# Find MOLA packages:
#find_mola_package(mola-kernel)

# -----------------------
# define lib:
set(LIB_SRCS
  src/MapGravityEstimator.cpp
  src/ImuBiasTracker.cpp
  src/ImuAverager.cpp
  src/ImuInitialCalibrator.cpp
  src/ImuIntegrationParams.cpp
  src/ImuIntegrator.cpp
  src/ImuPreintegrator.cpp
  src/ImuTransformer.cpp
  src/LocalVelocityBuffer.cpp
  src/register.cpp
  src/so3_jacobians.cpp
  src/trajectory_from_buffer.cpp
)
set(LIB_PUBLIC_HDRS
  include/mola_imu_preintegration/MapGravityEstimator.h
  include/mola_imu_preintegration/ImuBiasTracker.h
  include/mola_imu_preintegration/ImuAverager.h
  include/mola_imu_preintegration/ImuInitialCalibrator.h
  include/mola_imu_preintegration/ImuIntegrationParams.h
  include/mola_imu_preintegration/ImuIntegrator.h
  include/mola_imu_preintegration/ImuPreintegrator.h
  include/mola_imu_preintegration/ImuTransformer.h
  include/mola_imu_preintegration/LocalVelocityBuffer.h
  include/mola_imu_preintegration/so3_jacobians.h
  include/mola_imu_preintegration/trajectory_from_buffer.h
)

mola_add_library(
  TARGET ${PROJECT_NAME}
  SOURCES ${LIB_SRCS} ${LIB_PUBLIC_HDRS}
  PUBLIC_LINK_LIBRARIES
    mrpt::mrpt_containers
    mrpt::mrpt_poses
    mrpt::mrpt_obs
  PRIVATE_LINK_LIBRARIES
    Eigen3::Eigen
  CMAKE_DEPENDENCIES
    mola_common
    mrpt_containers
    mrpt_poses
    mrpt_obs
)

# -----------------------
# define tests:
option(BUILD_TESTING "Build unit tests" ON)
if(BUILD_TESTING)
  enable_testing()
  add_subdirectory(tests)
endif()
