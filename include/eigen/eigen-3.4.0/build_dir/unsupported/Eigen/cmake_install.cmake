# Install script for directory: /cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/install_dir")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "Release")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Install shared libraries without execute permission?
if(NOT DEFINED CMAKE_INSTALL_SO_NO_EXE)
  set(CMAKE_INSTALL_SO_NO_EXE "0")
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

# Set default install directory permissions.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xDevelx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/eigen3/unsupported/Eigen" TYPE FILE FILES
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/AdolcForward"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/AlignedVector3"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/ArpackSupport"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/AutoDiff"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/BVH"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/EulerAngles"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/FFT"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/IterativeSolvers"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/KroneckerProduct"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/LevenbergMarquardt"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/MatrixFunctions"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/MoreVectorization"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/MPRealSupport"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/NonLinearOptimization"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/NumericalDiff"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/OpenGLSupport"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/Polynomials"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/Skyline"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/SparseExtra"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/SpecialFunctions"
    "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/Splines"
    )
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xDevelx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/eigen3/unsupported/Eigen" TYPE DIRECTORY FILES "/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/unsupported/Eigen/src" FILES_MATCHING REGEX "/[^/]*\\.h$")
endif()

if(NOT CMAKE_INSTALL_LOCAL_ONLY)
  # Include the install script for each subdirectory.
  include("/cfs/klemming/projects/snic/heartsolver/kex/emma_isac/eigen-3.4.0/build_dir/unsupported/Eigen/CXX11/cmake_install.cmake")

endif()

