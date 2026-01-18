# Install script for directory: /home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/usr/local")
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

# Set path to fallback-tool for dependency-resolution.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/llvm-objdump")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Devel" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/eigen3/unsupported/Eigen" TYPE FILE FILES
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/AdolcForward"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/AlignedVector3"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/ArpackSupport"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/AutoDiff"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/BVH"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/EulerAngles"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/FFT"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/IterativeSolvers"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/KroneckerProduct"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/LevenbergMarquardt"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/MatrixFunctions"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/MoreVectorization"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/MPRealSupport"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/NonLinearOptimization"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/NumericalDiff"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/OpenGLSupport"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/Polynomials"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/Skyline"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/SparseExtra"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/SpecialFunctions"
    "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/Splines"
    )
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Devel" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/eigen3/unsupported/Eigen" TYPE DIRECTORY FILES "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3/unsupported/Eigen/src" FILES_MATCHING REGEX "/[^/]*\\.h$")
endif()

if(NOT CMAKE_INSTALL_LOCAL_ONLY)
  # Include the install script for each subdirectory.
  include("/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-build/unsupported/Eigen/CXX11/cmake_install.cmake")

endif()

string(REPLACE ";" "\n" CMAKE_INSTALL_MANIFEST_CONTENT
       "${CMAKE_INSTALL_MANIFEST_FILES}")
if(CMAKE_INSTALL_LOCAL_ONLY)
  file(WRITE "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-build/unsupported/Eigen/install_local_manifest.txt"
     "${CMAKE_INSTALL_MANIFEST_CONTENT}")
endif()
