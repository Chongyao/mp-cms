# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION ${CMAKE_VERSION}) # this file comes with cmake

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3")
  file(MAKE_DIRECTORY "/home/zcy/cpm_source_cache/Release-Clang/eigen3/79df2753a2224dc58bd679da5ec52298f9a7a7c0/Eigen3")
endif()
file(MAKE_DIRECTORY
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-build"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/tmp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/src/eigen3-populate-stamp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/src"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/src/eigen3-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/src/eigen3-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/eigen3-subbuild/eigen3-populate-prefix/src/eigen3-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
