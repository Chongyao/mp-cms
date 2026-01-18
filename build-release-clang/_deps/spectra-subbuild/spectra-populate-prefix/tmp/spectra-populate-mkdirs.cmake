# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION ${CMAKE_VERSION}) # this file comes with cmake

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "/home/zcy/cpm_source_cache/Release-Clang/spectra/35114f793c085d2dee470fd694710c4adead523e/spectra")
  file(MAKE_DIRECTORY "/home/zcy/cpm_source_cache/Release-Clang/spectra/35114f793c085d2dee470fd694710c4adead523e/spectra")
endif()
file(MAKE_DIRECTORY
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-build"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/tmp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/src/spectra-populate-stamp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/src"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/src/spectra-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/src/spectra-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spectra-subbuild/spectra-populate-prefix/src/spectra-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
