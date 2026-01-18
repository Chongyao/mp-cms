# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION ${CMAKE_VERSION}) # this file comes with cmake

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "/home/zcy/cpm_source_cache/Release-Clang/spdlog/25435891d500fa18cdfc40bd923333e006159907/spdlog")
  file(MAKE_DIRECTORY "/home/zcy/cpm_source_cache/Release-Clang/spdlog/25435891d500fa18cdfc40bd923333e006159907/spdlog")
endif()
file(MAKE_DIRECTORY
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-build"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/tmp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/src/spdlog-populate-stamp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/src"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/src/spdlog-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/src/spdlog-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/spdlog-subbuild/spdlog-populate-prefix/src/spdlog-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
