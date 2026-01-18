# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION ${CMAKE_VERSION}) # this file comes with cmake

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "/home/zcy/cpm_source_cache/Release-Clang/fmt/95c9dba77701a3105d16bf04cd2765c7be3ab400/fmt")
  file(MAKE_DIRECTORY "/home/zcy/cpm_source_cache/Release-Clang/fmt/95c9dba77701a3105d16bf04cd2765c7be3ab400/fmt")
endif()
file(MAKE_DIRECTORY
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-build"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/tmp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/src/fmt-populate-stamp"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/src"
  "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/src/fmt-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/src/fmt-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/fmt-subbuild/fmt-populate-prefix/src/fmt-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
