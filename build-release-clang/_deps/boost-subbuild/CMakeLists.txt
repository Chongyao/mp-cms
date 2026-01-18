# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION 4.2.1)

# Reject any attempt to use a toolchain file. We must not use one because
# we could be downloading it here. If the CMAKE_TOOLCHAIN_FILE environment
# variable is set, the cache variable will have been initialized from it.
unset(CMAKE_TOOLCHAIN_FILE CACHE)
unset(ENV{CMAKE_TOOLCHAIN_FILE})

# We name the project and the target for the ExternalProject_Add() call
# to something that will highlight to the user what we are working on if
# something goes wrong and an error message is produced.

project(boost-populate NONE)



include(ExternalProject)
ExternalProject_Add(boost-populate
                     "UPDATE_DISCONNECTED" "False" "EXTERNALPROJECT_INTERNAL_ARGUMENT_SEPARATOR" "PATCH_COMMAND" "cd" "libs/throw_exception" "&&" "git" "restore" "." "&&" "git" "apply" "/home/zcy/workspace/projects/mp-cms-period/cmake/boost_throw_exception_disable_macro_I.patch" "&&" "cd" "../type_traits" "&&" "git" "restore" "." "&&" "git" "apply" "/home/zcy/workspace/projects/mp-cms-period/cmake/boost_type_traits_disable_macro_I.patch" "&&" "cd" "../container" "&&" "git" "restore" "." "&&" "git" "apply" "/home/zcy/workspace/projects/mp-cms-period/cmake/boost_container_disable_macro_I.patch"
                    SOURCE_DIR          "/home/zcy/cpm_source_cache/Release-Clang/boost/4a70c59767bcb5da600c38a825afb3f695206111/Boost"
                    BINARY_DIR          "/home/zcy/workspace/projects/mp-cms-period/build-release-clang/_deps/boost-build"
                    CONFIGURE_COMMAND   ""
                    BUILD_COMMAND       ""
                    INSTALL_COMMAND     ""
                    TEST_COMMAND        ""
                    USES_TERMINAL_DOWNLOAD  YES
                    USES_TERMINAL_UPDATE    YES
                    USES_TERMINAL_PATCH     YES
)


