cmake_minimum_required(VERSION 3.15)
project(mp-cms)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# --- CPM Setup ---
set(CPM_USE_NAMED_CACHE_DIRECTORIES ON)
if(NOT DEFINED CPM_SOURCE_CACHE)
  set(CPM_SOURCE_CACHE "/home/zcy/cpm_source_cache")
endif()
include(cmake/CPM.cmake)

# --- Compiler Flags ---
if("${CMAKE_BUILD_TYPE}" STREQUAL "Release")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native")
endif()
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

# Load dependencies
include(cmake/include_suitesparse.cmake)
include(cmake/include_eigen.cmake)
include(cmake/include_spectra.cmake)
include(cmake/include_fmt.cmake)
include(cmake/include_spdlog.cmake)
include(cmake/include_mpi.cmake)
include(cmake/include_boost.cmake)
include(cmake/include_openmp.cmake)
include(cmake/include_blas.cmake)

# --- Core Library ---
file(GLOB SRC_FILES "src/*.cpp")
# Exclude test files if any end up in src (unlikely)

add_library(mp_cms_lib STATIC ${SRC_FILES})
target_link_libraries(mp_cms_lib PUBLIC 
    Eigen3::Eigen 
    Spectra 
    SuiteSparse::CHOLMOD 
    SuiteSparse::SPQR 
    fmt::fmt 
    spdlog::spdlog 
    Boost::program_options 
    MPI::MPI_CXX 
    OpenMP::OpenMP_CXX
    ${BLAS_LIBRARIES}
    ${LAPACK_LIBRARIES}
)
target_include_directories(mp_cms_lib PUBLIC 
    src 
    ${LAPACK_INCLUDE_DIRS}
)
target_compile_definitions(mp_cms_lib PUBLIC 
    EIGEN_USE_BLAS 
    EIGEN_USE_LAPACKE
)

# --- Apps ---
file(GLOB APP_SRCS "apps/*.cpp")
foreach(APP_SRC ${APP_SRCS})
    get_filename_component(APP_NAME ${APP_SRC} NAME_WE)
    add_executable(${APP_NAME} ${APP_SRC})
    target_link_libraries(${APP_NAME} mp_cms_lib)
endforeach()

# --- Tests ---
if(EXISTS "${PROJECT_SOURCE_DIR}/tests/test_interface_modes_perf.cpp")
    add_executable(test_interface_modes_perf tests/test_interface_modes_perf.cpp)
    target_link_libraries(test_interface_modes_perf mp_cms_lib)
endif()
