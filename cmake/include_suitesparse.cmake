#  CPMAddPackage(
#    NAME SuiteSparse
#    GIT_REPOSITORY https://github.com/sergiud/SuiteSparse.git
#    # GIT_TAG v7.4.0
#    GIT_TAG 5.13.0-cmake.4
#    OPTIONS "WITH_CUDA OFF"
#  )


set (SUITESPARSE_ENABLE_PROJECTS  "suitesparse_config;cholmod;umfpack;spqr")
set(suitesparse_patch "${PROJECT_SOURCE_DIR}/cmake/suitesparse_expose_metis.patch")
CPMAddPackage(
   NAME SuiteSparse
   SOURCE_DIR /home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse
   PATCH_COMMAND

   # bash -c "git apply --check '${suitesparse_patch}' 2>/dev/null || (git restore . && git apply '${suitesparse_patch}')"
   # git apply --check ${suitesparse_patch} 2>/dev/null || (git restore . && git apply ${suitesparse_patch})

   # git restore . && git apply ${suitesparse_patch}

   git restore CHOLMOD/Partition/cholmod_metis_wrapper.c CHOLMOD/SuiteSparse_metis/include/metis.h CHOLMOD/SuiteSparse_metis/libmetis/frename.c CHOLMOD/SuiteSparse_metis/libmetis/meshpart.c SuiteSparse_config/CMakeLists.txt && git apply ${suitesparse_patch}
   OPTIONS
   "SUITESPARSE_USE_CUDA OFF"
   "SUITESPARSE_DEMOS OFF"
   "SUITESPARSE_ENABLE_PROJECTS=${SUITESPARSE_ENABLE_PROJECTS}"
   "CHOLMOD_PARTITION ON"
   "CHOLMOD_SUPERNODAL ON"
   "CHOLMOD_USE_OPENMP ON"
   "BUILD_SHARED_LIBS OFF"
   "BUILD_STATIC_LIBS ON"
 )
