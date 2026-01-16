#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "SuiteSparse::SuiteSparseConfig" for configuration "Release"
set_property(TARGET SuiteSparse::SuiteSparseConfig APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(SuiteSparse::SuiteSparseConfig PROPERTIES
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libsuitesparseconfig.so.7.8.2"
  IMPORTED_SONAME_RELEASE "libsuitesparseconfig.so.7"
  )

list(APPEND _cmake_import_check_targets SuiteSparse::SuiteSparseConfig )
list(APPEND _cmake_import_check_files_for_SuiteSparse::SuiteSparseConfig "${_IMPORT_PREFIX}/lib/libsuitesparseconfig.so.7.8.2" )

# Import target "SuiteSparse::SuiteSparseConfig_static" for configuration "Release"
set_property(TARGET SuiteSparse::SuiteSparseConfig_static APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(SuiteSparse::SuiteSparseConfig_static PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELEASE "C"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libsuitesparseconfig.a"
  )

list(APPEND _cmake_import_check_targets SuiteSparse::SuiteSparseConfig_static )
list(APPEND _cmake_import_check_files_for_SuiteSparse::SuiteSparseConfig_static "${_IMPORT_PREFIX}/lib/libsuitesparseconfig.a" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
