# Install script for directory: /home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config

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
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libsuitesparseconfig.so.7.8.2"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libsuitesparseconfig.so.7"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      file(RPATH_CHECK
           FILE "${file}"
           RPATH "\$ORIGIN")
    endif()
  endforeach()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib" TYPE SHARED_LIBRARY FILES
    "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/libsuitesparseconfig.so.7.8.2"
    "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/libsuitesparseconfig.so.7"
    )
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libsuitesparseconfig.so.7.8.2"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libsuitesparseconfig.so.7"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      file(RPATH_CHANGE
           FILE "${file}"
           OLD_RPATH ":::::::"
           NEW_RPATH "\$ORIGIN")
      if(CMAKE_INSTALL_DO_STRIP)
        execute_process(COMMAND "/usr/bin/strip" "${file}")
      endif()
    endif()
  endforeach()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib" TYPE SHARED_LIBRARY FILES "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/libsuitesparseconfig.so")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/suitesparse" TYPE FILE FILES "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/SuiteSparse_config.h")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib" TYPE STATIC_LIBRARY FILES "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/libsuitesparseconfig.a")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/suitesparse" TYPE FILE FILES "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/SuiteSparse_config.h")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Development" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse" TYPE FILE FILES
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparseBLAS.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparseBLAS32.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparseBLAS64.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparseLAPACK.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparsePolicy.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparseReport.cmake"
    "/home/zcy/cpm_source_cache/Release-Clang/suitesparse/513c29a16f15e11f4a7b6a5c9916740d8a93550e/SuiteSparse/SuiteSparse_config/cmake_modules/SuiteSparse__thread.cmake"
    )
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config/SuiteSparse_configTargets.cmake")
    file(DIFFERENT _cmake_export_file_changed FILES
         "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config/SuiteSparse_configTargets.cmake"
         "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/CMakeFiles/Export/03046fdaf624384fd2d3f958f353cef7/SuiteSparse_configTargets.cmake")
    if(_cmake_export_file_changed)
      file(GLOB _cmake_old_config_files "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config/SuiteSparse_configTargets-*.cmake")
      if(_cmake_old_config_files)
        string(REPLACE ";" ", " _cmake_old_config_files_text "${_cmake_old_config_files}")
        message(STATUS "Old export file \"$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config/SuiteSparse_configTargets.cmake\" will be replaced.  Removing files [${_cmake_old_config_files_text}].")
        unset(_cmake_old_config_files_text)
        file(REMOVE ${_cmake_old_config_files})
      endif()
      unset(_cmake_old_config_files)
    endif()
    unset(_cmake_export_file_changed)
  endif()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config" TYPE FILE FILES "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/CMakeFiles/Export/03046fdaf624384fd2d3f958f353cef7/SuiteSparse_configTargets.cmake")
  if(CMAKE_INSTALL_CONFIG_NAME MATCHES "^([Rr][Ee][Ll][Ee][Aa][Ss][Ee])$")
    file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config" TYPE FILE FILES "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/CMakeFiles/Export/03046fdaf624384fd2d3f958f353cef7/SuiteSparse_configTargets-release.cmake")
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/SuiteSparse_config" TYPE FILE FILES
    "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/SuiteSparse_configConfig.cmake"
    "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/SuiteSparse_configConfigVersion.cmake"
    )
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/pkgconfig" TYPE FILE FILES "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/SuiteSparse_config.pc")
endif()

string(REPLACE ";" "\n" CMAKE_INSTALL_MANIFEST_CONTENT
       "${CMAKE_INSTALL_MANIFEST_FILES}")
if(CMAKE_INSTALL_LOCAL_ONLY)
  file(WRITE "/home/zcy/workspace/projects/mp-cms/build/_deps/suitesparse-build/SuiteSparse_config/install_local_manifest.txt"
     "${CMAKE_INSTALL_MANIFEST_CONTENT}")
endif()
