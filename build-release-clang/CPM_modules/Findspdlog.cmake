include("/home/zcy/workspace/projects/mp-cms-period/cmake/CPM.cmake")
CPMAddPackage("NAME;spdlog;SOURCE_DIR;/home/zcy/cpm_source_cache/Release-Clang/spdlog/25435891d500fa18cdfc40bd923333e006159907/spdlog;OPTIONS;SPDLOG_FMT_EXTERNAL ON;PATCH_COMMAND;git;restore;.;&&;git;apply;/home/zcy/workspace/projects/mp-cms-period/cmake/spdlog_disable_macro_I.patch")
set(spdlog_FOUND TRUE)