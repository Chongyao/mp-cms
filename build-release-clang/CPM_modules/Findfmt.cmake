include("/home/zcy/workspace/projects/mp-cms-period/cmake/CPM.cmake")
CPMAddPackage("NAME;fmt;SOURCE_DIR;/home/zcy/cpm_source_cache/Release-Clang/fmt/95c9dba77701a3105d16bf04cd2765c7be3ab400/fmt;PATCH_COMMAND;git;restore;.;&&;git;apply;/home/zcy/workspace/projects/mp-cms-period/cmake/fmt_disable_macro_I.patch")
set(fmt_FOUND TRUE)