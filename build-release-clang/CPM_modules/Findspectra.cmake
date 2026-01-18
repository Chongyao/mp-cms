include("/home/zcy/workspace/projects/mp-cms-period/cmake/CPM.cmake")
CPMAddPackage("NAME;spectra;SOURCE_DIR;/home/zcy/cpm_source_cache/Release-Clang/spectra/35114f793c085d2dee470fd694710c4adead523e/spectra;PATCH_COMMAND;git;restore;.;&&;git;apply;/home/zcy/workspace/projects/mp-cms-period/cmake/spectra_fix_eigen.patch")
set(spectra_FOUND TRUE)