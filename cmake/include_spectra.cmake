CPMAddPackage(
  NAME spectra
  SOURCE_DIR /home/zcy/cpm_source_cache/Release-Clang/spectra/35114f793c085d2dee470fd694710c4adead523e/spectra
  # GIT_REPOSITORY "https://github.com/yixuan/spectra.git"
  # GIT_TAG "v1.0.1"
  PATCH_COMMAND
  git restore . && git apply "${PROJECT_SOURCE_DIR}/cmake/spectra_fix_eigen.patch"
  # git restore . && git apply "${PROJECT_SOURCE_DIR}/cmake/suitesparse_expose_metis.patch"

)
