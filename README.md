# MP-CMS (Matrix Pencil Component Mode Synthesis)

This project implements a Component Mode Synthesis (CMS) framework enhanced with the Matrix Pencil method for efficient model reduction and simulation of large-scale physical systems.

## Features

*   **Component Mode Synthesis (CMS)**: Efficiently reduces the dimensionality of large finite element models.
*   **Matrix Pencil Method**: Advanced modal analysis techniques.
*   **High Performance**: Utilizes sparse matrix operations and parallel computing.
*   **Partitioning**: Supports mesh partitioning for domain decomposition.
*   **Solver Integration**: 
    *   **Eigen3**: Dense and sparse matrix algebra.
    *   **Spectra**: Large scale eigenvalue solvers.
    *   **SuiteSparse**: Direct sparse solvers (CHOLMOD, SPQR).

## Dependencies

The project requires a C++20 compliant compiler and CMake 3.15 or later.

*   **Eigen3**
*   **Spectra**
*   **SuiteSparse** (CHOLMOD, SPQR)
*   **fmt**
*   **spdlog**
*   **Boost** (Program Options, etc.)
*   **MPI**
*   **OpenMP**
*   **BLAS / LAPACK**

Dependencies are managed via CPM (CMake Package Manager) or expected to be installed on the system.

## Building

```bash
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

## Directory Structure

*   `src/`: Core library source code (`mp_cms_lib`).
*   `apps/`: Application executables (e.g., `cms_pd_all_in_one`, `cms_local_update`).
*   `cmake/`: CMake modules and dependency configurations.
*   `tests/`: Unit and benchmark tests.

## Applications

*   **cms_pd_all_in_one**: Integrated Projective Dynamics solver with CMS.
*   **cms_local_update**: Performs local updates on CMS components.
*   **cms_get_partition**: Tool for mesh partitioning.
*   **cms_generate_matrix_pencil**: Generates matrix pencils for analysis.
*   **apply_boundary_condition**: Utility to apply boundary conditions to meshes.
