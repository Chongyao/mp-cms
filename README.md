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

The project requires a **C++20** compliant compiler and CMake 3.16 or later.

*   **Eigen3**
*   **Spectra**
*   **SuiteSparse** (CHOLMOD, SPQR)
*   **fmt**
*   **spdlog**
*   **Boost** (Program Options, Filesystem, etc.)
*   **MPI**
*   **OpenMP**
*   **BLAS / LAPACK**

Dependencies are managed via CPM (CMake Package Manager) or expected to be installed on the system (e.g., BLAS/LAPACK/MPI).

## Building

This project uses CMake Presets for simplified configuration.

### Using CMake Presets (Recommended)

1.  **Configure**:
    ```bash
    cmake --preset release-clang
    ```

2.  **Build**:
    ```bash
    cmake --build --preset release-clang
    ```

    The build artifacts will be located in `build-release-clang/`.

### Manual Build

```bash
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

## Directory Structure

*   `src/`: Core library source code (`mp_cms_lib`).
*   `apps/`: Application executables.
*   `scripts/`: Automation scripts for running CMS pipelines.
*   `cmake/`: CMake modules and dependency configurations.
*   `data/`: Directory for input meshes and output results.

## Applications

*   **cms_pd_all_in_one**: Integrated Primal-Dual CMS solver. Computes interior/interface modes and solves reduced systems.
*   **cms_local_update**: Performs local updates on CMS components, reusing pre-computed modes.
*   **cms_get_partition**: Tool for mesh partitioning (supports normal-pd, etc.).
*   **cms_generate_matrix_pencil**: Generates K and M matrices from mesh files.
*   **apply_boundary_condition**: Utility to apply boundary conditions to meshes.
*   **global_eigen_solver**: Solves the full global eigenvalue problem (Ground Truth for verification).

## Running Pipelines

The `scripts/` directory contains helper scripts to automate the CMS workflow.

### 1. Full Primal-Dual CMS Pipeline (`pdcms.sh`)

Runs the complete workflow: Matrix Generation -> Partitioning -> Mode Computation -> Reduced Solve.

```bash
bash scripts/pdcms.sh origin scripts/falcon_small.json
```

*   `origin`: Tag for the dataset (e.g., original mesh).
*   `scripts/falcon_small.json`: Configuration file defining mesh paths and solver parameters.

### 2. Local Update Pipeline (`local_update.sh`)

Updates specific substructures of a pre-computed CMS model.

```bash
bash scripts/local_update.sh scripts/PCB.json
```

*   Requires the `origin` run to be completed first.
*   Uses `origin` modes to accelerate the solution for the `updated` mesh.

### 3. Global Ground Truth (`global_eigen.sh`)

Solves the full system directly for accuracy comparison.

```bash
bash scripts/global_eigen.sh updated scripts/PCB.json
```

## Configuration Files (`*.json`)

The pipeline scripts use JSON files to manage parameters. Example structure:

```json
{
    "paths": {
        "bin_dir": "build-release-clang",
        "data_root": "data/PCB"
    },
    "model": {
        "name": "PCB",
        "problem": "lap",
        "element": "tri"
    },
    "solver": {
        "np": 4,
        "neig": 20,
        "shift": -1e-4
    },
    "partition": {
        "algo": "normal-pd",
        "rotate": false
    }
}
```
