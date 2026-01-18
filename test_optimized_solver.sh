#!/bin/bash
set -e

MESH="../grading_tpms/final_mesh_dual_ids.vtk"
MAT_DIR="data/grading_periodic/matrices"
OUT_DIR="data/grading_periodic"

mkdir -p "$MAT_DIR"
mkdir -p "$OUT_DIR/interface"
mkdir -p "$OUT_DIR/interior"

# Check if matrices exist
if [ ! -f "$MAT_DIR/K_ele.csc" ]; then
    echo "Generating matrices..."
    ./build/cms_generate_matrix_pencil \
        --out-dir "$MAT_DIR" \
        --vtk-dir "$MESH" \
        -p "elas" \
        -t "tet"
fi

echo "Running Optimized Solver (ID Mapping)..."
./build/cms_pd_periodic \
    --mesh "$MESH" \
    --matrix-path "$MAT_DIR" \
    --interface-modes-dir "$OUT_DIR/interface" \
    --interior-modes-dir "$OUT_DIR/interior" \
    --nep 20 \
    --reduced-mat "$OUT_DIR/reduced.bin" \
    --cell-type TETRA \
    --num-zero-eigs 6 \
    --mu 1e-5 \
    2>&1 | tee "$OUT_DIR/solver.log"

echo "Done."
