#!/bin/bash
set -e
# ==============================================================================
# Global Eigenvalue Solver Script
# Uses Spectra to solve the full eigenvalue problem (for comparison)
# ==============================================================================

usage() {
    echo "Usage: $0 <type> [config_file]"
    echo ""
    echo "Arguments:"
    echo "  type           Mesh type: 'origin' or 'updated'"
    echo "  config_file    Path to the JSON configuration file (default: config.json)"
    echo ""
    echo "Options:"
    echo "  -h, --help     Show this help message"
    echo ""
    echo "Example:"
    echo "  $0 origin micro.json"
    echo "  $0 updated micro.json"
    exit 1
}

# ==============================================================================
# 1. Parse Command Line Arguments
# ==============================================================================

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
fi

if [ -z "$1" ]; then
    echo "Error: Missing required argument 'type'"
    usage
fi

type="$1"
if [[ "$type" != "origin" && "$type" != "updated" ]]; then
    echo "Error: type must be 'origin' or 'updated', got '$type'"
    usage
fi

CONFIG_FILE="${2:-config.json}"

if ! command -v jq &> /dev/null; then
    echo "Error: 'jq' is not installed. Please install it."
    exit 1
fi

if [ ! -f "$CONFIG_FILE" ]; then
    echo "Error: Configuration file '$CONFIG_FILE' not found."
    exit 1
fi

echo ">> Loading configuration from: $CONFIG_FILE"
echo ">> Mesh type: $type"

# ==============================================================================
# 2. Read Configuration
# ==============================================================================

read_json() {
    jq -r "$1" "$CONFIG_FILE"
}

bin_path=$(read_json '.paths.bin_dir')
data_path=$(read_json '.paths.data_root')

data_name=$(read_json '.model.name')
prb=$(read_json '.model.problem')
ele=$(read_json '.model.element')

neig=$(read_json '.solver.neig')
shift_val=$(read_json '.solver.shift')

# Read boundary condition options (optional)
bc_enabled=$(read_json '.boundary_condition.enabled // false')
bc_axis=$(read_json '.boundary_condition.axis // 0')
bc_comparison=$(read_json '.boundary_condition.comparison // "lt"')
bc_threshold=$(read_json '.boundary_condition.threshold // 0.0')
bc_penalty=$(read_json '.boundary_condition.penalty_factor // 1e10')

# ==============================================================================
# 3. Main Workflow
# ==============================================================================

model_path="${data_path}/${data_name}_${type}.vtk"

if [ ! -f "$model_path" ]; then
    echo "Error: Model file not found at $model_path"
    exit 1
fi

echo "--------------------------------------------------"
echo "Model: ${model_path}"
echo "Solver: NEIG=${neig}, Shift=${shift_val}"
echo "--------------------------------------------------"

# --- Step 1: Gen Matrix ---
mat_path="${data_path}/${prb}_${type}"
mkdir -p "${mat_path}"

echo "[Step 1/2] Generating Matrix Pencil..."
"${bin_path}/cms_generate_matrix_pencil" \
    --out-dir "${mat_path}" \
    --vtk-dir "${model_path}" \
    -p "${prb}" \
    -t "${ele}"

# Apply boundary conditions if enabled
if [ "$bc_enabled" == "true" ]; then
    echo "[Step 1b/2] Applying Boundary Conditions..."
    "${bin_path}/apply_boundary_condition" \
        --matrix-path "${mat_path}" \
        --vtk-path "${model_path}" \
        -t "${ele}" \
        -p "${prb}" \
        --bc-type penalty \
        --bc-axis "${bc_axis}" \
        --bc-comparison "${bc_comparison}" \
        --bc-threshold "${bc_threshold}" \
        --penalty-factor "${bc_penalty}" \
        --output-suffix ""
    echo "  BC applied: axis=${bc_axis}, ${bc_comparison} ${bc_threshold}"
fi

# --- Step 2: Solve Global Eigenvalue Problem ---
log_file="${data_path}/global_eigen-${type}.log"

echo "[Step 2/2] Running Global Eigenvalue Solver..."
"${bin_path}/global_eigen_solver" \
    --matrix-path "${mat_path}" \
    --neig "${neig}" \
    --shift "${shift_val}" 2>&1 | tee "$log_file"

echo ">> Done. Log saved to: $log_file"
