#!/bin/bash
set -e
# ==============================================================================
# Usage Function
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

# Check for help flag
if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
fi

# First argument is type (required)
if [ -z "$1" ]; then
    echo "Error: Missing required argument 'type'"
    usage
fi

type="$1"
if [[ "$type" != "origin" && "$type" != "updated" ]]; then
    echo "Error: type must be 'origin' or 'updated', got '$type'"
    usage
fi

# Second argument is config file (optional, default: config.json)
CONFIG_FILE="${2:-config.json}"

# Check if jq is installed
if ! command -v jq &> /dev/null; then
    echo "Error: 'jq' is not installed. Please install it."
    exit 1
fi

# Check if config file exists
if [ ! -f "$CONFIG_FILE" ]; then
    echo "Error: Configuration file '$CONFIG_FILE' not found."
    exit 1
fi

echo ">> Loading configuration from: $CONFIG_FILE"
echo ">> Mesh type: $type"

# ==============================================================================
# 2. Read Configuration (using jq)
# ==============================================================================

# Helper function to read json key (reduces code duplication)
read_json() {
    jq -r "$1" "$CONFIG_FILE"
}

bin_path=$(read_json '.paths.bin_dir')
data_path=$(read_json '.paths.data_root')

data_name=$(read_json '.model.name')
prb=$(read_json '.model.problem')
ele=$(read_json '.model.element')

np=$(read_json '.solver.np')
nep=$(read_json '.solver.nep')
neig=$(read_json '.solver.neig')
shift_val=$(read_json '.solver.shift')

part_algo=$(read_json '.partition.algo')
rotate_opt=$(read_json '.partition.rotate')

# Read boundary condition options (optional)
bc_enabled=$(read_json '.boundary_condition.enabled // false')
bc_axis=$(read_json '.boundary_condition.axis // 0')
bc_comparison=$(read_json '.boundary_condition.comparison // "lt"')
bc_threshold=$(read_json '.boundary_condition.threshold // 0.0')
bc_penalty=$(read_json '.boundary_condition.penalty_factor // 1e10')

# Read output options
write_sub_modes=$(read_json '.output.write_substructure_modes // false')

# Read regularization parameters (optional)
reg_mu=$(read_json '.solver.mu // 0')
reg_sigma=$(read_json '.solver.sigma // 0')
num_zero_eigs=$(read_json '.solver.num_zero_eigs // 0')


# Handle optional flags
disable_rotate_flag=""
if [ "$rotate_opt" == "false" ]; then
    disable_rotate_flag="--disable-rotate"
fi

write_sub_modes_flag=""
if [ "$write_sub_modes" == "true" ]; then
    write_sub_modes_flag="--write-sub-modes"
fi

# Build regularization flags
reg_flags=""
if [ "$reg_mu" != "0" ] && [ "$reg_mu" != "null" ]; then
    reg_flags="$reg_flags --mu $reg_mu"
fi
if [ "$reg_sigma" != "0" ] && [ "$reg_sigma" != "null" ]; then
    reg_flags="$reg_flags --sigma $reg_sigma"
fi

# ==============================================================================
# 3. Main Workflow
# ==============================================================================

model_path="${data_path}/${data_name}_${type}.vtk"

# Check if model exists before running
if [ ! -f "$model_path" ]; then
    echo "Error: Model file not found at $model_path"
    exit 1
fi

echo "--------------------------------------------------"
echo "Model: ${model_path}"
echo "Solver: NP=${np}, NEIG=${neig}, Shift=${shift_val}"
echo "--------------------------------------------------"

# --- Step 1: Gen Matrix ---
mat_path="${data_path}/${prb}_${type}"
mkdir -p "${mat_path}"

echo "[Step 1/3] Generating Matrix Pencil..."
echo "Skipping matrix generation"
# if [ -f "${mat_path}/K_ele.csc" ]; then
#     echo "  Matrix files exist. Skipping generation."
# else
#     "${bin_path}/cms_generate_matrix_pencil" \
#         --out-dir "${mat_path}" \
#         --vtk-dir "${model_path}" \
#         -p "${prb}" \
#         -t "${ele}"
# fi

# Apply boundary conditions if enabled
if [ "$bc_enabled" == "true" ]; then
    echo "[Step 1b/3] Applying Boundary Conditions..."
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

# --- Step 2: Partition ---
partition_dir="${data_path}/${type}_partition"
mkdir -p "${partition_dir}"

echo "[Step 2/3] Partitioning Mesh..."
echo "Skipping partitioning (Using pre-computed partitions)"
# if [ -f "${partition_dir}/Partition_${np}_${np}_1_p.partition" ] || [ -n "$(ls -A ${partition_dir}/*.partition 2>/dev/null)" ]; then
#     echo "  Partition files exist. Skipping partitioning."
# else
#     "${bin_path}/cms_get_partition" \
#         --vtk-dir "${model_path}" \
#         -o "${partition_dir}" \
#         -p "${prb}" \
#         --np "$np" \
#         -t "${ele}" \
#         -a "${part_algo}" \
#         $disable_rotate_flag
# fi

# Auto-detect the generated partition files matching np parameter
# File naming: Partition_{nx}_{ny}_{nz}_{p|d}.partition or Partition_{nx}_{ny}_{nz}_{algo}_{p|d}.partition

find_partition_file() {
    local dir="$1"
    local suffix="$2"  # p or d
    local target_np="$3"
    local algo="$4"    # Optional: expected algorithm name

    # Priority 1: Exact match with algorithm name (for balanced-* algorithms)
    if [[ "$algo" == balanced* ]]; then
        local found=""
        # We process find output line by line
        while read -r f; do
            local fname=$(basename "$f" .partition)
            if [[ "$fname" =~ ^Partition_([0-9]+)_([0-9]+)_([0-9]+)_${algo}_${suffix}$ ]]; then
                local nx="${BASH_REMATCH[1]}"
                local ny="${BASH_REMATCH[2]}"
                local nz="${BASH_REMATCH[3]}"
                local total=$((nx * ny * nz))
                if [ "$total" = "$target_np" ]; then
                    echo "$f"
                    return 0
                fi
            fi
        done < <(find "${dir}" -name "Partition_*_${algo}_${suffix}.partition" -type f 2>/dev/null)
    fi

    # Priority 2: Standard match (Partition_nx_ny_nz_suffix)
    # This handles normal-pd, metis-pd, and legacy files
    while read -r f; do
        local fname=$(basename "$f" .partition)
        if [[ "$fname" =~ ^Partition_([0-9]+)_([0-9]+)_([0-9]+)_${suffix}$ ]]; then
            local nx="${BASH_REMATCH[1]}"
            local ny="${BASH_REMATCH[2]}"
            local nz="${BASH_REMATCH[3]}"
            local total=$((nx * ny * nz))
            if [ "$total" = "$target_np" ]; then
                echo "$f"
                return 0
            fi
        fi
    done < <(find "${dir}" -name "Partition_*_${suffix}.partition" -type f 2>/dev/null)
}

primal_partition=$(find_partition_file "${partition_dir}" "p" "$np" "$part_algo")
dual_partition=$(find_partition_file "${partition_dir}" "d" "$np" "$part_algo")

if [ -z "$primal_partition" ] || [ -z "$dual_partition" ]; then
    echo "Error: Could not find partition files matching np=$np in ${partition_dir}"
    echo "  Available partition files:"
    ls -1 "${partition_dir}"/*.partition 2>/dev/null || echo "    (none)"
    exit 1
fi

echo "  Detected partition files (np=$np):"
echo "    Primal: $(basename "$primal_partition")"
echo "    Dual: $(basename "$dual_partition")"

# --- Step 3: CMS Calculation ---
data_type_path="${data_path}/${type}"
interior_modes_dir="${data_type_path}/interior-modes-dir"
interface_modes_dir="${data_type_path}/interface-modes-dir"
reduced_mat_dir="${data_type_path}/reduced_mat.bin"
log_file="${data_path}/pdcms-${type}.log"

# Clean up old results
rm -rf "${interior_modes_dir}" "${interface_modes_dir}"
mkdir -p "${interior_modes_dir}"
mkdir -p "${interface_modes_dir}"

echo "[Step 3/3] Running CMS PD All-in-One..."

# Convert element type to VTK cell type
case "$ele" in
    "tri")
        cell_type="TRIANGLE"
        ;;
    "tet")
        cell_type="TETRA"
        ;;
    "hex")
        cell_type="HEXAHEDRON"
        ;;
    *)
        echo "Error: Unknown element type '$ele'"
        exit 1
        ;;
esac

#export CMS_PARALLEL_SUB_EIG=1
"${bin_path}/cms_pd_all_in_one" \
    --mesh "${model_path}" \
    --primal-partition "${primal_partition}" \
    --dual-partition "${dual_partition}" \
    --interior-modes-dir "${interior_modes_dir}" \
    --interface-modes-dir "${interface_modes_dir}" \
    --neig "${neig}" \
    --nep "${nep}" \
    --reduced-mat "${reduced_mat_dir}" \
    -s "${shift_val}" \
    --matrix-path "${mat_path}" \
    --cell-type "${cell_type}" \
    --vtk-output-dir "${data_type_path}" \
    --num-zero-eigs "${num_zero_eigs}" \
    $write_sub_modes_flag $reg_flags 2>&1 | tee "$log_file"

echo ">> Done. Log saved to: $log_file"
