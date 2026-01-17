#!/bin/bash

# ==============================================================================
# Usage Function
# ==============================================================================
usage() {
    echo "Usage: $0 [config_file]"
    echo ""
    echo "Arguments:"
    echo "  config_file    Path to the JSON configuration file (default: config.json)"
    echo ""
    echo "Options:"
    echo "  -h, --help     Show this help message"
    echo ""
    echo "Description:"
    echo "  Performs CMS local update. Expects 'origin' data to be ready (via pdcms.sh)"
    echo "  and 'updated' mesh vtk to exist."
    exit 1
}

# ==============================================================================
# 1. Parse Command Line Arguments
# ==============================================================================

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
fi

CONFIG_FILE="${1:-config.json}"

# Check requirements
if ! command -v jq &> /dev/null; then
    echo "Error: 'jq' is not installed."
    exit 1
fi

if [ ! -f "$CONFIG_FILE" ]; then
    echo "Error: Configuration file '$CONFIG_FILE' not found."
    exit 1
fi

echo ">> Loading configuration from: $CONFIG_FILE"

# ==============================================================================
# 2. Read Configuration
# ==============================================================================

read_json() {
    jq -r "$1" "$CONFIG_FILE"
}

# Paths and Basic Info
bin_path=$(read_json '.paths.bin_dir')
data_path=$(read_json '.paths.data_root')
data_name=$(read_json '.model.name')

# Solver Params
np=$(read_json '.solver.np')
neig=$(read_json '.solver.neig')
shift_val=$(read_json '.solver.shift')
num_zero_eigs=$(read_json '.solver.num_zero_eigs // 0')
mu=$(read_json '.solver.mu // 0')
sigma=$(read_json '.solver.sigma // 0')

# Mesh Properties
prb=$(read_json '.model.problem')
ele=$(read_json '.model.element')
part_algo=$(read_json '.partition.algo')
rotate_opt=$(read_json '.partition.rotate')

# Read boundary condition options (optional)
bc_enabled=$(read_json '.boundary_condition.enabled // false')
bc_axis=$(read_json '.boundary_condition.axis // 0')
bc_comparison=$(read_json '.boundary_condition.comparison // "lt"')
bc_threshold=$(read_json '.boundary_condition.threshold // 0.0')
bc_penalty=$(read_json '.boundary_condition.penalty_factor // 1e10')

# Optional Flags
disable_rotate_flag=""
if [ "$rotate_opt" == "false" ]; then
    disable_rotate_flag="--disable-rotate"
fi

# ==============================================================================
# 3. Define Contexts (Origin vs Updated)
# ==============================================================================

# Context: Origin (Assuming pdcms.sh has already run)
typeOrigin="origin"
origin_mesh="${data_path}/${data_name}_${typeOrigin}.vtk"
origin_part_dir="${data_path}/${typeOrigin}_partition"
origin_data_dir="${data_path}/${typeOrigin}"
origin_interior_dir="${origin_data_dir}/interior-modes-dir"
origin_interface_dir="${origin_data_dir}/interface-modes-dir"
origin_reduced_mat="${origin_data_dir}/reduced_mat.bin"

# Context: Updated (New Data)
typeUp="updated"
updated_mesh="${data_path}/${data_name}_${typeUp}.vtk"
updated_part_dir="${data_path}/${typeUp}_partition"
updated_mat_dir="${data_path}/${prb}_${typeUp}" # Matrix specific to updated mesh
updated_data_dir="${data_path}/${typeUp}"
log_file="${data_path}/localUpdate.log"

# Validation
if [ ! -f "$origin_mesh" ]; then
    echo "Error: Origin mesh not found at $origin_mesh"
    exit 1
fi
if [ ! -f "$updated_mesh" ]; then
    echo "Error: Updated mesh not found at $updated_mesh"
    exit 1
fi
if [ ! -d "$origin_interior_dir" ]; then
    echo "Error: Origin interior modes not found. Did you run pdcms.sh?"
    exit 1
fi

echo "--------------------------------------------------"
echo "Origin Mesh : ${origin_mesh}"
echo "Updated Mesh: ${updated_mesh}"
echo "Solver      : NP=${np}, NEIG=${neig}"
echo "--------------------------------------------------"

# ==============================================================================
# 4. Main Workflow
# ==============================================================================

# --- Step 1: Generate Matrix Pencil for Updated Mesh ---
# 注意：C++代码需要读取 K/M 矩阵。通常更新后的网格需要生成新的全局矩阵。
mkdir -p "${updated_mat_dir}"
echo "[Step 1/3] Generating Matrix Pencil for Updated Mesh..."
"${bin_path}/cms_generate_matrix_pencil" \
    --out-dir "${updated_mat_dir}" \
    --vtk-dir "${updated_mesh}" \
    -p "${prb}" \
    -t "${ele}"

# Apply boundary conditions if enabled
if [ "$bc_enabled" == "true" ]; then
    echo "[Step 1b/3] Applying Boundary Conditions..."
    "${bin_path}/apply_boundary_condition" \
        --matrix-path "${updated_mat_dir}" \
        --vtk-path "${updated_mesh}" \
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

# --- Step 2: Partition Updated Mesh ---
mkdir -p "${updated_part_dir}"
echo "[Step 2/3] Partitioning Updated Mesh..."
"${bin_path}/cms_get_partition" \
    --vtk-dir "${updated_mesh}" \
    -o "${updated_part_dir}" \
    -p "${prb}" \
    --np "$np" \
    -t "${ele}" \
    -a "${part_algo}" \
    $disable_rotate_flag

# --- Step 3: Run Local Update ---
echo "[Step 3/3] Running CMS Local Update..."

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

find_partition_file() {
    local dir="$1"
    local suffix="$2"
    local target_np="$3"
    local algo="$4"

    if [[ "$algo" == balanced* ]]; then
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

origin_primal_partition=$(find_partition_file "${origin_part_dir}" "p" "$np" "$part_algo")
origin_dual_partition=$(find_partition_file "${origin_part_dir}" "d" "$np" "$part_algo")
updated_primal_partition=$(find_partition_file "${updated_part_dir}" "p" "$np" "$part_algo")
updated_dual_partition=$(find_partition_file "${updated_part_dir}" "d" "$np" "$part_algo")

if [ -z "$origin_primal_partition" ] || [ -z "$origin_dual_partition" ]; then
    echo "Error: Could not find origin partition files matching np=$np in ${origin_part_dir}"
    ls -1 "${origin_part_dir}"/*.partition 2>/dev/null || echo "  (none)"
    exit 1
fi
if [ -z "$updated_primal_partition" ] || [ -z "$updated_dual_partition" ]; then
    echo "Error: Could not find updated partition files matching np=$np in ${updated_part_dir}"
    ls -1 "${updated_part_dir}"/*.partition 2>/dev/null || echo "  (none)"
    exit 1
fi

echo "  Origin partitions (np=$np): $(basename "$origin_primal_partition"), $(basename "$origin_dual_partition")"
echo "  Updated partitions (np=$np): $(basename "$updated_primal_partition"), $(basename "$updated_dual_partition")"

"${bin_path}/cms_local_update" \
    --origin-mesh "${origin_mesh}" \
    --new-mesh "${updated_mesh}" \
    --origin-primal-partition "${origin_primal_partition}" \
    --origin-dual-partition "${origin_dual_partition}" \
    --new-primal-partition "${updated_primal_partition}" \
    --new-dual-partition "${updated_dual_partition}" \
    --interior-modes-dir "${origin_interior_dir}" \
    --interface-modes-dir "${origin_interface_dir}" \
    --reduced-mat "${origin_reduced_mat}" \
    --neig "${neig}" \
    -s "${shift_val}" \
    --num-zero-eigs "${num_zero_eigs}" \
    --mu "${mu}" \
    --sigma "${sigma}" \
    --matrix-path "${updated_mat_dir}" \
    --cell-type "${cell_type}" \
    --vtk-output-dir "${updated_data_dir}" 2>&1 | tee "$log_file"

echo ">> Done. Log saved to: $log_file"
