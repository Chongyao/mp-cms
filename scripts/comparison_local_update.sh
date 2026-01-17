#!/bin/bash
set -e

# ==============================================================================
# CMS Comparison Script: Local Update vs Full Recompute vs Ground Truth
# ==============================================================================

usage() {
    echo "Usage: $0 [config_file]"
    echo ""
    echo "Arguments:"
    echo "  config_file    Path to the JSON configuration file (default: scripts/PCB.json)"
    echo ""
    echo "Description:"
    echo "  Runs a comprehensive comparison for CMS:"
    echo "  1. Origin Baseline (Full CMS on origin mesh)"
    echo "  2. Updated Full (Full CMS on updated mesh)"
    echo "  3. Updated Local (Local Update on updated mesh)"
    echo "  4. Ground Truth (Global Solver on updated mesh)"
    echo ""
    echo "  Finally, it reports performance metrics and accuracy."
    exit 1
}

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
fi

CONFIG_FILE="${1:-scripts/PCB.json}"

if [ ! -f "$CONFIG_FILE" ]; then
    echo "Error: Configuration file '$CONFIG_FILE' not found."
    exit 1
fi

echo "=============================================================================="
echo "Starting CMS Comparison Pipeline"
echo "Config: $CONFIG_FILE"
echo "=============================================================================="

# 1. Origin Baseline
echo ""
echo ">>> [1/4] Running Origin Baseline (Full CMS)..."
bash scripts/pdcms.sh origin "$CONFIG_FILE"

# 2. Updated Full CMS
echo ""
echo ">>> [2/4] Running Updated Full CMS (Baseline for CMS)..."
bash scripts/pdcms.sh updated "$CONFIG_FILE"

# 3. Updated Local Update
echo ""
echo ">>> [3/4] Running Updated Local Update..."
bash scripts/local_update.sh "$CONFIG_FILE"

# 4. Ground Truth
echo ""
echo ">>> [4/4] Running Ground Truth (Global Solver)..."
bash scripts/global_eigen.sh updated "$CONFIG_FILE"

# ==============================================================================
# Report Generation
# ==============================================================================

echo ""
echo "=============================================================================="
echo "Performance Report"
echo "=============================================================================="

read_json() {
    jq -r "$1" "$CONFIG_FILE"
}

data_path=$(read_json '.paths.data_root')
data_name=$(read_json '.model.name')

# Define log files
log_origin="${data_path}/pdcms-origin.log"
log_full="${data_path}/pdcms-updated.log"
log_local="${data_path}/localUpdate.log"
log_gt="${data_path}/global_eigen-updated.log"

# Function to extract total time
get_time() {
    local log="$1"
    if [ -f "$log" ]; then
        grep "Total time cost" "$log" | awk '{print $(NF-1)}'
    else
        echo "N/A"
    fi
}

# Function to extract first 5 non-zero eigenvalues (approx)
get_eigs() {
    local log="$1"
    if [ -f "$log" ]; then
        # This is a bit hacky, assumes standard output format
        # Takes the line after "Eigenvalues:" or the last line of numbers
        # Adjust based on actual log format
        if grep -q "Eigenvalues:" "$log"; then
             grep -A 1 "Eigenvalues:" "$log" | tail -n 1 | awk '{for(i=1;i<=5;i++) printf "%.4e ", $i}'
        elif grep -q "Writing eigenvectors" "$log"; then
             # Usually lines before "Writing eigenvectors" contains eigenvalues in pdcms
             grep -B 2 "Writing eigenvectors" "$log" | head -n 1 | awk '{for(i=1;i<=5;i++) printf "%.4e ", $i}'
        else
             echo "Parse Error"
        fi
    else
        echo "N/A"
    fi
}

time_origin=$(get_time "$log_origin")
time_full=$(get_time "$log_full")
time_local=$(get_time "$log_local")
time_gt=$(get_time "$log_gt")

# Get Eigenvalues (First 5)
eigs_full=$(get_eigs "$log_full")
eigs_local=$(get_eigs "$log_local")
eigs_gt=$(get_eigs "$log_gt")

echo ""
printf "| %-20s | %-15s | %-50s |\n" "Method" "Time (s)" "First 5 Eigenvalues (Updated Mesh)"
printf "|----------------------|-----------------|----------------------------------------------------|\n"
printf "| %-20s | %-15s | %-50s |\n" "Global (GT)" "$time_gt" "$eigs_gt"
printf "| %-20s | %-15s | %-50s |\n" "Full CMS" "$time_full" "$eigs_full"
printf "| %-20s | %-15s | %-50s |\n" "Local Update" "$time_local" "$eigs_local"
echo ""

# Speedup Calculation
if [[ "$time_full" != "N/A" && "$time_local" != "N/A" ]]; then
    speedup=$(echo "$time_full / $time_local" | bc -l)
    printf "Local Update Speedup vs Full CMS: %.2fx\n" "$speedup"
fi

if [[ "$time_gt" != "N/A" && "$time_local" != "N/A" ]]; then
    speedup_gt=$(echo "$time_gt / $time_local" | bc -l)
    printf "Local Update Speedup vs Global:   %.2fx\n" "$speedup_gt"
fi

echo "=============================================================================="
