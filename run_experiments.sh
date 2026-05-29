#!/usr/bin/env bash
# run_experiments.sh
# Sweeps all three ACO algorithms × island counts on a set of TSPLIB instances.
# Usage:  bash run_experiments.sh [data_dir]
# Requires: aco_tsp binary in current directory, .tsp files in data_dir.

DATA="${1:-./data}"
BINARY="./aco_tsp"
ITER=500
ANTS=20
ISLANDS=(1 2 4 8)

# Add or remove instances as needed (ensure files exist in $DATA)
INSTANCES=("berlin52" "eil51" "kroA100" "eil101" "pr152")

if [[ ! -f "$BINARY" ]]; then
    echo "Binary $BINARY not found. Run 'make' first."
    exit 1
fi

printf "%-12s %-6s %-8s %-12s %-12s %-10s\n" \
    "Instance" "Algo" "Islands" "BestTour" "Time(s)" "Gap(%)"
printf '%s\n' "$(printf '%.0s-' {1..65})"

for inst in "${INSTANCES[@]}"; do
    tsp_file="$DATA/${inst}.tsp"
    if [[ ! -f "$tsp_file" ]]; then
        echo "  [skip] $tsp_file not found"
        continue
    fi
    for algo in AS ACS MMAS; do
        for k in "${ISLANDS[@]}"; do
            # Extract numeric results from the program's output
            out=$("$BINARY" "$tsp_file" --algo "$algo" \
                --islands "$k" --iter "$ITER" --ants "$ANTS" 2>/dev/null)
            best=$(echo "$out" | grep "Best tour" | grep -oP '[\d.]+' | head -1)
            time=$(echo "$out" | grep "Time"      | grep -oP '[\d.]+' | head -1)
            gap=$(echo  "$out" | grep "Gap"       | grep -oP '[\d.]+' | head -1)
            [[ -z "$gap" ]] && gap="N/A"
            printf "%-12s %-6s %-8s %-12s %-12s %-10s\n" \
                "$inst" "$algo" "$k" "$best" "$time" "$gap"
        done
    done
    printf '%s\n' "$(printf '%.0s-' {1..65})"
done
