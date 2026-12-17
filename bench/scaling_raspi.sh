#!/bin/bash
# Strong-scaling study of the cross-compiled SeWaS on the Raspberry Pi 5 Slurm partition
# (see scripts/cross-aarch64/build.sh and scripts/slurm/run-raspi.sh).
#
# The global tile grid is fixed at 6x6x2 tiles (TestA, cx=cy=34, cz=50): every P*Q*R below
# divides it exactly, so the padded domain (204x204x100 cells) and thus the work are the
# same for every node count. One MPI rank per node, 3 StarPU workers + 1 core for MPI.
#
# Usage: bench/scaling_raspi.sh [reps]          (default 2 repetitions per node count)
# Output: bench/scaling/<timestamp>/{results.csv, N<nodes>_r<rep>.log}
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
REPS=${1:-2}
OUT=$ROOT/bench/scaling/$(date +%Y%m%d_%H%M%S)
mkdir -p "$OUT"

# nodes:P:Q:R
CONFIGS="1:1:1:1 2:2:1:1 3:3:1:1 4:2:2:1 6:3:2:1 8:2:2:2 12:3:2:2"
COMMON=(--cx 34 --cy 34 --cz 50 -T 3 --dfile data/TestA.json)

echo "nodes,P,Q,R,rep,global_s,core_s,exit_code,nodelist" > "$OUT/results.csv"
for cfg in $CONFIGS; do
    IFS=: read -r N P Q R <<< "$cfg"
    for rep in $(seq 1 "$REPS"); do
        log=$OUT/N${N}_r${rep}.log
        echo "[scaling] N=$N (P=$P Q=$Q R=$R) rep $rep -> $log"
        rc=0
        "$ROOT/scripts/slurm/run-raspi.sh" -N "$N" -o "$log" -- -P "$P" -Q "$Q" -R "$R" "${COMMON[@]}" \
            > /dev/null 2>&1 || rc=$?
        # Rank 0's statistics: "Elapsed Time (s) : AVG MIN MAX TOT SD" under each section.
        glob=$(awk '/^Global/{f=1} f&&/Elapsed Time/{print $5; exit}' "$log")
        core=$(awk '/^Core simulation/{f=1} f&&/Elapsed Time/{print $5; exit}' "$log")
        nl=$(awk -F': ' '/^\[run-raspi\] nodes:/{print $2; exit}' "$log")
        echo "$N,$P,$Q,$R,$rep,${glob:-},${core:-},$rc,\"${nl:-}\"" | tee -a "$OUT/results.csv"
    done
done
echo "[scaling] results: $OUT/results.csv"
