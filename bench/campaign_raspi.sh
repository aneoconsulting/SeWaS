#!/bin/bash
# Measurement campaign on the Raspberry Pi 5 partition, current node state taken as baseline
# (2026-12-17). TestA, tiles 34x34x50 (global 6x6x2 tiles), 3 StarPU workers per rank, one rank
# per node, fixed node lists raspi-[1-N], governor performance, STARPU_SCHED=dmda (both set by
# scripts/slurm/run-raspi.sh).
#
#   1. Node fingerprint: kernel, firmware, STREAM (1 and 4 threads) on every Pi.
#   2. Strong scaling N = 1..12 for three configurations:
#        base     defaults (unaligned kernel, no fusion, no halo aggregation): Phase 0 baseline
#        raw      --kernel-variant raw (Phase 1: single-sweep fused kernel)
#        raw_agg  raw + --halo-aggregation-fields on --halo-patch-size 4 (Phase 1 + 2)
#   3. Phase 2 isolation at N=12 (3x2x2), raw kernel: fields off/on x K = 1, 4, 16 (four of the six points come from part 2).
#
# Repetitions are the outer loop, so a slow drift of the cluster spreads over all
# configurations instead of biasing one.
#
# Usage: bench/campaign_raspi.sh [reps]     (default 3)
# Output: bench/campaign/<timestamp>/{fingerprint.txt, results.csv, logs/}
# Summary: python3 bench/analyze_campaign.py bench/campaign/<timestamp>
set -uo pipefail
# awk must parse "3.7e-03" with a dot whatever the login locale (the head node is fr_FR)
export LC_ALL=C

ROOT=$(cd "$(dirname "$0")/.." && pwd)
REPS=${1:-3}
OUT=$ROOT/bench/campaign/$(date +%Y%m%d_%H%M%S)
mkdir -p "$OUT/logs"
RUN=$ROOT/scripts/slurm/run-raspi.sh
COMMON=(--cx 34 --cy 34 --cz 50 -T 3 --dfile data/TestA.json)

declare -A FLAGS=(
    [base]=""
    [raw]="--kernel-variant raw"
    [raw_agg]="--kernel-variant raw --halo-aggregation-fields on --halo-patch-size 4"
    [raw_f1_k1]="--kernel-variant raw --halo-aggregation-fields on --halo-patch-size 1"
    [raw_f0_k4]="--kernel-variant raw --halo-aggregation-fields off --halo-patch-size 4"
    [raw_f1_k16]="--kernel-variant raw --halo-aggregation-fields on --halo-patch-size 16"
)
SCALING_CFGS="base raw raw_agg"
# fields off + K=1 is raw and fields on + K=4 is raw_agg at N=12, both measured by the scaling part
PHASE2_CFGS="raw_f1_k1 raw_f0_k4 raw_f1_k16"
# nodes:P:Q:R
GRIDS="1:1:1:1 2:2:1:1 3:3:1:1 4:2:2:1 6:3:2:1 8:2:2:2 12:3:2:2"

echo "[campaign] output: $OUT"

# ---- 1. fingerprint -------------------------------------------------------------------
{
    echo "# date: $(date -Is)"
    echo "# commit: $(git -C "$ROOT" describe --always --dirty)"
    echo "# bundle: $ROOT/build-aarch64/sewas-aarch64.tar.gz ($(date -Is -r "$ROOT/build-aarch64/sewas-aarch64.tar.gz"))"
    cp "$ROOT/bench/stream.c" /tmp/stream-campaign.c
    salloc -p armonik -w 'raspi-[1-12]' -N 12 --exclusive --ntasks-per-node=1 --cpus-per-task=4 \
        --job-name=sewas-fingerprint bash -c '
        sbcast -f /tmp/stream-campaign.c /tmp/stream-$SLURM_JOB_ID.c
        srun --chdir=/tmp -c4 bash -c "
            S=/tmp/stream-\$SLURM_JOB_ID
            gcc -O3 -mcpu=cortex-a76 -fopenmp \$S.c -o \$S
            fw=\$(sudo -n journalctl -k -b -o cat -q | grep -o \"firmware from [^,]*\" | head -1)
            s1=\$(OMP_NUM_THREADS=1 \$S | grep -o \"Triad=[0-9.]*\")
            s4=\$(OMP_NUM_THREADS=4 OMP_PROC_BIND=close \$S | grep -o \"Triad=[0-9.]*\")
            echo \"\$(hostname) kernel=\$(uname -r) \$fw gov=\$(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor) stream_1t_\$s1 stream_4t_\$s4 GB/s temp=\$((\$(cat /sys/class/thermal/thermal_zone0/temp)/1000))C\"
            rm -f \$S \$S.c" | sort -V' 2>&1 | grep -v chdir
} > "$OUT/fingerprint.txt"
cat "$OUT/fingerprint.txt"

# ---- 2 + 3. runs ----------------------------------------------------------------------
echo "config,nodes,P,Q,R,rep,core_s,vel_ms,str_ms,vx2,vy2,vz2,freq_min_mhz,temp_max_c,throttled,exit_code,nodelist" \
    > "$OUT/results.csv"

run_one() { # cfg N P Q R rep
    local cfg=$1 N=$2 P=$3 Q=$4 R=$5 rep=$6
    local log=$OUT/logs/${cfg}_N${N}_r${rep}.log nl="raspi-[1-$N]"
    [ "$N" = 1 ] && nl=raspi-1
    local rc=0
    # shellcheck disable=SC2086
    "$RUN" -N "$N" -w "$nl" -o "$log" -- -P "$P" -Q "$Q" -R "$R" "${COMMON[@]}" ${FLAGS[$cfg]} \
        > /dev/null 2>&1 || rc=$?
    local core vel str vx vy vz fmin tmax thr
    core=$(awk '/^Core simulation/{f=1} f&&/Elapsed Time/{print $5; exit}' "$log")
    vel=$(awk '/^ComputeVelocity/{f=1} f&&/Elapsed Time/{print $5*1000; exit}' "$log")
    str=$(awk '/^ComputeStress/{f=1} f&&/Elapsed Time/{print $5*1000; exit}' "$log")
    vx=$(awk -F'= ' '/\|\|Vx\(0,0,0\)\|\|/{print $2; exit}' "$log")
    vy=$(awk -F'= ' '/\|\|Vy\(0,0,0\)\|\|/{print $2; exit}' "$log")
    vz=$(awk -F'= ' '/\|\|Vz\(0,0,0\)\|\|/{print $2; exit}' "$log")
    fmin=$(grep '^\[node-state\]' "$log" | sed 's/.*freq_MHz=\([0-9]*\)\..*/\1/' | sort -n | head -1)
    tmax=$(grep '^\[node-state\]' "$log" | sed 's/.*temp_max_C=\([0-9.]*\).*/\1/' | sort -n | tail -1)
    thr=$(grep '^\[node-state\]' "$log" | sed 's/.*throttled=//' | sort -u | tr '\n' ' ' | sed 's/ $//')
    echo "$cfg,$N,$P,$Q,$R,$rep,${core:-},${vel:-},${str:-},${vx:-},${vy:-},${vz:-},${fmin:-},${tmax:-},\"${thr:-}\",$rc,\"$nl\"" \
        | tee -a "$OUT/results.csv"
}

for rep in $(seq 1 "$REPS"); do
    for g in $GRIDS; do
        IFS=: read -r N P Q R <<< "$g"
        for cfg in $SCALING_CFGS; do run_one "$cfg" "$N" "$P" "$Q" "$R" "$rep"; done
    done
    for cfg in $PHASE2_CFGS; do run_one "$cfg" 12 3 2 2 "$rep"; done
done
echo "[campaign] done: $OUT/results.csv"
