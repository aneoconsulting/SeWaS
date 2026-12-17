#!/bin/bash
# Run the cross-compiled aarch64 SeWaS bundle (scripts/cross-aarch64/build.sh) on the
# Raspberry Pi 5 Slurm partition, one MPI rank per node.
#
# Run it from the submit host (this PC). The nodes share no filesystem with it, so the
# bundle (and this script) are copied to each node's /tmp with sbcast and removed afterwards.
#
# Usage: scripts/slurm/run-raspi.sh [-p partition] [-N nodes] [-w nodelist] [-x exclude]
#            [-o logfile] -- <sewas args>
#   -x exclude  nodes Slurm must not allocate (default: $DEFAULT_EXCLUDE below; "" for none).
#               The armonik partition also holds the Jetsons, which cannot run this bundle,
#               so they are left out by default.
#   Jobs run with --exclusive, the CPU governor set to $GOVERNOR (default performance,
#   restored at the end; GOVERNOR= leaves it alone) and STARPU_SCHED (default dmda). Node frequency, temperature and
#   throttle flags are sampled during the run and summarized as [node-state] lines.
#   -o logfile  also write the whole output (salloc, every rank, statistics) to logfile on
#               this PC, after a header recording the command line; still shown on the terminal.
#   P*Q*R in the sewas args must equal the node count. Paths in the sewas args are relative
#   to the extracted bundle: data/ holds the files of data/input/.
# Example (4 nodes, 2x2x1 decomposition, 3 StarPU workers + 1 core for MPI progression):
#   scripts/slurm/run-raspi.sh -N 4 -- --cx 50 --cy 50 --cz 100 -P 2 -Q 2 -R 1 -T 3 \
#       --dfile data/TestA.json
set -euo pipefail

case "${1:-}" in
# ---- stage 3: on the first allocated node -------------------------------------------
# srun --mpi=pmix cannot be used from the submit host (no PMIx library there), so mpirun
# runs here and spawns its daemons on every node through the nodes' own srun. srun has
# rewritten the environment to describe only this 1-node step: restore the allocation.
--on-node)
    shift
    N=$SLURM_JOB_NUM_NODES
    export SLURM_OVERLAP=1 SLURM_NODELIST=$SLURM_JOB_NODELIST SLURM_NNODES=$N
    export SLURM_TASKS_PER_NODE="1(x$N)"
    # StarPU keeps bus/perf calibration under $STARPU_HOME, else $XDG_CACHE_HOME, else
    # ~/.cache (not writable on every node): use a node-local dir that persists across runs.
    export STARPU_HOME=/tmp/starpu-$USER XDG_CACHE_HOME=/tmp/starpu-$USER
    TRACE_X=()
    if [ -n "${TRACE_OUT:-}" ]; then
        # FxT bundle only: every rank writes its raw trace (prof_file_*) to a node-local
        # dir that stage 2 collects; post-processing is done afterwards, not at exit.
        export STARPU_FXT_TRACE=1 STARPU_GENERATE_TRACE=0 STARPU_FXT_PREFIX=${PWD%/bundle}/trace/
        TRACE_X=(-x STARPU_FXT_TRACE -x STARPU_GENERATE_TRACE -x STARPU_FXT_PREFIX)
    fi
    exec mpirun -np "$N" --map-by ppr:1:node --bind-to none \
        -x STARPU_HOME -x XDG_CACHE_HOME -x STARPU_SCHED "${TRACE_X[@]}" \
        "$PWD/bin/sewas" "$@"
    ;;

# ---- node-state sampling, one task per node (started by stage 2) --------------------
# --sample FILE: every 2 s append "<epoch> <governor> <cpu0 kHz> <temp m°C>" to FILE until
# killed. --summary FILE: one line per node with the frequency and temperature range seen
# during the run, plus the firmware throttle flags (bits 0-3 now, bits 16-19 since boot).
--sample)
    cpu=/sys/devices/system/cpu/cpu0/cpufreq
    while :; do
        echo "$(date +%s) $(cat $cpu/scaling_governor) $(cat $cpu/scaling_cur_freq)" \
             "$(cat /sys/class/thermal/thermal_zone0/temp)" >> "$2"
        sleep 2
    done
    ;;
--summary)
    thr=$(sudo -n vcgencmd get_throttled 2>/dev/null | cut -d= -f2) || true
    awk -v h="$(hostname)" -v thr="${thr:-n/a}" '
        NR == 1 { fmin = fmax = $3; tmax = $4; gov = $2 }
        { if ($3 < fmin) fmin = $3; if ($3 > fmax) fmax = $3; if ($4 > tmax) tmax = $4
          if ($2 != gov) gov = gov "," $2; n++ }
        END { printf "[node-state] %s governor=%s freq_MHz=%d..%d temp_max_C=%.1f samples=%d throttled=%s\n",
                     h, gov, fmin / 1000, fmax / 1000, tmax / 1000, n, thr }' "$2"
    exit 0
    ;;

# ---- CPU governor, one task per node (started by stage 2) ---------------------------
# --gov-set FILE GOV: save the current governor to FILE (once), then switch every core to
# GOV. --gov-restore FILE: switch back to the saved governor. Done here with sudo rather
# than with Slurm's --cpu-freq, whose per-step save/restore races when steps overlap on a
# node (sampler + run + mpirun daemons) and can leave a node on the job's governor.
--gov-set)
    [ -f "$2" ] || cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor > "$2"
    for g in /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor; do
        echo "$3" | sudo -n tee "$g" > /dev/null
    done
    exit 0
    ;;
--gov-restore)
    if [ -f "$2" ]; then
        for g in /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor; do
            sudo -n tee "$g" < "$2" > /dev/null
        done
    fi
    exit 0
    ;;

# ---- stage 2: inside the allocation, on the submit host -----------------------------
--in-alloc)
    shift
    TARBALL=$1; shift
    DIR=/tmp/sewas-$SLURM_JOB_ID
    trap 'srun --chdir=/tmp --ntasks-per-node=1 bash "$DIR.sh" --gov-restore "$DIR.gov" || true
          srun --chdir=/tmp --ntasks-per-node=1 rm -rf "$DIR" "$DIR.tar.gz" "$DIR.sh" "$DIR.state" "$DIR.gov"' EXIT
    sbcast -f "$TARBALL" "$DIR.tar.gz"
    sbcast -f "$0" "$DIR.sh"
    srun --chdir=/tmp --ntasks-per-node=1 bash -c "mkdir -p $DIR/trace && tar xzf $DIR.tar.gz -C $DIR"
    echo "[run-raspi] nodes: $SLURM_JOB_NODELIST"
    if [ -n "$GOVERNOR" ]; then
        srun --chdir=/tmp --ntasks-per-node=1 bash "$DIR.sh" --gov-set "$DIR.gov" "$GOVERNOR"
    fi
    echo "[run-raspi] STARPU_SCHED=$STARPU_SCHED governor: ${GOVERNOR:-unchanged}"
    srun --overlap --chdir=/tmp --ntasks-per-node=1 bash "$DIR.sh" --sample "$DIR.state" &
    sampler=$!
    rc=0
    srun --overlap -N1 -n1 --chdir="$DIR/bundle" bash "$DIR.sh" --on-node "$@" || rc=$?
    kill "$sampler" 2>/dev/null || true
    wait "$sampler" 2>/dev/null || true
    srun --overlap --chdir=/tmp --ntasks-per-node=1 bash "$DIR.sh" --summary "$DIR.state" | sort -V || true
    if [ -n "${TRACE_OUT:-}" ]; then
        # Bring every rank's raw trace back through srun's stdout (no shared filesystem),
        # then run starpu_fxt_tool (an aarch64 binary) on the first node over all of them.
        mkdir -p "$TRACE_OUT/raw" "$TRACE_OUT/fxt"
        for node in $(scontrol show hostnames "$SLURM_JOB_NODELIST"); do
            srun --overlap -N1 -n1 -w "$node" --chdir=/tmp bash -c "tar czf - -C $DIR/trace . | base64 -w0" \
                | base64 -d | tar xzf - -C "$TRACE_OUT/raw"
        done
        first=$(scontrol show hostnames "$SLURM_JOB_NODELIST" | head -1)
        tar czf - -C "$TRACE_OUT/raw" . | srun --overlap -N1 -n1 -w "$first" --chdir=/tmp bash -c "
            mkdir -p $DIR/all/out && tar xzf - -C $DIR/all && cd $DIR/all/out &&
            $DIR/bundle/bin/starpu_fxt_tool \$(ls ../prof_file_* | sed 's/^/-i /') > fxt_tool.log 2>&1;
            tar czf - . | base64 -w0" | base64 -d | tar xzf - -C "$TRACE_OUT/fxt"
        echo "[run-raspi] traces: $TRACE_OUT ($(ls "$TRACE_OUT/raw" | wc -l) raw files)"
    fi
    exit "$rc"
    ;;
esac

# ---- stage 1: on the submit host ----------------------------------------------------
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
TARBALL=${SEWAS_BUNDLE:-$ROOT/build-aarch64/sewas-aarch64.tar.gz}
# TRACE_OUT=<dir on this PC>: record FxT traces (needs SEWAS_BUNDLE pointing at the
# SEWAS_FXT=1 bundle) and collect the raw and starpu_fxt_tool outputs there.
[ -n "${TRACE_OUT:-}" ] && export TRACE_OUT=$(mkdir -p "$TRACE_OUT" && cd "$TRACE_OUT" && pwd)
PARTITION=armonik
ORIG_ARGS=("$@")
NODES=1
NODELIST=()
DEFAULT_EXCLUDE='jetson-[1-4]'
EXCLUDE=$DEFAULT_EXCLUDE
LOGFILE=

while [ $# -gt 0 ]; do
    case "$1" in
        -p) PARTITION=$2; shift 2 ;;
        -N) NODES=$2; shift 2 ;;
        -w) NODELIST=(-w "$2"); shift 2 ;;
        -x) EXCLUDE=$2; shift 2 ;;
        -o) LOGFILE=$2; shift 2 ;;
        --) shift; break ;;
        *)  echo "unknown option $1 (sewas args go after --)" >&2; exit 2 ;;
    esac
done
[ -f "$TARBALL" ] || { echo "missing $TARBALL: run scripts/cross-aarch64/build.sh first" >&2; exit 1; }

# Benchmark hygiene: the partition is shared, so take whole nodes (--exclusive) and switch
# the governor to performance for the job only (stage 2 restores it; GOVERNOR= leaves it
# untouched). Pin the StarPU scheduler as bench/run_baseline.sh does (STARPU_SCHED).
export STARPU_SCHED=${STARPU_SCHED:-dmda}
export GOVERNOR=${GOVERNOR-performance}

EXCLUDE_OPT=()
[ -n "$EXCLUDE" ] && EXCLUDE_OPT=(-x "$EXCLUDE")
SALLOC=(salloc -p "$PARTITION" -N "$NODES" "${NODELIST[@]}" "${EXCLUDE_OPT[@]}" --ntasks-per-node=1 --cpus-per-task=4
        --exclusive --job-name=sewas-raspi "$ROOT/scripts/slurm/run-raspi.sh" --in-alloc "$TARBALL" "$@")

if [ -z "$LOGFILE" ]; then
    exec "${SALLOC[@]}"
fi

mkdir -p "$(dirname "$LOGFILE")"
{
    echo "# date:    $(date -Is)"
    echo "# command: $(printf '%q ' "$0" "${ORIG_ARGS[@]}")"
    echo "# bundle:  $TARBALL ($(date -Is -r "$TARBALL"))"
    echo "# commit:  $(git -C "$ROOT" describe --always --dirty 2>/dev/null || echo unknown)"
    echo "# trace:   ${TRACE_OUT:-off}"
    echo "# sched:   STARPU_SCHED=$STARPU_SCHED  governor=${GOVERNOR:-unchanged}  exclusive"
} > "$LOGFILE"
set +e
"${SALLOC[@]}" 2>&1 | tee -a "$LOGFILE"
rc=${PIPESTATUS[0]}
echo "# exit code: $rc" >> "$LOGFILE"
echo "[run-raspi] log written to $LOGFILE" >&2
exit "$rc"
