"""Per-rank split of a bulk-synchronous SEWASStarPU trace into compute and halo-exchange windows.

Each time step is: phase A tasks (one per local tile) -> wait_for_all -> velocity halo exchange
-> mpi_wait_for_all -> phase B tasks -> ... The tasks of a rank, in submission order, are therefore
the init tasks, then alternating blocks of n_local A tasks and n_local B tasks. A phase's compute
window runs from its first task start to its last task end; the gap to the next block's first
start is the halo exchange (plus submission) window. Times in ms as written by starpu_fxt_tool.
Usage: phase_split.py <fxt dir> <tiles per rank>
"""
import re, sys, statistics as st
from collections import defaultdict

def records(path):
    rec = {}
    for line in open(path):
        line = line.rstrip("\n")
        if not line:
            if rec: yield rec
            rec = {}
            continue
        k, _, v = line.partition(": ")
        rec[k] = v
    if rec: yield rec

d, nloc = sys.argv[1], int(sys.argv[2])
tasks = defaultdict(list)
for r in records(f"{d}/tasks.rec"):
    if r.get("Name") == "unknown" and "StartTime" in r:
        tasks[int(r["MPIRank"])].append((int(r["SubmitOrder"]), float(r["StartTime"]), float(r["EndTime"])))
comp = {"A": [], "B": []}; exch = {"A": [], "B": []}; busy = []; per_rank = {}
for rank, ts in sorted(tasks.items()):
    ts.sort()
    body = ts[nloc:]                      # drop the init tasks
    blocks = [body[i:i + nloc] for i in range(0, len(body), nloc)]
    tc = te = 0.0
    for i, b in enumerate(blocks):
        ph = "A" if i % 2 == 0 else "B"
        s, e = min(t[1] for t in b), max(t[2] for t in b)
        comp[ph].append(e - s); tc += e - s
        busy.append(sum(t[2] - t[1] for t in b) / (3 * (e - s)))
        if i + 1 < len(blocks):
            g = min(t[1] for t in blocks[i + 1]) - e
            exch[ph].append(g); te += g
    per_rank[rank] = (tc, te)
msgs = defaultdict(list)
for r in records(f"{d}/comms.rec"):
    if "SendTime" in r:
        msgs[int(r["Size"])].append(float(r["RecvTime"]) - float(r["SendTime"]))
q = lambda v, p: sorted(v)[int(p * (len(v) - 1))]
print(f"steps/rank={len(blocks)//2}  ranks={len(tasks)}")
for ph, name in (("A", "velocity"), ("B", "stress")):
    print(f"  {name:8} compute window median {st.median(comp[ph]):6.2f} ms | exchange window median {st.median(exch[ph]):6.2f} ms  p90 {q(exch[ph], .9):6.2f}  max {max(exch[ph]):6.2f}")
print(f"  worker busy fraction inside compute windows: median {st.median(busy):.2f}")
tc = st.median(v[0] for v in per_rank.values()) / 1e3; te = st.median(v[1] for v in per_rank.values()) / 1e3
print(f"  per rank (median over ranks): compute windows {tc:.2f} s, exchange windows {te:.2f} s")
for size in sorted(msgs):
    v = msgs[size]
    print(f"  msg {size:7d} B x{len(v):6d}: transfer median {st.median(v):6.2f} ms  p90 {q(v, .9):6.2f}  -> {size/1e6/(st.median(v)/1e3):6.1f} MB/s per message")
