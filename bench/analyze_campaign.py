"""Summarize a bench/campaign_raspi.sh run: per configuration and node count, the median core
time, spread, speedup, efficiency, kernel time per call and worker busy fraction (recomputed from
the logs), the Phase 2 comparison at N=12, and the velocity norms of every run, which must agree.

Usage: python3 bench/analyze_campaign.py bench/campaign/<timestamp>
"""
import csv, re, sys, glob, os, statistics as st
d = sys.argv[1]
rows = list(csv.DictReader(open(f"{d}/results.csv")))
def stat(log, sec):
    txt = open(log).read()
    m = re.search(rf"^{sec}\n.*?\n\s*Elapsed Time \(s\) :\s*(\S+)\s+\S+\s+\S+\s+(\S+)", txt, re.M | re.S)
    return float(m.group(1)), float(m.group(2))
data = {}
for r in rows:
    log = f"{d}/logs/{r['config']}_N{r['nodes']}_r{r['rep']}.log"
    va, vt = stat(log, "ComputeVelocity"); sa, stt = stat(log, "ComputeStress")
    core = float(r["core_s"])
    data.setdefault((r["config"], int(r["nodes"])), []).append(dict(
        core=core, vel=va*1e3, st=sa*1e3, busy=(vt+stt)/(3*core),
        norms=(r["vx2"], r["vy2"], r["vz2"]), thr=r["throttled"], fmin=r["freq_min_mhz"], tmax=float(r["temp_max_c"] or 0), rc=r["exit_code"]))
print("rc!=0:", sum(x["rc"] != "0" for v in data.values() for x in v),
      " throttled!=0x0:", sum(x["thr"] != "0x0" for v in data.values() for x in v),
      " fmin<2400:", sum(x["fmin"] != "2400" for v in data.values() for x in v),
      " tmax:", max(x["tmax"] for v in data.values() for x in v))
T1 = {c: st.median(x["core"] for x in data[(c, 1)]) for c in ("base", "raw", "raw_agg")}
print(f"\n{'cfg':8} {'N':>3} {'median':>8} {'spread%':>8} {'S':>6} {'E':>5} {'vs base':>8} {'vel_ms':>7} {'str_ms':>7} {'busy':>5}")
for c in ("base", "raw", "raw_agg"):
    for N in (1, 2, 3, 4, 6, 8, 12):
        v = data[(c, N)]; t = [x["core"] for x in v]; m = st.median(t)
        b = st.median(x["core"] for x in data[("base", N)])
        print(f"{c:8} {N:3} {m:8.2f} {100*(max(t)-min(t))/m:8.1f} {T1['base']/m:6.2f} {T1[c]/m/N:5.2f} {100*(m/b-1):+7.1f}% "
              f"{st.median(x['vel'] for x in v):7.2f} {st.median(x['st'] for x in v):7.2f} {st.median(x['busy'] for x in v):5.2f}")
print("\nPhase 2 at N=12 (raw kernel):")
for c, lab in (("raw", "fields off K=1"), ("raw_f1_k1", "fields on  K=1"), ("raw_f0_k4", "fields off K=4"), ("raw_agg", "fields on  K=4"), ("raw_f1_k16", "fields on  K=16")):
    t = [x["core"] for x in data[(c, 12)]]; m = st.median(t)
    print(f"  {lab:16} median {m:6.2f} s  spread {100*(max(t)-min(t))/m:4.1f}%  vs off/K=1 {100*(m/st.median(x['core'] for x in data[('raw',12)])-1):+5.1f}%  busy {st.median(x['busy'] for x in data[(c,12)]):.2f}")
print("\nNorms per kernel family (distinct ||V||^2 triples):")
for fam, cfgs in (("base", ["base"]), ("raw*", ["raw", "raw_agg", "raw_f1_k1", "raw_f0_k4", "raw_f1_k16"])):
    s = {x["norms"] for (c, N), v in data.items() if c in cfgs for x in v}
    print(f"  {fam}: {len(s)} distinct -> {s}")
