#!/usr/bin/env python3
"""reextract_results.py — re-extract the ladder results.tsv from a completed
run's outputs, using the runner's exact extraction logic (run_ladder_combined.sh).

The runner's phases() had a paren bug (introduced copying it from run.sh: a
missing close paren made str() take three args and throw, leaving the phase
fields empty and the cpu value in the b_count column). The 96 prepare runs
themselves completed and their pipeline.summary.json / .time / public.json
outputs are valid; this re-extracts results.tsv from them (the runner's
phases() is fixed in run_ladder_combined.sh). Index-major order, size order
rotated by index, identical to the runner's main loop.

Usage: python3 reextract_results.py <S dir> <out results.tsv>
"""
import glob
import hashlib
import json
import os
import sys

SIZES = [383, 661, 1009, 1511]
NT = 24
PHASES = ["model", "factor_base", "relations", "linear_algebra", "descent",
          "verification", "unattributed", "walk", "transport"]

s, out = sys.argv[1], sys.argv[2]
header = ["p", "index", "l", "public_sha256", "exit", "ready", "b_count", "rank",
          "cpu_s"] + PHASES
lines = ["\t".join(header)]
missing = []
for i in range(NT):
    for k in range(4):
        p = SIZES[(i + k) % 4]
        idd = f"{i:04d}"
        tag = f"p{p}-t{idd}"
        summ = os.path.join(s, "out", tag, "pipeline.summary.json")
        tfile = os.path.join(s, "log", f"{tag}.time")
        if not os.path.exists(summ):
            missing.append(tag)
            continue
        d = json.load(open(summ))
        c = d.get("counts", {})
        ph = {q["phase"]: q["diagnostic_priced_bitops"] for q in d.get("phases", [])}
        ready = int(bool(d.get("phases")))
        # cpu from the .time file (TIMEFORMAT='%U %S %R'); round(u+s, 3) as the runner does
        cpu = ""
        if os.path.exists(tfile):
            parts = open(tfile).read().split()
            if len(parts) >= 2:
                cpu = round(float(parts[0]) + float(parts[1]), 3)
        # public.json (l, sha256) — the runner finds it under targets/p{p}
        # (the generator nests it as targets/p{p}/p{p}/public-{id}/public.json)
        pubs = glob.glob(os.path.join(s, "targets", f"p{p}", "**", f"public-{idd}", "public.json"), recursive=True)
        if pubs:
            pub = pubs[0]
            l = json.load(open(pub))["l"]
            sha = hashlib.sha256(open(pub, "rb").read()).hexdigest()
        else:
            l, sha = "", ""
        rc = "0" if d.get("phases") else "1"
        costs = [str(ph.get(q, "")) for q in PHASES]
        row = [str(p), str(i), str(l), sha, rc, str(ready), str(c.get("b_count", "")),
               str(c.get("rank", "")), str(cpu)] + costs
        lines.append("\t".join(row))

open(out, "w").write("\n".join(lines) + "\n")
print(f"wrote {len(lines)-1} rows to {out}")
if missing:
    print(f"MISSING summaries ({len(missing)}): {missing[:8]}")