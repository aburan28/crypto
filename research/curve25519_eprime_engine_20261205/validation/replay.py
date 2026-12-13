#!/usr/bin/env python3
"""Replay of recorded F4 cells with the hash-verified binary copy (validator's own driver).
For each selected recorded cell: take its ext.cmd, swap the binary path, run with RAYON_NUM_THREADS=1, and compare
every per-target field except wall-clock `ms` (target_x, field_ops, complete, inconsistent, timed_out, degrees, sizes)
plus the system descriptors. Yield cells are replayed on a prefix of N targets (the recorded per_target prefix is the reference).
usage: replay.py <cells_dir> <binary> <out.json>"""
import hashlib, json, os, subprocess, sys, time
CELLS, BIN, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
binsha = hashlib.sha256(open(BIN, "rb").read()).hexdigest()
FIELDS = ["target_x", "field_ops", "complete", "inconsistent", "timed_out", "basis_len", "degree_reached", "max_cols", "max_rows",
          "solving_degree", "solving_degree_max", "steps"]
DESC = ["n_vars", "sym_terms", "input_terms", "input_degree", "m", "form", "base", "d_or_t", "frame", "seed", "p", "v_size", "levels"]
sel = []
for k in (16, 18, 20):
    for t in (4, 5, 6):
        for arm in ("E", "Ep"):
            sel.append((f"cost_k{k}_t{t}_{arm}_j0.json", None))
for k, t, n in ((16, 4, 300), (16, 5, 100)):
    for arm in ("E", "Ep"):
        sel.append((f"yield_k{k}_t{t}_{arm}.json", n))
res = {"binary_sha256": binsha, "cells": [], "n_fail": 0}
for name, prefix in sel:
    c = json.load(open(os.path.join(CELLS, name)))
    assert c["ext"]["bin_sha256"] == binsha, (name, c["ext"]["bin_sha256"])
    args = c["ext"]["cmd"].split()[1:]
    if prefix:
        assert args[-3] == str(c["targets_requested"]), args
        args[-3] = str(prefix)
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    t0 = time.time()
    pr = subprocess.run([BIN, *args], capture_output=True, text=True, env=env)
    wall = time.time() - t0
    row = {"cell": name, "args": " ".join(args), "exit": pr.returncode, "wall_s": round(wall, 2), "prefix": prefix}
    if pr.returncode != 0:
        row.update(ok=False, stderr=pr.stderr[-300:]); res["n_fail"] += 1; res["cells"].append(row); print("FAIL", name, pr.stderr[-200:], flush=True); continue
    new = json.loads(pr.stdout)
    n = prefix or len(c["per_target"])
    assert len(new["per_target"]) == n and len(c["per_target"]) >= n, (name, len(new["per_target"]), n)
    bad = []
    for i in range(n):
        for f in FIELDS:
            if new["per_target"][i][f] != c["per_target"][i][f]:     # [] index: every field must exist in both records
                bad.append((i, f, c["per_target"][i][f], new["per_target"][i][f]))
    dbad = [(f, c[f], new[f]) for f in DESC if (str(new[f]) != str(c[f]))]
    row.update(n_targets=n, n_field_mismatch=len(bad), first_mismatch=bad[:3], descriptor_mismatch=dbad,
               recorded_mean_prefix=sum(c["per_target"][i]["field_ops"] for i in range(n)) / n,
               replay_mean=sum(r["field_ops"] for r in new["per_target"]) / n,
               ok=(not bad and not dbad))
    if not row["ok"]: res["n_fail"] += 1
    res["cells"].append(row)
    print(("OK  " if row["ok"] else "BAD ") + name, "n=%d" % n, "wall %.1fs" % wall, flush=True)
json.dump(res, open(OUT, "w"), indent=1)
print("cells", len(res["cells"]), "fail", res["n_fail"])
