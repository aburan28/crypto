#!/usr/bin/env python3
"""Per-fix contribution: candidate binary with one fix switched off at a time (same binary, env flags),
FULL m = 3 at b = 14 and 15, instances 0-1, each configuration twice in rotated order."""
import json, os, subprocess, sys, statistics as st
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "split"))
from split_ab import instance
from ab import sysfile, ENV, HERE
cfgs = {"all_on": {}, "no_pool": {"F4_FP_ACC_POOL": "0"}, "no_hint": {"F4_FP_MONO_HINT": "0"}, "no_lazy": {"F4_FP_LAZY_POLY": "0"},
        "all_off": {"F4_FP_ACC_POOL": "0", "F4_FP_MONO_HINT": "0", "F4_FP_LAZY_POLY": "0"}}
names = list(cfgs); out = []
for b in (14, 15):
    for i in range(2):
        path = sysfile(instance(b, 3, i), "full"); t = {n: [] for n in names}
        for rep in range(2):
            order = names[rep:] + names[:rep] if rep == 0 else list(reversed(names))
            for n in order:
                r = subprocess.run([os.path.join(HERE, "bin/cand_f4_profile_semaev"), "solve", path], capture_output=True, text=True, env=dict(ENV, **cfgs[n]))
                t[n].append(json.loads(r.stdout.strip().splitlines()[-1])["wall_s"])
        os.unlink(path)
        row = dict(b=b, i=i, **{n: min(v) for n, v in t.items()}); out.append(row); print(json.dumps(row), flush=True)
json.dump(out, open(os.path.join(HERE, "ablate_out.json"), "w"), indent=1)
for n in names:
    print(n, "median ratio to all_off:", round(st.median(r[n] / r["all_off"] for r in out), 3))
