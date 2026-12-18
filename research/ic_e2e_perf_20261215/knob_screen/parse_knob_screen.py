#!/usr/bin/env python3
"""Re-parse the knob screen output dirs: stage walls + perf stat counts."""
import glob, json, os, re, sys

rows = []
for d in sorted(glob.glob("/tmp/opencode/knob-screen/r*-*/")):
    d = d.rstrip("/")
    m = re.match(r"r(\d+)-(.+)$", os.path.basename(d))
    if not m:
        continue
    rnd, cfg = m.group(1), m.group(2).replace("__", "=")
    cfg = "default" if cfg.endswith("default") and "KIC" not in cfg else cfg
    jp, sp = d + ".json", d + ".stat"
    if not (os.path.exists(jp) and os.path.exists(sp)):
        continue
    try:
        rep = json.load(open(jp))
    except Exception:
        continue
    st = {s["stage"]: s for s in rep.get("stages", [])}
    cyc = ins = ""
    for line in open(sp):
        p = line.rstrip("\n").split(",")
        if len(p) > 2 and p[2] == "cycles:u":
            cyc = p[0]
        if len(p) > 2 and p[2] == "instructions:u":
            ins = p[0]
    rows.append({
        "round": int(rnd), "config": cfg,
        "select": round(st.get("select", {}).get("elapsed_seconds", 0), 4),
        "collect": round(st.get("collect", {}).get("elapsed_seconds", 0), 4),
        "pair_build": round(st.get("collect", {}).get("pair_table_build_seconds", 0), 4),
        "logs": round(st.get("logs", {}).get("elapsed_seconds", 0), 4),
        "solve": round(st.get("solve", {}).get("elapsed_seconds", 0), 4),
        "cycles": int(cyc) if cyc else 0, "instructions": int(ins) if ins else 0,
    })

rows.sort(key=lambda r: (r["config"], r["round"]))
hdr = ["config", "round", "select", "collect", "pair_build", "logs", "solve", "cycles", "instructions"]
print("\t".join(hdr))
for r in rows:
    print("\t".join(str(r[h]) for h in hdr))

# Per-config medians
import statistics
print("\n== medians over rounds ==")
print("config\tselect\tcollect\tpair_build\tlogs\tsolve\tcycles\tinstructions")
for cfg in sorted(set(r["config"] for r in rows)):
    rr = [r for r in rows if r["config"] == cfg]
    med = lambda k: round(statistics.median([r[k] for r in rr]), 4)
    print(f"{cfg}\t{med('select')}\t{med('collect')}\t{med('pair_build')}\t{med('logs')}\t{med('solve')}\t{int(statistics.median([r['cycles'] for r in rr]))}\t{int(statistics.median([r['instructions'] for r in rr]))}")
