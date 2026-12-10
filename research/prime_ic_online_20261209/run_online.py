#!/usr/bin/env python3
"""Drive the frozen one-target online protocol (PROTOCOL.md): instances
A/B/C x frozen seed ranges, phase-exclusive windows, per-instance raw files
(kept under the 64 KiB data-file bound; no S3 on this host), summary.json.
Refuses to run on seed overlap with prior prime-study manifests.

`--rescore` recomputes summary.json from the existing raw files without
re-running the runner (defect-fix rescoring; runner rows are unchanged).
"""
import json
import re
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

INSTANCES = [
    ("A", 2147483647, 24, 24, list(range(730001, 730021))),
    ("B", 2147483647, 48, 32, list(range(731001, 731021))),
    ("C", 17179869143, 48, 32, list(range(732001, 732021))),
]


def build_summary(raw):
    summary = {"controls": {"negative_exit_code": None, "aarep": []}, "instances": {}}
    if raw.get("neg"):
        summary["controls"]["negative_exit_code"] = raw["neg"][0].get("exit_code")
    for inst, _p, _a, _b, seeds in INSTANCES:
        ic = [x for x in raw[inst] if x.get("arm") == "ic"
              and x.get("verified") and x.get("fixture_match")]
        fails = [x for x in raw[inst] if x.get("arm") == "failure"
                 or (x.get("arm") == "ic"
                     and (not x.get("verified") or not x.get("fixture_match")))]
        ratios, online, rho_med, phases = [], [], [], []
        for seed in seeds:
            rows = [x for x in raw[inst] if x.get("seed") == seed]
            irow = next((x for x in rows if x.get("arm") == "ic"), None)
            rrows = [x for x in rows if x.get("arm") == "rho" and x.get("verified")]
            if irow is None or not rrows:
                continue
            rm = statistics.median([x["online_ms"] for x in rrows])
            rho_med.append(rm)
            ratios.append(irow["online_ms"] / rm)
            online.append(irow["online_ms"])
            phases.append([irow["fb_ms"], irow["graph_ms"], irow["online_ms"],
                           irow["cold_ms"]])
        for x in raw[inst]:
            if x.get("arm") == "ic_aarep":
                summary["controls"]["aarep"].append({"seed": x["seed"],
                                                     "rep2_ms": x["online_ms"]})
        summary["instances"][inst] = {
            "targets_ok": len(ic), "targets_failed": len(fails),
            "median_online_ratio": statistics.median(ratios) if ratios else None,
            "count_below_1": sum(1 for x in ratios if x < 1),
            "median_online_ms": statistics.median(online) if online else None,
            "median_rho_ms": statistics.median(rho_med) if rho_med else None,
            "median_phases_fb_graph_online_cold_ms":
                [statistics.median(c) for c in zip(*phases)] if phases else None,
        }
    return summary


# Frozen seed-disjointness check against prior manifests.
prior = set()
for rel in ("research/prime_field_leads_20261207/holdout_manifest.json",):
    p = ROOT / rel
    if p.exists():
        prior |= {int(x) for x in re.findall(r"\b7\d{5}\b", p.read_text())}
clash = [s for _i, _p, _a, _b, seeds in INSTANCES for s in seeds if s in prior]
if clash:
    sys.exit(f"seed overlap with prior manifest: {clash[:5]}")

if "--rescore" in sys.argv:
    raw = {k: [json.loads(ln) for ln in
               (HERE / f"raw_online_{k}.jsonl").read_text().splitlines() if ln.strip()]
           for k in ("A", "B", "C", "neg")}
elif "--neg" in sys.argv:
    # Amended negative control (PROTOCOL-AMENDMENT-1.md): instance A config
    # with unreachable need_cols; must exit nonzero with no verified ic row.
    runner = HERE / "runner"
    cmd = ["bash", "-c",
           f"ulimit -v 1048576; exec timeout 120s {runner} 730099 2147483647 24 24 500"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    rows = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
    bad = [x for x in rows if x.get("arm") == "ic" and x.get("verified")]
    raw = {"neg": [{"instance": "neg", "seed": 730099, "exit_code": r.returncode,
                    "verified_ic_rows": len(bad),
                    "stdout": r.stdout.strip()[:400], "stderr": r.stderr.strip()[-200:]}]}
    if r.returncode == 0 and not bad:
        raw["neg"][0]["note"] = "exit 0 but no verified ic row: control outcome recorded as-is"
    for k in ("A", "B", "C"):
        raw[k] = [json.loads(ln) for ln in
                  (HERE / f"raw_online_{k}.jsonl").read_text().splitlines() if ln.strip()]
    (HERE / "raw_online_neg.jsonl").write_text(
        "".join(json.dumps(x) + "\n" for x in raw["neg"]))
elif True:
    runner = HERE / "runner"
    if not runner.exists():
        sys.exit("runner missing: run make_online_runner.py and compile it first")
    raw = {"A": [], "B": [], "C": [], "neg": []}
    for inst, p, a, b, seeds in INSTANCES:
        for seed in seeds:
            cmd = ["bash", "-c",
                   f"ulimit -v 1048576; exec timeout 120s {runner} {seed} {p} {a} {b}"]
            r = subprocess.run(cmd, capture_output=True, text=True)
            rows = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
            for row in rows:
                row["instance"] = inst
            raw[inst].extend(rows)
            if not rows or r.returncode != 0:
                raw[inst].append({"instance": inst, "seed": seed, "arm": "failure",
                                  "exit_code": r.returncode,
                                  "stderr": r.stderr.strip()[-400:]})
    # Negative control: base too small for full rank must fail.
    cmd = ["bash", "-c", f"ulimit -v 1048576; exec timeout 120s {runner} 730099 2147483647 16 16"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    raw["neg"].append({"instance": "neg", "seed": 730099, "exit_code": r.returncode,
                       "stdout": r.stdout.strip()[:400], "stderr": r.stderr.strip()[-200:]})
    for inst in raw:
        (HERE / f"raw_online_{inst}.jsonl").write_text(
            "".join(json.dumps(x) + "\n" for x in raw[inst]))

summary = build_summary(raw)
(HERE / "summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
