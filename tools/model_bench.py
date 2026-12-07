#!/usr/bin/env python3
"""ecdlp-model-bench runner: score language models on ECDLP / index-calculus items.

Measures models, not algorithms. Writes no ecbench row, no leaderboard row and
no benchmarks/README.md row. Design: research/ecdlp_model_bench_20261206/SPEC.md

An arm is a shell command that reads a prompt on stdin and writes the reply on
stdout, so a local vLLM endpoint, llama.cpp, an API wrapper and a stub all look
the same to this runner.

    tools/model_bench.py lint   --items <dir>
    tools/model_bench.py run    --items <dir> --arms arms.json --out <dir> [--aa]
    tools/model_bench.py report --out <dir>
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "research" / "ecdlp_model_bench_20261206"
POLICY = "isogeny-labs/experiment-seeds/v1"


def _load_graders():
    path = STUDY / "graders" / "grade.py"
    spec = importlib.util.spec_from_file_location("ecdlp_model_bench_graders", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_items(d: Path) -> list[dict]:
    items = []
    for p in sorted(d.rglob("*.json")):
        items.append(json.loads(p.read_text(encoding="utf-8")))
    ids = [i["item_id"] for i in items]
    dupes = {x for x in ids if ids.count(x) > 1}
    if dupes:
        raise SystemExit(f"duplicate item_id: {sorted(dupes)}")
    return items


def derived_seed(master: str, item_id: str, arm: str, stream: str) -> int:
    """A stable logical stream per (item, arm, stream), per docs/experiment-seeds.md.

    Arm name is deliberately part of the hash for the A/A stream only; the
    instance stream excludes it, so both arms see the same drawn instance.
    """
    key = f"{master}|{item_id}|{stream}" + (f"|{arm}" if stream == "aa" else "")
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")


def requirements_met(item: dict) -> tuple[bool, str]:
    for req in item.get("requires", []):
        if req.startswith("repo:"):
            name = req.split(":", 1)[1]
            for cand in (Path.home() / name, HERE.parent.parent / name):
                if cand.exists():
                    break
            else:
                return False, f"{req} absent"
        elif req.startswith("bin:"):
            name = req.split(":", 1)[1]
            if subprocess.run(["which", name], capture_output=True).returncode != 0:
                return False, f"{req} not on PATH"
    return True, ""


def ask(cmd: list[str], prompt: str, wall: int) -> tuple[str, float, str | None]:
    t0 = time.time()
    try:
        r = subprocess.run(
            cmd, input=prompt, capture_output=True, text=True, timeout=wall,
            env={**os.environ, "MODEL_BENCH": "1"},
        )
    except subprocess.TimeoutExpired:
        return "", time.time() - t0, "timeout"
    except FileNotFoundError:
        return "", time.time() - t0, "arm command not found"
    if r.returncode != 0:
        return r.stdout, time.time() - t0, f"arm exited {r.returncode}: {r.stderr[-300:]}"
    return r.stdout, time.time() - t0, None


def cmd_lint(a) -> int:
    items = load_items(Path(a.items))
    graders = _load_graders()
    bad = 0
    for it in items:
        for key in ("item_id", "family", "prompt", "grader", "ground_truth", "budget"):
            if key not in it:
                print(f"{it.get('item_id','?')}: missing {key}"); bad += 1
        if it.get("grader") not in graders.GRADERS:
            print(f"{it['item_id']}: unknown grader {it.get('grader')!r}"); bad += 1
        if it["grader"] == "numeric_band":
            for k, spec in it["ground_truth"].get("values", {}).items():
                if "rel_tol" not in spec and "abs_tol" not in spec:
                    print(f"{it['item_id']}: band for {k!r} not declared"); bad += 1
    ok, skip = 0, 0
    for it in items:
        met, why = requirements_met(it)
        ok += met; skip += (not met)
    print(f"lint: {len(items)} item(s), {bad} finding(s); {ok} runnable here, {skip} would skip")
    return 1 if bad else 0


def cmd_run(a) -> int:
    graders = _load_graders()
    items = load_items(Path(a.items))
    arms = json.loads(Path(a.arms).read_text(encoding="utf-8"))["arms"]
    if a.aa:
        base = arms[0]
        arms = [dict(base, name=f"{base['name']}#aa{i}") for i in (1, 2)]
        print(f"A/A mode: two independent seed streams on {base['name']!r}")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    master = a.seed
    rows = []
    # Interleaved: every item is put to every arm before the next item, so
    # drift in an endpoint cannot load onto one arm.
    for it in items:
        met, why = requirements_met(it)
        for arm in arms:
            rec = {
                "item_id": it["item_id"], "family": it["family"], "arm": arm["name"],
                "seed_instance": derived_seed(master, it["item_id"], arm["name"], "instance"),
                "seed_aa": derived_seed(master, it["item_id"], arm["name"], "aa"),
            }
            if not met:
                rec |= {"verdict": "skipped", "detail": {"reason": why}, "seconds": 0.0}
                rows.append(rec); print(f"  skip {it['item_id']:<28} {arm['name']:<22} {why}")
                continue
            raw, secs, err = ask(arm["command"], it["prompt"]["text"], it["budget"]["wall_seconds"])
            if err:
                rec |= {"verdict": "malformed", "detail": {"reason": err}, "seconds": secs}
            else:
                verdict, detail = graders.grade(it, raw)
                rec |= {"verdict": verdict, "detail": detail, "seconds": secs}
            # Raw replies are retained, right or wrong: a score without its
            # failures is not reportable (SPEC section 4).
            tdir = out / "transcripts" / arm["name"].replace("/", "_")
            tdir.mkdir(parents=True, exist_ok=True)
            (tdir / f"{it['item_id']}.txt").write_text(raw, encoding="utf-8")
            rows.append(rec)
            print(f"  {rec['verdict']:<10} {it['item_id']:<28} {arm['name']:<22} {secs:6.1f}s")
    (out / "rows.json").write_text(json.dumps({
        "policy": POLICY, "master_seed": master, "items": len(items),
        "arms": [x["name"] for x in arms], "aa_mode": bool(a.aa), "rows": rows,
    }, indent=2), encoding="utf-8")
    print(f"\nwrote {out/'rows.json'} ({len(rows)} rows)")
    return 0


def cmd_report(a) -> int:
    data = json.loads((Path(a.out) / "rows.json").read_text(encoding="utf-8"))
    rows = data["rows"]
    arms, fams = data["arms"], sorted({r["family"] for r in rows})
    verdicts = ("correct", "wrong", "malformed", "refused", "skipped")
    print(f"\nmaster seed {data['master_seed']}   policy {data['policy']}"
          f"{'   [A/A]' if data.get('aa_mode') else ''}\n")
    head = f"{'arm':<24}{'family':<12}" + "".join(f"{v:>11}" for v in verdicts) + f"{'scored':>9}"
    print(head); print("-" * len(head))
    for arm in arms:
        for fam in fams:
            sel = [r for r in rows if r["arm"] == arm and r["family"] == fam]
            if not sel:
                continue
            c = {v: sum(1 for r in sel if r["verdict"] == v) for v in verdicts}
            attempted = len(sel) - c["skipped"]
            rate = f"{c['correct']}/{attempted}" if attempted else "-"
            print(f"{arm:<24}{fam:<12}" + "".join(f"{c[v]:>11}" for v in verdicts) + f"{rate:>9}")
    if data.get("aa_mode") and len(arms) == 2:
        got = []
        for arm in arms:
            sel = [r for r in rows if r["arm"] == arm and r["verdict"] != "skipped"]
            got.append(sum(1 for r in sel if r["verdict"] == "correct") / max(len(sel), 1))
        print(f"\nA/A noise floor: {abs(got[0]-got[1]):.3f} "
              f"({got[0]:.3f} vs {got[1]:.3f}). No two arms are ranked inside this band.")
    print("\nEvery figure here is [pcc:unverified]; this instrument measures models, "
          "not cryptanalytic progress.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("lint"); p.add_argument("--items", required=True); p.set_defaults(fn=cmd_lint)
    p = sub.add_parser("run")
    p.add_argument("--items", required=True); p.add_argument("--arms", required=True)
    p.add_argument("--out", required=True); p.add_argument("--seed", default="ecdlp-model-bench-v1")
    p.add_argument("--aa", action="store_true", help="A/A: one arm, two seed streams")
    p.set_defaults(fn=cmd_run)
    p = sub.add_parser("report"); p.add_argument("--out", required=True); p.set_defaults(fn=cmd_report)
    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
