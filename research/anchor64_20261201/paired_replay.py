#!/usr/bin/env python3
"""Paired A/B replay for the anchor-compressed IC frontier.

Why: the anchor48x32 receipt (111.191 ms charged, ratio 0.6536) was measured on a
shared host at load 78-139 with a 24 % spread. Absolute ms on this machine is not
claim-grade; the paired ratio is. This runs baseline and anchor alternately in the
same window and reports the ratio with a bootstrap CI over pairs.

Baseline: research/prime31_bitmap_20261123/corpus  (mode="corpus", 1537 unknowns)
Anchor:   research/anchor64_20261201/anchor64       (48 anchors x 32 strides, 49 unknowns)

Both emit charged_total_ms = setup + descent, so the comparison is like-for-like.

Usage:
  ./paired_replay.py --pairs 11 --wait --min-load 4 --exclusive
  ./paired_replay.py --pairs 3 --min-load 0 --no-exclusive   # plumbing smoke only

A run is skipped while another delphi goal round is active unless --no-exclusive.
Exit 0 only if every run verified 1024/1024 targets.
"""
import argparse, hashlib, json, os, random, statistics, subprocess, sys, time
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS = os.path.join(os.path.dirname(HERE), "prime31_bitmap_20261123", "corpus")
ANCHOR = os.path.join(HERE, "anchor64")
TARGET_MS = 170.113
MAX_CORPUS_MS = 600.0
SEED = 20261123


def sh(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def load1():
    try:
        out = sh(["sysctl", "-n", "vm.loadavg"]).stdout.strip().strip("{}")
        return float(out.split()[0])
    except Exception:
        return float("nan")


def goal_active():
    out = sh(["pgrep", "-f", "delphi goal run"]).stdout.strip()
    return bool(out)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def run_corpus():
    r = sh([CORPUS, "--p", "2147483647", "--seed", str(SEED), "--fb", "1536",
            "--membership", "hash"])
    return json.loads(r.stdout.strip().splitlines()[-1])


def run_anchor():
    r = sh([ANCHOR, "--p", "2147483647", "--seed", str(SEED), "--targets", "1024",
            "--anchors", "48", "--strides", "32"])
    return json.loads(r.stdout.strip().splitlines()[-1])


def valid(d):
    return int(d.get("rank") or 0) > 0 and d.get("all_targets_ok") is True


def wait_quiet(min_load, exclusive, timeout_s=20 * 60):
    t0 = time.time()
    good = 0
    while time.time() - t0 < timeout_s:
        l = load1()
        idle = (not exclusive) or (not goal_active())
        if l < min_load and idle:
            good += 1
            if good >= 3:
                return l
        else:
            good = 0
        time.sleep(10)
    return None


def boot_ci(vals, iters=10000):
    if len(vals) < 2:
        return (float("nan"), float("nan"))
    meds = []
    for _ in range(iters):
        meds.append(statistics.median([random.choice(vals) for _ in vals]))
    meds.sort()
    return (meds[int(0.025 * iters)], meds[int(0.975 * iters) - 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", type=int, default=11)
    ap.add_argument("--min-load", type=float, default=4.0)
    ap.add_argument("--wait", action="store_true")
    ap.add_argument("--exclusive", dest="exclusive", action="store_true", default=True)
    ap.add_argument("--no-exclusive", dest="exclusive", action="store_false")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    if args.wait:
        l = wait_quiet(args.min_load, args.exclusive)
        if l is None:
            print("no quiet window found", file=sys.stderr)
            return 2
        print(f"quiet window: load1={l:.2f}, exclusive={args.exclusive}")

    def run_set():
        rows = []
        for i in range(args.pairs):
            order = [("corpus", run_corpus), ("anchor", run_anchor)]
            if i % 2:
                order.reverse()
            pair = {"pair": i + 1, "load": round(load1(), 2), "runs": {}}
            for name, fn in order:
                if args.exclusive and goal_active():
                    print(f"pair {i+1}: goal runner active, aborting", file=sys.stderr)
                    raise SystemExit(3)
                t = time.time()
                try:
                    d = fn()
                except Exception as e:
                    print(f"pair {i+1} {name} failed: {e}", file=sys.stderr)
                    raise SystemExit(4)
                if not valid(d):
                    print(f"pair {i+1} {name} invalid: {d.get('rank')} rank, "
                          f"targets_ok={d.get('all_targets_ok')}", file=sys.stderr)
                    raise SystemExit(5)
                pair["runs"][name] = {
                    "charged_total_ms": d["charged_total_ms"],
                    "setup_ms": d.get("setup_ms"),
                    "descent_ms": d.get("descent_total_ms"),
                    "rank": d.get("rank"),
                    "unknowns": d.get("unknowns"),
                    "all_targets_ok": d.get("all_targets_ok"),
                    "wall_s": round(time.time() - t, 3),
                    "load_after": round(load1(), 2),
                }
            a = pair["runs"]["anchor"]["charged_total_ms"]
            b = pair["runs"]["corpus"]["charged_total_ms"]
            pair["ratio"] = a / b
            rows.append(pair)
            print(f"pair {i+1:2d}  load {pair['load']:5.2f}  corpus {b:8.3f}  "
                  f"anchor {a:8.3f}  ratio {pair['ratio']:.4f}")
        return rows

    # A saturated host (corpus 3x its ~340 ms reference) makes even the ratio
    # unreliable; re-run the whole set instead of grading a pathological window.
    attempts = 0
    while True:
        rows = run_set()
        corpus_med = statistics.median(
            r["runs"]["corpus"]["charged_total_ms"] for r in rows)
        if corpus_med <= MAX_CORPUS_MS or attempts >= 2:
            break
        attempts += 1
        print(f"host saturated (corpus {corpus_med:.0f} ms > {MAX_CORPUS_MS:.0f} ms); "
              f"re-running the set ({attempts}/2)", file=sys.stderr)

    ratios = [r["ratio"] for r in rows]
    med_ratio = statistics.median(ratios)
    lo, hi = boot_ci(ratios)
    a_med = statistics.median([r["runs"]["anchor"]["charged_total_ms"] for r in rows])
    b_med = statistics.median([r["runs"]["corpus"]["charged_total_ms"] for r in rows])

    print()
    print(f"median charged: corpus {b_med:.3f} ms   anchor {a_med:.3f} ms")
    print(f"paired ratio:   {med_ratio:.4f}  (95% CI {lo:.4f} - {hi:.4f})")
    print(f"anchor median ratio_to_target: {a_med / TARGET_MS:.4f}")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    a_desc = statistics.median([r["runs"]["anchor"]["descent_ms"] for r in rows])
    b_desc = statistics.median([r["runs"]["corpus"]["descent_ms"] for r in rows])
    a_setup = statistics.median([r["runs"]["anchor"]["setup_ms"] for r in rows])
    b_setup = statistics.median([r["runs"]["corpus"]["setup_ms"] for r in rows])
    # Per-pair ratios, then the median of those. A ratio of medians hides a
    # bimodal descent (60/75 ms modes); the paired median does not, and its MAD
    # tells us whether the window is stable enough to grade at all.
    pr = [r["runs"]["anchor"]["descent_ms"] / r["runs"]["corpus"]["descent_ms"]
          for r in rows]
    sr = [r["runs"]["anchor"]["setup_ms"] / r["runs"]["corpus"]["setup_ms"]
          for r in rows]
    d_ratio = statistics.median(pr)
    s_ratio = statistics.median(sr)
    mad = statistics.median([abs(x - d_ratio) for x in pr])
    stable = mad <= 0.10
    receipt = {
        "kind": "paired_replay",
        "at": stamp,
        "seed": SEED,
        "pairs": args.pairs,
        "min_load": args.min_load,
        "exclusive": args.exclusive,
        "binaries": {"corpus": {"path": CORPUS, "sha256": sha(CORPUS)},
                     "anchor": {"path": ANCHOR, "sha256": sha(ANCHOR)}},
        "median_charged_ms": {"corpus": b_med, "anchor": a_med},
        "median_setup_ms": {"corpus": b_setup, "anchor": a_setup},
        "median_descent_ms": {"corpus": b_desc, "anchor": a_desc},
        "descent_ratio": d_ratio,
        "descent_ratio_mad": mad,
        "stable": stable,
        "setup_ratio": s_ratio,
        "attempts": attempts + 1,
        "median_ratio": med_ratio,
        "ratio_ci95": [lo, hi],
        "anchor_ratio_to_target": a_med / TARGET_MS,
        "runs": rows,
    }
    out = args.out or os.path.join(HERE, "runs", f"paired-{stamp}.json")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as f:
        json.dump(receipt, f, indent=1)
    print(f"receipt: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
