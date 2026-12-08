import json, subprocess, statistics
exe = "/Volumes/SSD990/llm/tmp/opencode/q3_e2e"

def run(anchors, strides, diff, seed=None, targets=1024):
    cmd = [exe, "--targets", str(targets), "--anchors", str(anchors), "--strides", str(strides)]
    if diff: cmd.append("--diff-keys")
    if seed is not None: cmd += ["--seed", str(seed)]
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    line = out.stdout.strip().splitlines()[-1] if out.stdout.strip() else ""
    d = json.loads(line)
    assert d["targets_ok"] == targets and d["failed"] == 0, (anchors, strides, diff, seed, d)
    return d["charged_total_ms"], d["descent_trials_per_target"], d["pair_graph_ms"]

print("--- seed robustness: base 1536 vs diff 1152 ---")
for seed in (20261123, 1, 2, 3):
    b = statistics.median([run(64, 24, False, seed)[0] for _ in range(2)])
    d = statistics.median([run(48, 24, True, seed)[0] for _ in range(2)])
    print("seed %-9d base %.1f  diff %.1f  ratio %.3f" % (seed, b, d, d / b), flush=True)

print("--- diff B refinement (3 rounds, default seed) ---")
best = None
for anchors in (36, 40, 44, 48, 52):
    vals = [run(anchors, 24, True) for _ in range(3)]
    chg = statistics.median([v[0] for v in vals]); dtr = statistics.median([v[1] for v in vals])
    pg = statistics.median([v[2] for v in vals])
    print("B=%-5d pg=%5.1f dtr=%6.1f chg=%5.1f" % (anchors * 24, pg, dtr, chg), flush=True)
    if best is None or chg < best[1]: best = (anchors * 24, chg)
print("best diff B:", best)
