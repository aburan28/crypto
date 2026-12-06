import json, subprocess, statistics, sys

exe = "/Volumes/SSD990/llm/tmp/opencode/q3_e2e"
rows = []
for anchors, strides in [(32, 24), (48, 24), (64, 24), (80, 24)]:
    for diff in (False, True):
        vals = []
        for r in range(3):
            cmd = [exe, "--targets", "1024", "--anchors", str(anchors), "--strides", str(strides)]
            if diff:
                cmd.append("--diff-keys")
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
            line = out.stdout.strip().splitlines()[-1] if out.stdout.strip() else ""
            try:
                d = json.loads(line)
            except Exception:
                print("FAIL", anchors, strides, diff, out.stderr.strip().splitlines()[-1] if out.stderr.strip() else "no stderr")
                vals = None
                break
            if d["targets_ok"] != 1024 or d["failed"] != 0:
                print("BAD", anchors, strides, diff, d["targets_ok"], d["failed"])
                vals = None
                break
            vals.append(d)
        if vals:
            med = lambda k: statistics.median([v[k] for v in vals])
            rows.append((anchors * strides, diff, med("pair_graph_ms"), med("descent_total_ms"),
                         med("charged_total_ms"), med("descent_trials_per_target")))
            print("%4d %-5s pg=%6.1f dms=%6.1f chg=%6.1f dtr=%7.1f" %
                  (anchors * strides, "diff" if diff else "base", rows[-1][2], rows[-1][3], rows[-1][4], rows[-1][5]),
                  flush=True)

print("--- best per variant ---")
for diff in (False, True):
    sub = [r for r in rows if r[1] == diff]
    if sub:
        b = min(sub, key=lambda r: r[4])
        print("diff" if diff else "base", "best B=%d charged=%.1f" % (b[0], b[4]))
