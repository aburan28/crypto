#!/usr/bin/env python3
"""Runner for the E' engine check (PROTOCOL.md). Thin driver: every measurement is made by the
Rust instrument `curve25519_family` (subcommands twoisog, subcensus, f4sub); this script only
derives frames and seeds by the frozen rules, invokes the binary, and stores its JSON output.

usage: run_cells.py <study_dir> <binary> <phase> [--smoke]
  phase: curves | census | cost | yield | all
Resumable: a cell whose output file exists is skipped. Seeds carry a role tag so smoke draws never
coincide with data draws (lesson L-8d61fe9a26ce)."""
import hashlib, json, os, subprocess, sys, time

STUDY_SEED = 2026120500
K_LIST = (16, 18, 20)
T_LIST = (4, 5, 6)
TAG = {"E": 1, "Ep": 2, "E_aa": 3}          # arm tags; smoke uses tag + 8 (9, 10, 11)
N_FRAMES_CENSUS = 200                       # translation frames per (arm, k, t)
COST_FRAMES = {4: 10, 5: 10, 6: 5}          # frames per (arm, k, t) for the F4 cost cells
COST_TARGETS = {4: 20, 5: 20, 6: 10}        # targets per cost cell
YIELD_CELLS = [(16, 4), (16, 5)]            # (k, t): engine hit rate against the exact census
YIELD_TARGETS = {4: 20000, 5: 10000}
CAP_S = 600
MMAX = 2


def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & (2**64 - 1)
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & (2**64 - 1)
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & (2**64 - 1)
    return z ^ (z >> 31)


def frame_lo(p, k, t, tag, j, smoke):
    """Translation frame lo for frame index j: uniform in [0, p) from a derived stream."""
    role = 8 if smoke else 0
    return splitmix64(STUDY_SEED * 1000 + k * 10000 + t * 1000 + (tag + role) * 100 + j) % p


def f4_seed(k, t, tag, j, smoke):
    role = 8 if smoke else 0
    return STUDY_SEED + 100000 * (tag + role) + 10000 * k + 1000 * t + j


def run_json(binary, args, out_path, extra):
    if os.path.exists(out_path):
        return json.load(open(out_path))
    t0 = time.time()
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    pr = subprocess.run([binary, *map(str, args)], capture_output=True, text=True, env=env)
    wall = time.time() - t0
    if pr.returncode != 0:
        rec = {"error": pr.returncode, "stderr": pr.stderr[-800:], "cmd": [binary, *map(str, args)]}
    else:
        rec = json.loads(pr.stdout)
    rec["ext"] = dict(extra, wall_s=round(wall, 3), cmd=" ".join([binary, *map(str, args)]),
                      bin_sha256=BIN_SHA, started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t0)))
    tmp = out_path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(rec, f)
    os.replace(tmp, out_path)
    return rec


def main():
    global BIN_SHA
    study, binary, phase = sys.argv[1], sys.argv[2], sys.argv[3]
    smoke = "--smoke" in sys.argv
    BIN_SHA = hashlib.sha256(open(binary, "rb").read()).hexdigest()
    sub = "smoke" if smoke else "cells"
    out = os.path.join(study, sub)
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(study, "run.log" if not smoke else "smoke/smoke.log"), "a")

    def say(s):
        line = f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {s}"
        print(line, flush=True); log.write(line + "\n"); log.flush()

    say(f"phase={phase} smoke={smoke} binary={binary} sha256={BIN_SHA}")
    # curves: E and E' per k, from the instrument
    curves = {}
    for k in K_LIST:
        rec = run_json(binary, ["twoisog", k], os.path.join(out, f"twoisog_k{k}.json"), {"k": k})
        if "error" in rec:
            say(f"twoisog k={k} failed: {rec['stderr'][:200]}"); sys.exit(2)
        curves[k] = {"E": str(k), "Ep": rec["E2"]["w"], "E_aa": str(k), "p": rec["E"]["p"]}
        say(f"k={k} E' = {rec['E2']['w']} order_equal={rec['E2']['order'] == rec['E']['order']}")
    if phase == "curves":
        return
    frames_census = 20 if smoke else N_FRAMES_CENSUS
    if phase in ("census", "all"):
        for k in K_LIST:
            for t in T_LIST:
                for arm in ("E", "Ep", "E_aa"):
                    for j in range(frames_census):
                        lo = frame_lo(curves[k]["p"], k, t, TAG[arm], j, smoke)
                        name = f"census_k{k}_t{t}_{arm}_j{j}.json"
                        run_json(binary, ["subcensus", curves[k][arm], "bits", t, 0, lo, MMAX],
                                 os.path.join(out, name), {"k": k, "t": t, "arm": arm, "j": j, "lo": lo})
                    say(f"census k={k} t={t} arm={arm}: {frames_census} frames done")
    if phase in ("cost", "all"):
        for k in K_LIST:
            for t in T_LIST:
                nf = 2 if smoke else COST_FRAMES[t]
                nt = 3 if smoke else COST_TARGETS[t]
                for arm in ("E", "Ep"):
                    for j in range(nf):
                        lo = frame_lo(curves[k]["p"], k, t, TAG[arm], j, smoke)
                        seed = f4_seed(k, t, TAG[arm], j, smoke)
                        name = f"cost_k{k}_t{t}_{arm}_j{j}.json"
                        run_json(binary, ["f4sub", curves[k][arm], "bits", t, 0, lo, 2, "sym", nt, seed, CAP_S],
                                 os.path.join(out, name), {"k": k, "t": t, "arm": arm, "j": j, "lo": lo, "seed": seed})
                    say(f"cost k={k} t={t} arm={arm}: {nf} frames x {nt} targets done")
    if phase in ("yield", "all"):
        for (k, t) in YIELD_CELLS:
            n = 200 if smoke else YIELD_TARGETS[t]
            for arm in ("E", "Ep"):
                lo = frame_lo(curves[k]["p"], k, t, TAG[arm], 0, smoke)
                seed = f4_seed(k, t, TAG[arm], 999, smoke)
                name = f"yield_k{k}_t{t}_{arm}.json"
                run_json(binary, ["f4sub", curves[k][arm], "bits", t, 0, lo, 2, "sym", n, seed, CAP_S],
                         os.path.join(out, name), {"k": k, "t": t, "arm": arm, "j": 0, "lo": lo, "seed": seed, "n": n})
                say(f"yield k={k} t={t} arm={arm}: {n} targets done")
    say("ALL_DONE" if phase == "all" else f"{phase}_DONE")


if __name__ == "__main__":
    main()
