#!/usr/bin/env python3
"""Plan A rerun (AUDIT.md step 5, Plan A) - frozen runner.

usage: python3 run.py repro|smoke|main      (PIN, REPEATS from the environment)

Phases
  repro  the rematch-row reproduction check: rhodpup must equal rhodpu exactly on the counted
         fields, rho2xksp must recover every target, ic5b std 1 / flat 32 must equal ic5, and the
         three named rematch smoke rows must reproduce their counted fields exactly.
  smoke  one cell (2^24, T = 1024, instance 0), every key, 1 repeat.
  main   the frozen grid: pb in {24, 28} x T in {1024, 4096, 16384} x instance 0..3, every key,
         REPEATS repeats, all interleaved in a fixed-seed shuffled order.

Output: results/<phase>/{runs.jsonl,host.json,DONE}.  One process at a time, pinned with taskset.
"""
import json, subprocess, sys, os, hashlib, itertools, random, time, platform

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
BIN = os.environ.get("MTBIN", "/tmp/claude-0/s/980096273447/scratchpad/reruns/A/tgt/release/mt_fieldops")
INST = os.path.join(REPO, "research", "mt_fieldops_v5_20261112", "instances")
_ALLOWED = sorted(os.sched_getaffinity(0))
PIN = os.environ.get("PIN", str(_ALLOWED[len(_ALLOWED) // 2]))
SEED = 43                      # instance/target seed, as in the rematch
ORDER_SEED = 20261229          # scheduling seed only (does not touch any arm's randomness)

# --- arms (AUDIT.md Plan A "Code") -------------------------------------------------------------
IC5B_REMATCH = [("IC-A", ["4", "1.2", "std", "1"], 1.0), ("IC-B", ["4", "1.2", "flat", "32"], 1.0)]
IC_B = [32, 128, 256]          # ic5b <mu> 4 1.2 flatf <B> bi pf  (mt_lanes_20261115/run.py L14-16)
IC_MU = [0.85, 1.0]            # mt_lanes used mu = 0.85; the rematch IC-A/IC-B use 1.0. Both are run so the
                               # IC side is given its best over the frozen grid (PROTOCOL.md S4).
KS_K = [0.05, 0.1, 0.25, 0.5]
DPU_K = [0.0, 0.25]; DPU_OFF = [-1, 0, 1]
LANES = [16, 32, 64, 128]
AA_KEY = "rho2xkspAA:0.1"      # A/A twin of rho2xksp:0.1


def keys_for(base):
    for tag, extra, mu in IC5B_REMATCH:
        yield dict(base, key=tag, arm="ic5b", param=mu, extra=extra, fam="ic")
    for b in IC_B:
        for mu in IC_MU:
            yield dict(base, key=f"ic:B{b}:mu{mu}", arm="ic5b", param=mu,
                       extra=["4", "1.2", "flatf", str(b), "bi", "pf"], fam="ic")
    for arm in ("rho2xks", "rho2xksp"):
        for kp in KS_K:
            yield dict(base, key=f"{arm}:{kp}", arm=arm, param=kp, extra=[],
                       fam="rho_ks" if arm == "rho2xksp" else "rho_ks_untuned")
    for arm in ("rhodpu", "rhodpup"):
        for kp in DPU_K:
            for off in DPU_OFF:
                yield dict(base, key=f"{arm}:{kp}:{off}", arm=arm, param=kp, extra=[str(off)],
                           fam="rho_dp" if arm == "rhodpup" else "rho_dp_untuned")
    for lanes in LANES:
        for kp in DPU_K:
            for off in DPU_OFF:
                yield dict(base, key=f"rhodpb:L{lanes}:{kp}:{off}", arm="rhodpb", param=kp,
                           extra=[str(off), str(lanes)], fam="rho_dpb")
    yield dict(base, key=AA_KEY, arm="rho2xksp", param=0.1, extra=[], fam="aa")


def keys(phase):
    if phase == "smoke":
        cells, idxs = [(24, 1024)], [0]
    else:
        cells, idxs = [(pb, T) for pb in (24, 28) for T in (1024, 4096, 16384)], range(4)
    for (pb, T), idx in itertools.product(cells, idxs):
        yield from keys_for(dict(pb=pb, idx=idx, T=T, seed=SEED))


def argv(k):
    return ["taskset", "-c", PIN, BIN, k["arm"], f"{INST}/W{k['pb']}-{k['idx']}.json",
            str(k["T"]), str(k["seed"]), str(k["param"])] + k["extra"]


def execute(cmd):
    t0 = time.perf_counter()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    except subprocess.TimeoutExpired:
        return dict(error="TIMEOUT", wall_s=time.perf_counter() - t0)
    wall = time.perf_counter() - t0
    if r.returncode != 0:
        return dict(error=r.stderr[-400:], wall_s=wall)
    o = json.loads(r.stdout.strip().splitlines()[-1]); o["wall_s"] = wall
    return o


def run_raw(args):
    r = subprocess.run(["taskset", "-c", PIN, BIN] + args, capture_output=True, text=True, check=True)
    return json.loads(r.stdout.strip().splitlines()[-1])


# --- reproduction check -------------------------------------------------------------------------
# The three rematch rows (research/mt_rho_rematch_20261115/results/smoke/runs.jsonl, W24-0, T = 1024,
# seed 43) whose counted fields this build must reproduce exactly.
REMATCH_ROWS = [
    (["rho2xksp", "W24-0", "1024", "43", "0.1"],
     dict(I=110621, M=292071, S=205400, H=267159, L=0, N=70829)),
    (["rhodpup", "W24-0", "1024", "43", "0.0", "0"],
     dict(I=184381, M=368763, S=208331, H=30965, L=0, N=294648)),
    (["ic5b", "W24-0", "1024", "43", "1.0", "4", "1.2", "flat", "32"],
     dict(I=133865, M=281591, S=256955, H=184402, L=0, N=0)),
]


def repro():
    bad = 0
    out = []
    for args, want in REMATCH_ROWS:
        a = list(args); a[1] = f"{INST}/{a[1]}.json"
        o = run_raw(a)
        same = all(o[c] == want[c] for c in "IMSHLN") and o["ok"] == o["targets"]
        bad += not same
        out.append(dict(check="rematch_row", args=args, want=want,
                        got={c: o[c] for c in "IMSHLN"}, ok=o["ok"], targets=o["targets"], pass_=same))
        print(f"rematch row {args[0]}: counts_equal={same} ok={o['ok']}/{o['targets']}")
    for pb, T in ((24, "1024"), (28, "1024")):
        inst = f"{INST}/W{pb}-0.json"
        for kp, off in ((0.0, "0"), (0.25, "-1")):
            a = run_raw(["rhodpu", inst, T, "43", str(kp), off])
            b = run_raw(["rhodpup", inst, T, "43", str(kp), off])
            same = all(a[c] == b[c] for c in "IMSHLN") and a["ok"] == b["ok"] == a["targets"]
            bad += not same
            out.append(dict(check="rhodpup_eq_rhodpu", pb=pb, T=T, kappa=kp, off=off, pass_=same))
            print(f"{pb} {T} rhodpu==rhodpup k={kp} off={off}: {same}")
        for kp in ("0.05", "0.5"):
            a = run_raw(["rho2xks", inst, T, "43", kp]); b = run_raw(["rho2xksp", inst, T, "43", kp])
            ok = b["ok"] == b["targets"]
            d = b["target_steps"] - a["target_steps"]
            bad += not ok
            out.append(dict(check="rho2xksp_recovers", pb=pb, T=T, kappa=kp, pass_=ok,
                            dsteps=d, per_target=d / int(T)))
            print(f"{pb} {T} rho2xksp k={kp}: ok={ok} dsteps/target={d/int(T):.3f}")
        ref = run_raw(["ic5", inst, T, "43", "1.0", "4", "1.2"])
        for mode, bs in (("std", "1"), ("flat", "32")):
            o = run_raw(["ic5b", inst, T, "43", "1.0", "4", "1.2", mode, bs])
            same = all(o[c] == ref[c] for c in "IMSHLN") and o["ok"] == o["targets"]
            bad += not same
            out.append(dict(check="ic5b_eq_ic5", pb=pb, T=T, mode=mode, batch=bs, pass_=same))
            print(f"{pb} {T} ic5b {mode} {bs} == ic5: {same}")
    d = os.path.join(HERE, "results", "repro"); os.makedirs(d, exist_ok=True)
    json.dump(dict(checks=out, failures=bad, bin_sha256=binsha()),
              open(os.path.join(d, "repro.json"), "w"), indent=1)
    print("REPRO", "PASS" if bad == 0 else f"FAIL ({bad})")
    return 0 if bad == 0 else 1


def binsha():
    return hashlib.sha256(open(BIN, "rb").read()).hexdigest()


def main_phase(phase, repeats):
    out = os.path.join(HERE, "results", phase); os.makedirs(out, exist_ok=True)
    sha = binsha()
    host = dict(cpu=next((l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo")
                          if l.startswith("model name")), ""),
                nproc=os.cpu_count(), allowed_cpus=_ALLOWED, kernel=platform.release(), pin=PIN,
                bin_sha256=sha, repeats=repeats, order_seed=ORDER_SEED,
                started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    json.dump(host, open(os.path.join(out, "host.json"), "w"), indent=1)
    ks = list(keys(phase)); rnd = random.Random(ORDER_SEED); order = []
    for rep in range(repeats):
        o = list(range(len(ks))); rnd.shuffle(o); order += [(rep, i) for i in o]
    n_err = 0
    with open(os.path.join(out, "runs.jsonl"), "w") as fh:
        for seq, (rep, i) in enumerate(order):
            k = ks[i]; o = execute(argv(k))
            o.update({kk: vv for kk, vv in k.items() if kk != "extra"},
                     rep=rep, seq=seq, keyidx=i, loadavg=os.getloadavg()[0], bin_sha256=sha)
            fh.write(json.dumps(o) + "\n"); fh.flush()
            n_err += "error" in o or o.get("ok") != o.get("targets")
    open(os.path.join(out, "DONE"), "w").write(
        f"{len(order)} executions; {n_err} errors or unverified\n")
    print(phase, len(order), "executions;", n_err, "errors or unverified")
    return 0


if __name__ == "__main__":
    ph = sys.argv[1]
    if ph == "keys":
        print(len(list(keys("main"))), "main keys-instances;", len(list(keys_for(dict(pb=24, idx=0, T=1024, seed=43)))), "keys per cell")
        sys.exit(0)
    sys.exit(repro() if ph == "repro" else main_phase(ph, int(os.environ.get("REPEATS", "3"))))
