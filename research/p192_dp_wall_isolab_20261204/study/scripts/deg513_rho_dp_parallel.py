#!/usr/bin/env python3
"""Measured parallel wall time for the distinguished-point (van Oorschot-Wiener) rho arms
(amendment v4 to the deg-5/13 ledger; no earlier rows change).

v3 simulated m walks round-robin on one core and reported "rounds" as a wall proxy. Here the
m walks run in m real worker processes (fork) on this host's cores, sharing one central DP
store in the parent, and the wall clock is measured.

Rungs (curves):
  * the ledger's own fixture (n = 877, D = 4): plain and negation-map DP, m in {1, 2, 4};
  * a ladder of prime-order curves at 28, 36 and 40 bits, generated from the frozen seed
    manifest (D = 2^floor(bits/4)): plain DP only (see SCOPE below), m in {1, 2, 4}.

Arms per (rung, replicate), interleaved in a seeded order:
  inproc  : the same DP walk run serially in the parent process (no multiprocessing);
            bitwise-deterministic; the serial reference.
  proc1a, proc1b : one worker process (identical inputs; the pair is the A/A timing control);
  proc2, proc4   : 2 and 4 worker processes.
Workload streams (curve, target, multipliers, per-logical-worker starts) exclude the arm, so
all arms of a replicate share them (paired). Logical worker w always uses start stream w,
whatever process runs it.

Controls (separate rows): a machine parallel-scaling probe (a fixed number of point additions
split over p in {1, 2, 4} processes: the achievable speedup ceiling on this host) and a
spawn/join probe (workers that start and stop immediately: the fixed parallel overhead).

Transport: one Pipe per worker; the worker sends each DP synchronously from its main thread
(Connection.send) and the parent blocks on all pipes (multiprocessing.connection.wait). A
multiprocessing.Queue was rejected in the dry run: its feeder thread is starved of the GIL by
the CPU-bound walker, which delayed DP delivery by ~100 ms and inflated wall times.

Timing: time.perf_counter. wall_solve = from the start of the solve (before multiplier
setup, before fork) to the verified log in the parent; wall_join = until all workers have
exited. Counted group operations are recorded per worker as in v3.

Reproducibility (declared before the run): inproc is bitwise reproducible (ops, path, k).
Parallel arms race on the shared store, so their path and op counts depend on scheduling;
they are reproducible semantically (the recovered k is verified [k]G = Q and equals the
committed secret), not bitwise.

SCOPE: negation-map DP is measured only at n = 877. Without an in-walk fruitless-cycle escape
(v3 design), 4-cycles occur about once per R^3/(R-1) steps and cost a 20*D abandonment each,
so at large n that arm measures the defect, not parallel scaling.

Usage: deg513_rho_dp_parallel.py --dry OUT     (1 replicate, small rungs only)
       deg513_rho_dp_parallel.py               (frozen run: reads dp_parallel_manifest.json)
"""
import cypari2, json, hashlib, random, sys, math, time, os, platform
import multiprocessing as mp
from multiprocessing.connection import wait as mp_wait

pari = cypari2.Pari()
HERE = "docs/notes/p192-protocol-rerun-20261125"
DRY = "--dry" in sys.argv
if DRY:
    OUT = sys.argv[sys.argv.index("--dry") + 1]
    MAN = {"study": "p192-dp-wall-dry", "master_seed_hex": "00000000000000000000000000000000",
           "replicates": 1, "ladder_bits": [28], "R": 16, "L": 3, "ms": [1, 2, 4],
           "probe_adds": 200000, "probe_reps": 1, "spawn_reps": 2}
    MAN_SHA = None
else:
    OUT = f"{HERE}/results/deg513_rho_dp_parallel.json"
    raw = open(f"{HERE}/dp_parallel_manifest.json", "rb").read()
    MAN, MAN_SHA = json.loads(raw), hashlib.sha256(raw).hexdigest()

R, L = MAN["R"], MAN["L"]
CTX = mp.get_context("fork")


def H(*xs):
    """Child seed: sha256 over UTF-8 'master|study|labels...' (domain separated), first 8 bytes big-endian."""
    s = "|".join([MAN["master_seed_hex"], MAN["study"]] + [str(x) for x in xs])
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "big")


def smul_ops(k, n):
    k %= n
    return max(1, k.bit_length() - 1) + max(0, bin(k).count("1") - 1)


class Rung:
    def __init__(self, name, q, a, b, n, G, D, negation_arms):
        self.name, self.q, self.a, self.b, self.n, self.D = name, q, a, b, n, D
        self.E = pari.ellinit([a, b], q)
        self.G = G
        self.negation_arms = negation_arms

    def key(self, P):
        return "O" if len(P) == 1 else (int(pari.lift(P[0])), int(pari.lift(P[1])))


def ledger_rung():
    L_ = json.load(open(f"{HERE}/results/deg513_ledger.json"))
    fx = L_["fixture"]
    q = fx["q"]
    G = pari.Vec([pari.Mod(fx["G"][0], q), pari.Mod(fx["G"][1], q)])
    r = Rung("ledger-n877", q, fx["a"], fx["b"], fx["n"], G, 4, True)
    r.fixed_Q = pari.Vec([pari.Mod(fx["target_Q"][0], q), pari.Mod(fx["target_Q"][1], q)])
    return r


def ladder_rung(bits):
    rng = random.Random(H("curve", bits))
    while True:
        q = int(pari.nextprime(rng.randrange(2 ** (bits - 1), 2 ** bits)))
        a, b = rng.randrange(1, q), rng.randrange(1, q)
        if (4 * a**3 + 27 * b**2) % q == 0:
            continue
        E = pari.ellinit([a, b], q)
        n = int(pari.ellcard(E))
        if pari.isprime(n):
            G = pari.ellgenerators(E)[0]
            return Rung(f"ladder-{bits}b", q, a, b, n, G, 2 ** (bits // 4), False)


# ----------------------------------------------------------------------------- the walk
def make_walk(rung, ms, Ms, negation):
    E, n, q, D = rung.E, rung.n, rung.q, rung.D
    add, neg = (lambda P, S: pari.elladd(E, P, S)), (lambda P: pari.ellneg(E, P))
    key = rung.key

    def part(P):
        kp = key(P)
        return 0 if kp == "O" else kp[0] % R

    def canon(P, u, v):
        if negation and len(P) > 1 and int(pari.lift(P[1])) > (q - 1) // 2:
            return neg(P), (-u) % n, (-v) % n
        return P, u, v

    def f(P, u, v, st):
        j = part(P)
        W, uu, vv = canon(add(P, Ms[j]), (u + ms[j][0]) % n, (v + ms[j][1]) % n)
        st["ops"] += 1
        if negation:
            tries, ju = 0, j
            while part(W) == ju and tries < L:
                tries += 1
                ju = (j + tries) % R
                W, uu, vv = canon(add(P, Ms[ju]), (u + ms[ju][0]) % n, (v + ms[ju][1]) % n)
                st["ops"] += 1
        return W, uu, vv

    def is_dp(P):
        kp = key(P)
        return kp != "O" and (kp[0] // R) % D == 0

    return f, is_dp, canon, add


def worker_starts(rung, rep, w, Q):
    """Logical worker w's start stream: X0 = [a]G + [b]Q, then X0 + i*S, S = [s]G."""
    rng = random.Random(H("start", rung.name, rep, w))
    a0, b0, s = rng.randrange(rung.n), rng.randrange(rung.n), rng.randrange(1, rung.n)
    E = rung.E
    X0 = pari.elladd(E, pari.ellmul(E, rung.G, a0), pari.ellmul(E, Q, b0))
    S = pari.ellmul(E, rung.G, s)
    setup = smul_ops(a0, rung.n) + smul_ops(b0, rung.n) + 1 + smul_ops(s, rung.n)
    return X0, a0, b0, S, s, setup


def run_walker(rung, rep, w, Q, f, is_dp, canon, add, emit, stop, st):
    """One logical walker. emit(key, u, v) is called at each distinguished point; returns on stop()."""
    n, D = rung.n, rung.D
    X0, a0, b0, S, s, setup = worker_starts(rung, rep, w, Q)
    st["ops"] += setup
    P, u, v = canon(X0, a0 % n, b0 % n)
    nxt = [X0, a0 % n, b0 % n]
    steps = 0
    while True:
        P, u, v = f(P, u, v, st)
        steps += 1
        st["steps"] += 1
        if is_dp(P):
            st["dps"] += 1
            if emit(rung.key(P), u, v):
                return
            nxt = [add(nxt[0], S), (nxt[1] + s) % n, nxt[2]]
            st["ops"] += 1
            P, u, v = canon(nxt[0], nxt[1], nxt[2])
            steps = 0
        elif steps >= 20 * D:
            st["abandoned"] += 1
            nxt = [add(nxt[0], S), (nxt[1] + s) % n, nxt[2]]
            st["ops"] += 1
            P, u, v = canon(nxt[0], nxt[1], nxt[2])
            steps = 0
        if (st["steps"] & 255) == 0 and stop():
            return


def solve_setup(rung, rep, negation, Q):
    rng = random.Random(H("mult", rung.name, rep))
    E, n = rung.E, rung.n
    ms = [(rng.randrange(n), rng.randrange(n)) for _ in range(R)]
    Ms = [pari.elladd(E, pari.ellmul(E, rung.G, u), pari.ellmul(E, Q, v)) for u, v in ms]
    setup_ops = sum(smul_ops(u, n) + smul_ops(v, n) + 1 for u, v in ms)
    return ms, Ms, setup_ops


def check(rung, store, kp, u, v, Q):
    """Central DP store: returns the verified log or None."""
    if kp in store:
        u2, v2 = store[kp]
        dv = (v2 - v) % rung.n
        if dv:
            k = ((u - u2) * pow(dv, -1, rung.n)) % rung.n
            if rung.key(pari.ellmul(rung.E, rung.G, k)) == rung.key(Q):
                return k
        return None
    store[kp] = (u, v)
    return None


def run_inproc(rung, rep, negation, Q):
    t0 = time.perf_counter()
    ms, Ms, setup_ops = solve_setup(rung, rep, negation, Q)
    f, is_dp, canon, add = make_walk(rung, ms, Ms, negation)
    st = {"ops": setup_ops, "steps": 0, "dps": 0, "abandoned": 0}
    store, found = {}, [None]

    def emit(kp, u, v):
        k = check(rung, store, kp, u, v, Q)
        if k is not None:
            found[0] = k
            return True
        return False

    run_walker(rung, rep, 0, Q, f, is_dp, canon, add, emit, lambda: found[0] is not None, st)
    t1 = time.perf_counter()
    return {"k": found[0], "wall_solve": t1 - t0, "wall_join": t1 - t0, "ops_total": st["ops"],
            "ops_max_worker": st["ops"] - setup_ops, "workers": [st], "dps_total": st["dps"]}


def _proc_main(rung, rep, w, Q, ms, Ms, negation, conn, stop_ev):
    f, is_dp, canon, add = make_walk(rung, ms, Ms, negation)
    st = {"ops": 0, "steps": 0, "dps": 0, "abandoned": 0, "w": w}

    def emit(kp, u, v):
        conn.send(("dp", kp, u, v))          # synchronous, no feeder thread
        return stop_ev.is_set()

    run_walker(rung, rep, w, Q, f, is_dp, canon, add, emit, stop_ev.is_set, st)
    conn.send(("stats", st))
    conn.close()


def run_procs(rung, rep, negation, Q, m):
    t0 = time.perf_counter()
    ms, Ms, setup_ops = solve_setup(rung, rep, negation, Q)
    stop_ev = CTX.Event()
    pipes = [CTX.Pipe(duplex=False) for _ in range(m)]
    procs = [CTX.Process(target=_proc_main, args=(rung, rep, w, Q, ms, Ms, negation, pipes[w][1], stop_ev))
             for w in range(m)]
    for p in procs:
        p.start()
    for _, wconn in pipes:
        wconn.close()                         # parent keeps only the read ends
    readers = [rconn for rconn, _ in pipes]
    store, k, stats, open_r = {}, None, [], list(readers)
    while k is None:
        for c in mp_wait(open_r):
            msg = c.recv()
            if msg[0] == "dp" and k is None:
                k = check(rung, store, msg[1], msg[2], msg[3], Q)
            elif msg[0] == "stats":
                stats.append(msg[1]); open_r.remove(c)
    t_solve = time.perf_counter()
    stop_ev.set()
    while open_r:                             # drain to each worker's final stats
        for c in mp_wait(open_r):
            try:
                msg = c.recv()
            except EOFError:
                open_r.remove(c); continue
            if msg[0] == "stats":
                stats.append(msg[1]); open_r.remove(c)
    for p in procs:
        p.join()
    t_join = time.perf_counter()
    return {"k": k, "wall_solve": t_solve - t0, "wall_join": t_join - t0,
            "ops_total": setup_ops + sum(s["ops"] for s in stats),
            "ops_max_worker": max(s["ops"] for s in stats), "workers": stats,
            "dps_total": sum(s["dps"] for s in stats)}


# ----------------------------------------------------------------------------- controls
def _probe_main(rung, k, resq):
    E = rung.E
    X, S = rung.G, pari.ellmul(E, rung.G, 3)
    t = time.perf_counter()
    for _ in range(k):
        X = pari.elladd(E, X, S)
        rung.key(X)
    resq.put(time.perf_counter() - t)


def scaling_probe(rung, total, p):
    resq = CTX.Queue()
    t0 = time.perf_counter()
    procs = [CTX.Process(target=_probe_main, args=(rung, total // p, resq)) for _ in range(p)]
    for pr in procs:
        pr.start()
    inner = [resq.get() for _ in range(p)]
    for pr in procs:
        pr.join()
    return {"p": p, "wall": time.perf_counter() - t0, "worker_inner": inner}


def _noop(q):
    q.put(0)


def spawn_probe(m):
    q = CTX.Queue()
    t0 = time.perf_counter()
    ps = [CTX.Process(target=_noop, args=(q,)) for _ in range(m)]
    for p in ps:
        p.start()
    for _ in range(m):
        q.get()
    for p in ps:
        p.join()
    return time.perf_counter() - t0


# ----------------------------------------------------------------------------- driver
def main():
    host = {"nproc": os.cpu_count(), "platform": platform.platform(), "python": sys.version.split()[0],
            "pari": ".".join(map(str, pari.version())), "loadavg_start": open("/proc/loadavg").read().split()[:3],
            "isolation": "L0: dedicated-vCPU KVM cloud VM, idle, not isolated (no isolab run)"}
    rungs = ([] if DRY else [ledger_rung()]) + [ladder_rung(b) for b in MAN["ladder_bits"]]
    rows, commits = [], {}
    for rung in rungs:
        arms = [("inproc", None, False), ("proc1a", 1, False), ("proc1b", 1, False),
                ("proc2", 2, False), ("proc4", 4, False)]
        if rung.negation_arms:
            arms += [(a + "_neg", m, True) for a, m, _ in arms]
        for rep in range(MAN["replicates"]):
            if hasattr(rung, "fixed_Q"):
                Q, commit = rung.fixed_Q, "ledger fixture target (committed in deg513_ledger.json)"
            else:   # evaluator custody: k is derived, used once to form Q, committed, and not kept
                Q = pari.ellmul(rung.E, rung.G, random.Random(H("secret", rung.name, rep)).randrange(2, rung.n - 1))
                commit = hashlib.sha256(str(random.Random(H("secret", rung.name, rep)).randrange(2, rung.n - 1)).encode()).hexdigest()
            commits[f"{rung.name}/{rep}"] = commit
            order = list(arms)
            random.Random(H("order", rung.name, rep)).shuffle(order)
            for arm, m, negation in order:
                res = run_inproc(rung, rep, negation, Q) if m is None else run_procs(rung, rep, negation, Q, m)
                res["verified"] = res["k"] is not None and rung.key(pari.ellmul(rung.E, rung.G, res["k"])) == rung.key(Q)
                rows.append({"rung": rung.name, "bits": rung.n.bit_length(), "n": rung.n, "D": rung.D,
                             "rep": rep, "arm": arm, "m": m or 1, "negation": negation, **res})
            print(f"{rung.name} rep {rep}: " + " ".join(
                f"{r['arm']}={r['wall_solve']*1e3:.1f}ms" for r in rows if r["rung"] == rung.name and r["rep"] == rep),
                flush=True)
    probe_rung = rungs[-1]
    probe = [scaling_probe(probe_rung, MAN["probe_adds"], p) for _ in range(MAN["probe_reps"]) for p in (1, 2, 4)]
    spawn = [{"m": m, "wall": spawn_probe(m)} for _ in range(MAN["spawn_reps"]) for m in (1, 2, 4)]
    # reveal: recompute each secret and check the commitment and the recovered logs
    reveal_ok = True
    for r in rows:
        if r["rung"].startswith("ladder"):
            k_true = random.Random(H("secret", r["rung"], r["rep"])).randrange(2, r["n"] - 1)
            reveal_ok &= (r["k"] == k_true)
    host["loadavg_end"] = open("/proc/loadavg").read().split()[:3]
    rec = {"schema": "p192-gate-rho-dp-parallel/v1", "dry_run": DRY, "manifest_sha256": MAN_SHA,
           "manifest": MAN, "host": host,
           "rungs": [{"name": r.name, "q": r.q, "a": r.a, "b": r.b, "n": r.n, "D": r.D,
                      "G": list(r.key(r.G))} for r in rungs],
           "secret_commitments": commits, "rows": rows, "scaling_probe": probe, "spawn_probe": spawn,
           "reveal_all_ladder_logs_equal_committed_secret": reveal_ok}
    json.dump(rec, open(OUT, "w"), indent=1, default=str)
    print("rows", len(rows), "| all verified:", all(r["verified"] for r in rows), "| reveal ok:", reveal_ok)


if __name__ == "__main__":
    main()
