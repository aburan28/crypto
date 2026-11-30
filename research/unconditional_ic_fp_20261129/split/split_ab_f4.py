#!/usr/bin/env python3
"""Paired A/B, full S_{m+1} vs split S_3 chain (and tree for m = 4), solved by the
in-house Rust F4 (`crypto_lib::cryptanalysis::f4_fp::solve`, example
`split_semaev_f4`), single-threaded (RAYON_NUM_THREADS=1).

Instances, arms, polynomial construction and seeds are those of split_ab.py
(sha256("split-ab/v1|b|m|i")); only the solver changes. f4_fp.solve returns the
F_p-rational solutions, so the gate is on X-projections:
  proj(CHAIN) == proj(TREE) == {X in sols(FULL) : the chain has an F_p partial-sum witness},
checked independently in Python (FULL's X-tuples must also satisfy S_{m+1} = 0 by brute
evaluation of the chain resultant condition for m = 3)."""
import json, os, subprocess, sys, tempfile, time
import sympy as sp
from split_ab import instance, full_poly, systems, S3coef

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
BIN = os.path.join(ROOT, "target/release/examples/split_semaev_f4")

def fast_terms(vars_, poly, p):
    """Parse an expanded Singular polynomial string (no parentheses) into [[exps], coef]."""
    import re
    idx = {name: j for j, name in enumerate(vars_)}
    acc = {}
    for sign, body in re.findall(r"([+-]?)([^+-]+)", poly.replace(" ", "")):
        c, e = 1, [0] * len(vars_)
        for f in body.split("*"):
            if f[0].isdigit(): c *= int(f)
            else:
                name, _, ex = f.partition("^"); e[idx[name]] += int(ex) if ex else 1
        c = (-c if sign == "-" else c) % p
        acc[tuple(e)] = (acc.get(tuple(e), 0) + c) % p
    return [[list(k), c] for k, c in acc.items() if c]

def terms(vars_, poly, p):
    if "(" not in poly:
        return fast_terms(vars_, poly, p)
    v = sp.symbols(vars_)
    P = sp.Poly(sp.sympify(poly.replace("^", "**")), *v, modulus=p)
    return [[list(map(int, mon)), int(c) % p] for mon, c in P.terms()]

def run_arm(vars_, polys, p, max_degree, deadline):
    body = {"p": p, "n_vars": len(vars_), "polys": [terms(vars_, q, p) for q in polys], "max_degree": max_degree, "deadline_s": deadline}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(body, fh); path = fh.name
    t = time.perf_counter()
    mem = int(os.environ.get("SPLIT_AB_MEM_GIB", "0"))
    def limit():  # address-space cap so a run that outgrows memory fails cleanly instead of OOM-killing
        if mem:
            import resource
            resource.setrlimit(resource.RLIMIT_AS, (mem << 30, mem << 30))
    try:
        out = subprocess.run([BIN, path], capture_output=True, text=True, timeout=deadline + 30,
                             env=dict(os.environ, RAYON_NUM_THREADS="1"), preexec_fn=limit)
        lines = out.stdout.strip().splitlines()
        if out.returncode != 0 or not lines:
            # no report: allocation failure under the cap, OOM kill, or crash -- recorded as unfinished
            r = dict(status="memory_limit" if ("memory allocation" in out.stderr or out.returncode in (-6, 134)) else f"rc{out.returncode}",
                     wall_s=time.perf_counter() - t, stderr_tail=out.stderr[-300:], mem_cap_gib=mem)
        else:
            r = json.loads(lines[-1]); r["process_wall_s"] = time.perf_counter() - t
            r["status"] = "timeout" if r["timed_out"] else ("undetermined" if r["verdict"] == "undetermined" else "ok")
    except subprocess.TimeoutExpired:
        r = dict(status="killed", wall_s=deadline + 30)
    finally:
        os.unlink(path)
    return r

def roots_quad(c, p):
    a2, a1, a0 = c
    return {y for y in range(p) if (a2 * y * y + a1 * y + a0) % p == 0} if p < 5000 else None

def chain_witness(inst, X):
    """Does the S_3 chain have an F_p assignment of the partial sums for this X?"""
    p, A, B, xR, m = inst["p"], inst["A"], inst["B"], inst["xR"], inst["m"]
    def S3(u, v, w): return ((u - v) ** 2 * w * w - 2 * ((u + v) * (u * v + A) + 2 * B) * w + (u * v - A) ** 2 - 4 * B * (u + v)) % p
    def ys(u, v):  # F_p roots w of S3(u, v, w)
        a2, a1, a0 = S3coef(u, v, A, B, p)
        if a2 == 0:
            return {(-a0) * pow(a1, -1, p) % p} if a1 else ({w for w in range(p)} if a0 == 0 else set())
        d = (a1 * a1 - 4 * a2 * a0) % p
        if d == 0: return {(-a1) * pow(2 * a2, -1, p) % p}
        if pow(d, (p - 1) // 2, p) != 1: return set()
        s = next(r for r in range(p) if r * r % p == d) if p < 70000 else sqrt_ts(d, p)
        inv = pow(2 * a2, -1, p)
        return {(-a1 + s) * inv % p, (-a1 - s) * inv % p}
    cur = ys(X[0], X[1])
    for j in range(2, m - 1):
        cur = set().union(*[ys(y, X[j]) for y in cur]) if cur else set()
    return any(S3(y, X[m - 1], xR) == 0 for y in cur)

def sqrt_ts(n, p):
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = next(z for z in range(2, p) if pow(z, (p - 1) // 2, p) == p - 1)
    M, c, t, R = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (M - i - 1), p); M, c, t, R = i, b * b % p, t * b * b % p, R * b % p
    return R

if __name__ == "__main__":
    cfg = json.load(open(sys.argv[1])); outp = sys.argv[2]
    rows = []
    jobs = [(int(m), b, None) for m, bits in cfg.get("ladder", {}).items() for b in bits]
    jobs += [(int(m), spec["b"], k) for m, spec in cfg.get("k_sweep", {}).items() for k in spec["k"]]
    for m, b, kov in jobs:
        for i in range(cfg["instances"]):
            inst = instance(b, m, i, kov)
            fullp, build = full_poly(inst)
            sysd = systems(inst, fullp)
            D = cfg["max_degree_mult"] * inst["k"] + cfg["max_degree_add"]
            arms = ["full"] + [a for a in sysd if a != "full"]
            order = arms if i % 2 == 0 else arms[::-1]
            order = order + [order[0]]
            res = []
            for slot, a in enumerate(order):
                v, ps = sysd[a]
                r = run_arm(v, ps, inst["p"], D, cfg["deadline_s"])
                r.update(arm=a, slot=slot); res.append(r)
            proj = {}
            for r in res:
                if r["status"] == "ok":
                    proj.setdefault(r["arm"], set()).update(tuple(s[:m]) for s in r["solutions"])
            gate = None
            if "full" in proj:
                want = {X for X in proj["full"] if chain_witness(inst, X)}
                gate = all(proj[a] == want for a in proj if a != "full")
            for r in res: r.pop("solutions", None)
            row = dict({k: inst[k] for k in ("b", "m", "i", "p", "k", "A", "B", "N", "xR")}, k_override=kov, max_degree=D,
                       build_s=build, gate=gate, full_proj=len(proj.get("full", ())), chain_proj=len(proj.get("chain", ())), runs=res)
            rows.append(row)
            print(json.dumps({k: row[k] for k in ("b", "m", "i", "p", "k")}),
                  [(r["arm"], r["status"], round(r["wall_s"], 3), r.get("solving_degree"), r.get("max_rows"), r.get("max_cols")) for r in res],
                  "proj", row["full_proj"], row["chain_proj"], "gate", gate, file=sys.stderr, flush=True)
            json.dump(rows, open(outp, "w"), indent=0)
