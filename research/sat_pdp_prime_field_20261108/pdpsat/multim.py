"""Decomposition into m >= 3 points: a witness tree, and the exponent per m.

Why larger m matters. With m points and a factor base of x < 2^ell, a target
decomposes with probability about 2^(m ell) / (m! p), so ell ~ L / m and the
number of relations needed, about 2^ell, shrinks as m grows. Index calculus
beats Pollard rho only if one decomposition costs less than p^(1/2 - 1/m).
If the solver's work grows like 2^(e m ell), that is the condition
e < 1/2 - 1/m, and e is what this module measures for m = 3 .. 9. (For
reference, enumerating m - 1 points and looking the last one up is
e = (m - 1) / m, and meet-in-the-middle is e = 1/2.)

Encoding. The m unknowns x_i (ell bits each) are the leaves of a binary tree;
every internal node except the root carries a witness T, a free element of
F_p (L bits, T < p), and asserts S_3(u, v, T) = 0 for its two children u, v,
written in e1 = u + v, e2 = u v; the root asserts S_3(u, v, x_R) = 0. The tree
is balanced (`shape="tree"`, depth ceil(log2 m)) or left-deep (`shape="chain"`,
the encoding of encode.py). Either way there are m - 2 witnesses.

Soundness. With the factor-base table (every leaf the abscissa of a rational
point) every witness is the abscissa of a rational point too (x(P + Q) and
x(P - Q) are in F_p for rational P, Q), so every model is a genuine
decomposition up to signs. Strict ordering x_1 < ... < x_m removes the m!
orderings and the degenerate solutions with a cancelling pair P - P; it also
drops decompositions with a repeated point, which index calculus does not need.
"""

from __future__ import annotations

import json
import math
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from .cnf import CNF, Bits
from .ecc import Curve, legendre
from .encode import Encoding, Options, PolyBuilder
from .semaev import S3_SYMMETRIC


@dataclass(frozen=True)
class MultiOptions:
    shape: str = "tree"  # "tree" or "chain"
    strict: bool = True
    table: bool = True
    reduce: str = "lazy"  # as in encode.Options
    modular: str = "witness"
    # Two-level factor base: every witness is a `witness_bits`-bit number (T < 2^w), implemented by
    # simply allocating w variables instead of L. None (or w >= L) = the unbounded witness tree.
    witness_bits: int | None = None
    # Index (in order of creation, pre-order) of one witness that stays L bits wide (large prime).
    large_witness: int | None = None


def _tree(leaves: list, shape: str):
    """Nested pairs: a leaf is an index, a node is (left, right)."""
    if len(leaves) == 1:
        return leaves[0]
    if shape == "chain":
        node = (leaves[0], leaves[1])
        for leaf in leaves[2:]:
            node = (node, leaf)
        return node
    mid = len(leaves) // 2
    return (_tree(leaves[:mid], shape), _tree(leaves[mid:], shape))


def encode_multi(E: Curve, R: tuple[int, int], ell: int, m: int, mo: MultiOptions = MultiOptions()) -> Encoding:
    if m < 2:
        raise ValueError("m >= 2")
    if R is None or R[1] == 0:
        raise ValueError("the target must have order greater than 2")
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    cnf = CNF()
    opts = Options(symmetry=mo.strict, table=mo.table, reduce=mo.reduce, modular=mo.modular)
    enc = Encoding(cnf, E, R, ell, m, opts)
    enc.xs = [cnf.vars(ell) for _ in range(m)]
    for lo, hi in zip(enc.xs, enc.xs[1:]):
        if mo.strict:
            cnf.assert_true(cnf.less_than(lo, hi))
        else:
            cnf.assert_true(-cnf.less_than(hi, lo))
    if mo.table:
        for x in range(1 << ell):
            if x >= p or legendre(E.rhs(x), p) == -1:
                for bits in enc.xs:
                    cnf.exclude(bits, x)
    limit = opts.width_limit(L)

    def node_value(node) -> Bits:
        """The bit-vector carried by a node: a leaf's x, or a fresh witness asserted below."""
        if isinstance(node, int):
            return enc.xs[node]
        idx = len(enc.witnesses)
        w = L
        if mo.witness_bits is not None and idx != mo.large_witness:
            w = min(L, mo.witness_bits)
        t = cnf.vars(w)
        if w == L or (1 << w) > p:
            cnf.assert_less_than_const(t, p)
        enc.witnesses.append(t)
        link(node, t)
        return t

    def link(node, w) -> None:
        u = node_value(node[0])
        v = node_value(node[1])
        builder = PolyBuilder(cnf, p, limit, mo.modular)
        e1 = cnf.add(u, v)
        e2 = builder.maybe_reduce(cnf.mul(u, v))
        builder.assert_zero(S3_SYMMETRIC, [e1, e2, w], a, b)

    link(_tree(list(range(m)), mo.shape), R[0])
    return enc


# ---------------------------------------------------------------------------
# One job, run in a subprocess so a timeout is a hard kill


def run_job(job: dict) -> dict:
    from .instances import instance
    from .solve import solve
    from .truth import decompositions

    inst = instance(job["bits"], "random", job["target"])
    m, ell = job["m"], job["ell"]
    opts = dict(job.get("options", {}))
    encoding = opts.pop("encoding", "witness")
    t0 = time.perf_counter()
    if encoding == "lookup":
        from .lookup import encode_lookup

        enc = encode_lookup(inst.E, inst.R, ell, m)
    else:
        enc = encode_multi(inst.E, inst.R, ell, m, MultiOptions(**opts))
    build = time.perf_counter() - t0
    res = solve(enc, job.get("solver", "cadical195"))
    out = {**job, "instance": inst.name, "p": inst.E.p, "build_time": build, "status": res.status,
           "solve_time": res.solve_time, "conflicts": res.conflicts, "decisions": res.decisions,
           "nvars": res.nvars, "nclauses": res.nclauses, "spurious": res.spurious,
           "xs": list(res.xs) if res.xs else None}
    if (2 ** ell) ** (m - 1) <= 2 ** 21:
        t0 = time.perf_counter()
        truth = [t for t in decompositions(inst.E, inst.R, ell, m) if len(set(t)) == m]
        out["brute_force_time"] = time.perf_counter() - t0
        out["truth_status"] = "sat" if truth else "unsat"
        out["agrees"] = (res.status == "sat") == bool(truth) and (res.xs is None or tuple(sorted(res.xs)) in truth)
    return out


def _subprocess(job: dict) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.multim", "job", json.dumps(job)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=job["timeout"] + 30,
                              cwd=Path(__file__).resolve().parent.parent)
    except subprocess.TimeoutExpired:
        return {**job, "status": "timeout", "solve_time": job["timeout"]}
    if proc.returncode != 0:
        return {**job, "status": "error", "stderr": proc.stderr[-1500:]}
    return json.loads(proc.stdout)


def run(plan: list[tuple[int, list[tuple[int, int]]]], variants: dict[str, dict], out_path: str,
        targets: int = 6, timeout: int = 900, workers: int = 3, log=print) -> None:
    """For each m and its ascending (field bits, ell) pairs, run all targets of all variants;
    once every job of a variant at one size times out, skip that variant at larger sizes."""
    done = set()
    if Path(out_path).exists():
        for line in open(out_path):
            r = json.loads(line)
            done.add((r["m"], r["bits"], r["ell"], r["variant"], r["target"]))
    with open(out_path, "a") as f:
        for m, sizes in plan:
            alive = set(variants)
            for bits, ell in sizes:
                jobs = [{"m": m, "bits": bits, "ell": ell, "target": t, "variant": v, "options": o,
                         "timeout": timeout} for v, o in variants.items() if v in alive for t in range(targets)
                        if (m, bits, ell, v, t) not in done]
                if not jobs:
                    continue
                with ThreadPoolExecutor(workers) as pool:
                    results = list(pool.map(_subprocess, jobs))
                for r in results:
                    f.write(json.dumps(r) + "\n")
                    f.flush()
                    log(f"m={m} {bits}b ell={ell} {r['variant']:>15} t{r['target']} {r['status']:>7} "
                        f"{r.get('solve_time', 0):8.1f}s {r.get('conflicts', 0):>10} conflicts "
                        f"truth={r.get('truth_status', '-')} agree={r.get('agrees', '-')}")
                for v in list(alive):
                    rs = [r for r in results if r["variant"] == v]
                    if rs and all(r["status"] == "timeout" for r in rs):
                        alive.discard(v)
                        log(f"m={m}: variant {v} timed out on every target at {bits} bits, ell={ell}; skipping larger sizes")
                if not alive:
                    break


# The index-calculus regime: ell chosen so that 2^(m ell) is about m! p, one expected
# decomposition per target. Two or three sizes per m for the fitted exponent.
DIAGONAL = [
    (4, [(12, 4), (16, 5), (20, 6)]),
    (5, [(13, 4), (18, 5)]),
    (6, [(14, 4), (20, 5)]),
    (7, [(16, 4), (23, 5)]),
    (8, [(17, 4), (25, 5)]),
    (9, [(18, 4)]),
]
# m = 4, the two causes separated: candidate count at a fixed witness width, and witness
# width at a fixed candidate count.
FIXED_P = [(4, [(10, 3), (10, 4), (10, 5), (10, 6)])]
FIXED_ELL = [(4, [(8, 4), (10, 4), (12, 4), (14, 4), (16, 4)])]
SHAPES = [(4, [(12, 4)]), (5, [(13, 4)])]


def summary(rows: list[dict]) -> str:
    geo = lambda xs: math.exp(statistics.fmean(math.log(max(x, 1)) for x in xs))
    lines = ["| m | bits | ell | variant | n | sat / unsat / timeout | median time (s) | geo-mean conflicts | conflicts / 2^(m ell) | brute force (s) | agree |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    keys = sorted({(r["m"], r["bits"], r["ell"], r["variant"]) for r in rows})
    for m, bits, ell, v in keys:
        g = [r for r in rows if (r["m"], r["bits"], r["ell"], r["variant"]) == (m, bits, ell, v)]
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        sat = sum(r["status"] == "sat" for r in g)
        uns = sum(r["status"] == "unsat" for r in g)
        c = geo([r["conflicts"] for r in fin]) if fin else None
        bf = [r["brute_force_time"] for r in g if "brute_force_time" in r]
        ag = [r["agrees"] for r in fin if "agrees" in r]
        lines.append(f"| {m} | {bits} | {ell} | {v} | {len(g)} | {sat} / {uns} / {len(g) - sat - uns} | "
                     f"{statistics.median(r['solve_time'] for r in fin):.1f} | " if fin else
                     f"| {m} | {bits} | {ell} | {v} | {len(g)} | {sat} / {uns} / {len(g) - sat - uns} | - | ")
        lines[-1] += (f"{c:,.0f} | {c / 2 ** (m * ell):.2f} | " if c else "- | - | ")
        lines[-1] += (f"{statistics.median(bf):.3f} | " if bf else "- | ") + ("-" if not ag else ("yes" if all(ag) else "NO")) + " |"
    lines += ["", "Fitted exponent e: least-squares slope of log2(conflicts) against m*ell over finished UNSAT runs.",
              "Index calculus beats rho only if e < 1/2 - 1/m.", "",
              "| m | variant | sizes | points | e (UNSAT) | threshold 1/2 - 1/m |", "|---|---|---|---|---|---|"]
    for m, v in sorted({(r["m"], r["variant"]) for r in rows}):
        pts = [(r["m"] * r["ell"], math.log2(max(r["conflicts"], 1))) for r in rows
               if r["m"] == m and r["variant"] == v and r["status"] == "unsat"]
        xs = {x for x, _ in pts}
        if len(xs) >= 2:
            mx = statistics.fmean(x for x, _ in pts)
            my = statistics.fmean(y for _, y in pts)
            slope = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
            lines.append(f"| {m} | {v} | {len(xs)} | {len(pts)} | {slope:.2f} | {0.5 - 1 / m:.2f} |")
        else:
            lines.append(f"| {m} | {v} | {len(xs)} | {len(pts)} | - | {0.5 - 1 / m:.2f} |")
    return "\n".join(lines)


if __name__ == "__main__":
    if sys.argv[1] == "job":
        print(json.dumps(run_job(json.loads(sys.argv[2]))))
    elif sys.argv[1] == "grid":
        name = sys.argv[2]
        tree = {"tree": {}}
        if name == "diagonal":
            run(DIAGONAL, tree, "results/multim_diagonal.jsonl", timeout=1200)
        elif name == "fixed":
            run(FIXED_P, tree, "results/multim_fixed_p.jsonl", timeout=1200)
            run(FIXED_ELL, tree, "results/multim_fixed_ell.jsonl", timeout=1200)
        elif name == "shapes":
            run(SHAPES, {"tree": {}, "chain": {"shape": "chain"},
                         "tree-eager-rest": {"reduce": "eager", "modular": "restoring"}},
                "results/multim_shapes.jsonl", timeout=1200)
        elif name == "lookup":
            run(DIAGONAL, {"lookup": {"encoding": "lookup"}}, "results/multim_lookup.jsonl", timeout=1200, workers=2)
        print(f"GRID-DONE {name}", flush=True)
    elif sys.argv[1] == "report":
        rows = [json.loads(l) for f in sys.argv[2:] for l in open(f)]
        print(summary(rows))
