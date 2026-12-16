"""Algebraic factor bases for the point decomposition problem (Petit-Kosters-Messeng style).

The interval factor base FB_int = {P : x(P) < 2^ell} has no algebraic structure. Here the
factor base is FB_H = {P : x(P) in H}, H a multiplicative subgroup of F_p^* of order k
dividing p - 1 (k about 2^ell, so |FB_H| is about |FB_int|). Five encodings of the same
decomposition problem  +-P_1 +- ... +- P_m = R  (m = 2, 3) differ only in how the leaves
are constrained; the group-law part (Semaev S_3 chain for m = 2, direct S_4 for m = 3) is
the one of encode.py.

  interval   (a) existing encoding: ell-bit leaves, table of non-points, x_1 <= ... <= x_m
  table      (b) L-bit leaves, every x not in FB_H forbidden, as an explicit table. With
                 table_mode "full" one clause per forbidden value (like the interval table),
                 with "cover" the forbidden set is covered by few dyadic-prefix clauses.
  power      (c) L-bit leaves, x < p, x^k == 1 mod p as a chain y_0 = x, y_{i+1} = y_i^{q_i}
                 mod p (prod q_i = k; squarings when k = 2^t). No curve table: the x-only
                 argument of encode.py already makes every model a genuine decomposition.
  exp-sqmul  (d) leaves are exponents j (w = ceil(log2 k) bits, j < k), x = g^j computed by
                 square-and-multiply with constants: x = prod_i (j_i ? g^(2^i) : 1) mod p.
  exp-mux    (d') same leaves, x = g^j through a constant multiplexer (relation clauses in
                 both directions, so that a known x also fixes j), no arithmetic at all.

For exponent leaves the symmetry breaking is j_1 <= ... <= j_m (x <-> j is a bijection on
H), and j with a non-point x = g^j are excluded by a table over w bits. The group-law
constraint always sees the x bit-vectors, so decode/block of encode.Encoding work unchanged.
"""

from __future__ import annotations

import bisect
import json
import math
import statistics
import subprocess
import sys
import time
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from .cnf import CNF, Bits
from .ecc import Curve, curve_order, factorize, is_prime, legendre
from .encode import Encoding, Options, PolyBuilder, encode
from .rng import Rng
from .semaev import S3_SYMMETRIC

FB_KINDS = ("interval", "table", "power", "exp-sqmul", "exp-mux")


@dataclass(frozen=True)
class AlgOptions:
    fb: str = "interval"
    symmetry: bool = True
    direct: bool = False  # m = 3: S_4 instead of the witness chain
    member_modular: str = "restoring"  # reduction used inside the x^k = 1 / g^j circuits
    table_mode: str = "full"  # "table": "full" or "cover"
    modular: str = "witness"  # reduction used for the S_3 / S_4 equations (as encode.Options)


# ---------------------------------------------------------------------------
# Subgroups and factor bases


def subgroup_generator(p: int, k: int) -> int:
    """The smallest g >= 2 of exact multiplicative order k (k | p - 1)."""
    if (p - 1) % k:
        raise ValueError("k must divide p - 1")
    primes = list(factorize(k)) if k > 1 else []
    for h in range(2, p):
        g = pow(h, (p - 1) // k, p)
        if g != 1 and all(pow(g, k // q, p) != 1 for q in primes):
            return g
        if k == 1:
            return 1
    raise ValueError("no generator")


def subgroup(p: int, k: int) -> list[int]:
    """The elements g^0, g^1, ..., g^(k-1) of the subgroup of order k."""
    g = subgroup_generator(p, k)
    out, v = [], 1
    for _ in range(k):
        out.append(v)
        v = v * g % p
    return out


def interval_base(E: Curve, ell: int) -> list[tuple[int, int]]:
    from .ecc import factor_base

    return factor_base(E, ell)


def subgroup_base(E: Curve, k: int) -> list[tuple[int, int]]:
    """Points (one per x, smaller y) with x in the subgroup of order k, sorted by x."""
    pts = [E.lift_x(x) for x in sorted(subgroup(E.p, k))]
    return [P for P in pts if P is not None]


def fb_decompositions(E: Curve, R, base, m: int) -> list[tuple[int, ...]]:
    """Brute force: all sorted m-tuples of base abscissas whose signed points sum to R."""
    by_x = {P[0]: P for P in base}
    xs = sorted(by_x)
    found: set[tuple[int, ...]] = set()

    def rec(target, remaining, min_x, prefix):
        if remaining == 1:
            if target is not None and target[0] >= min_x and target[0] in by_x:
                found.add(prefix + (target[0],))
            return
        for x in xs:
            if x < min_x:
                continue
            P = by_x[x]
            for t in (E.sub(target, P), E.add(target, P)):
                rec(t, remaining - 1, x, prefix + (x,))

    rec(R, m, 0, ())
    return sorted(found)


# ---------------------------------------------------------------------------
# Instances: one curve per field size whose p - 1 is divisible by 2^tmax


@dataclass
class AlgInstance:
    bits: int
    target: int
    E: Curve
    N: int
    G: tuple[int, int]
    R: tuple[int, int]

    @property
    def name(self) -> str:
        return f"{self.bits}b-alg-t{self.target}"


def _count_int(E: Curve, ell: int) -> int:
    return sum(1 for x in range(1 << ell) if legendre(E.rhs(x), E.p) == 1)


def _count_sub(E: Curve, k: int) -> int:
    return sum(1 for x in subgroup(E.p, k) if legendre(E.rhs(x), E.p) == 1)


def alg_curve(bits: int, ells: tuple[int, ...], candidates: int = 40) -> tuple[int, int, int, int]:
    """(p, a, b, N): p a `bits`-bit prime with 2^max(ells) | p - 1 (so a subgroup of order
    2^ell exists for every ell asked); E has prime order N != p. Of `candidates` such curves
    over that p, the one whose |FB_H| (k = 2^ell) is closest to |FB_int| for all ells is
    returned, so the two factor bases have (nearly) the same size on the same curve."""
    tmax = max(ells)
    rng = Rng(f"pdpsat/algfb/curve/{bits}")
    while True:
        p = (rng.bits(bits - tmax) | (1 << (bits - tmax - 1))) * (1 << tmax) + 1
        if p.bit_length() == bits and is_prime(p):
            break
    best = None
    seen = 0
    while seen < candidates:
        a, b = rng.below(p), rng.below(p)
        try:
            E = Curve(p, a, b)
        except ValueError:
            continue
        N = curve_order(E, rng)
        if N == p or not is_prime(N):
            continue
        seen += 1
        score = sum(abs(_count_sub(E, 1 << t) - _count_int(E, t)) / max(_count_int(E, t), 1) for t in ells)
        if best is None or score < best[0]:
            best = (score, p, a, b, N)
    return best[1:]


def alg_instance(curve: tuple[int, int, int, int], bits: int, target: int) -> AlgInstance:
    p, a, b, N = curve
    E = Curve(p, a, b)
    G = E.random_point(Rng(f"pdpsat/algfb/G/{bits}"))
    rng = Rng(f"pdpsat/algfb/target/{bits}/{target}")
    while True:
        k = rng.between(1, N - 1)
        R = E.mul(k, G)
        if R is not None and R[1] != 0:
            return AlgInstance(bits, target, E, N, G, R)


# ---------------------------------------------------------------------------
# Encoding


class AlgEncoding(Encoding):
    """encode.Encoding whose `xs` are the abscissa bit-vectors seen by the group law (for
    exponent leaves they are computed, not free); `leaves` are the free variables."""

    leaves: list[Bits]


def forbid_complement(cnf: CNF, bits: Bits, allowed: list[int]) -> None:
    """Clauses that allow exactly the values in `allowed` (sorted) and nothing else, one clause
    per maximal aligned dyadic block of forbidden values."""
    w = len(bits)

    def rec(lo: int, width: int) -> None:
        i = bisect.bisect_left(allowed, lo)
        has = i < len(allowed) and allowed[i] < lo + (1 << width)
        if not has:
            # every value with these high bits is forbidden
            cnf.clause(*[(-bits[b] if (lo >> b) & 1 else bits[b]) for b in range(width, w)])
            return
        if width == 0:
            return
        rec(lo, width - 1)
        rec(lo + (1 << (width - 1)), width - 1)

    rec(0, w)


def _members_chain(cnf: CNF, x: Bits, p: int, k: int, modular: str) -> None:
    """Assert x^k == 1 mod p as a chain of prime powerings (x < p must be asserted by the caller)."""
    if k == 1:
        cnf.assert_equal(x, cnf.const(1))
        return
    primes = sorted(q for q, e in factorize(k).items() for _ in range(e))
    L = p.bit_length()
    y = x
    for idx, q in enumerate(primes):
        pw = cnf.square(y) if q == 2 else y
        if q > 2:
            for _ in range(q - 1):
                pw = cnf.mul(pw, y)
        if idx < len(primes) - 1:
            y = cnf.reduce(pw, p, modular)
        elif modular == "witness":
            qv = cnf.vars(max(1, len(pw) - L + 1))
            cnf.assert_equal(cnf.sum_rows([(0, cnf.mul_const(qv, p)), (0, [cnf.TRUE])]), pw)
        else:
            cnf.assert_equal(cnf.reduce(pw, p, modular), cnf.const(1, L))


def _exp_sqmul(cnf: CNF, j: Bits, p: int, g: int, modular: str) -> Bits:
    """x = g^j mod p, x = prod_i (j_i ? g^(2^i) : 1), each factor a constant mux of one bit."""
    L = p.bit_length()
    prod: Bits | None = None
    c = g
    for ji in j:
        one, cb = cnf.const(1, L), cnf.const(c, L)
        factor = []
        for o, d in zip(one, cb):
            if o == d:
                factor.append(o)
            else:
                factor.append(ji if d == cnf.TRUE else -ji)
        prod = factor if prod is None else cnf.reduce(cnf.mul(prod, factor), p, modular)
        c = c * c % p
    return prod if prod is not None else cnf.const(1, L)


def _exp_mux(cnf: CNF, j: Bits, p: int, g: int, k: int) -> Bits:
    """x = g^j for j < k through relation clauses: j = v -> x = g^v, and x = g^v -> j = v."""
    L = p.bit_length()
    x = cnf.vars(L)
    v_x = 1
    for v in range(k):
        jne = [(-j[b] if (v >> b) & 1 else j[b]) for b in range(len(j))]  # clause literals: j != v
        xne = [(-x[b] if (v_x >> b) & 1 else x[b]) for b in range(L)]  # x != g^v
        for b in range(L):
            cnf.clause(*jne, x[b] if (v_x >> b) & 1 else -x[b])
        for b in range(len(j)):
            cnf.clause(*xne, j[b] if (v >> b) & 1 else -j[b])
        v_x = v_x * g % p
    return x


def encode_alg(E: Curve, R, m: int, k: int, opts: AlgOptions = AlgOptions(), ell: int | None = None) -> AlgEncoding:
    """Encode the decomposition of R into m points of FB_H (|H| = k), or of FB_int (x < 2^ell)
    when opts.fb == "interval"."""
    if m not in (2, 3):
        raise ValueError("m = 2 or 3")
    if opts.direct and m != 3:
        raise ValueError("direct needs m = 3")
    if R is None or R[1] == 0:
        raise ValueError("the target must have order greater than 2")
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    if opts.fb == "interval":
        ell = ell if ell is not None else (k.bit_length() - 1)
        base = encode(E, R, ell, m, Options(symmetry=opts.symmetry, table=True, direct=opts.direct, modular=opts.modular))
        out = AlgEncoding(base.cnf, E, R, ell, m, base.options)
        out.xs, out.witnesses, out.leaves = base.xs, base.witnesses, base.xs
        return out

    cnf = CNF()
    enc = AlgEncoding(cnf, E, R, ell or 0, m, Options(symmetry=opts.symmetry, table=True, direct=opts.direct))
    allowed_x = sorted(x for x in subgroup(p, k) if legendre(E.rhs(x), p) == 1)

    def order(bitsets: list[Bits]) -> None:
        if opts.symmetry:
            for lo, hi in zip(bitsets, bitsets[1:]):
                cnf.assert_true(-cnf.less_than(hi, lo))

    if opts.fb in ("table", "power"):
        enc.leaves = [cnf.vars(L) for _ in range(m)]
        enc.xs = enc.leaves
        order(enc.leaves)
        for x in enc.leaves:
            if opts.fb == "table":
                if opts.table_mode == "cover":
                    forbid_complement(cnf, x, allowed_x)
                else:
                    aset = set(allowed_x)
                    for v in range(1 << L):
                        if v not in aset:
                            cnf.exclude(x, v)
            else:
                cnf.assert_less_than_const(x, p)
                _members_chain(cnf, x, p, k, opts.member_modular)
    elif opts.fb in ("exp-sqmul", "exp-mux"):
        g = subgroup_generator(p, k)
        w = max(1, (k - 1).bit_length())
        enc.leaves = [cnf.vars(w) for _ in range(m)]
        order(enc.leaves)
        # exponents whose x is not the abscissa of a rational point (and j >= k) are forbidden
        pw, bad = 1, []
        for jv in range(1 << w):
            if jv >= k or legendre(E.rhs(pw), p) != 1:
                bad.append(jv)
            if jv < k:
                pw = pw * g % p
        enc.xs = []
        for jb in enc.leaves:
            for jv in bad:
                cnf.exclude(jb, jv)
            if opts.fb == "exp-sqmul":
                enc.xs.append(_exp_sqmul(cnf, jb, p, g, opts.member_modular))
            else:
                enc.xs.append(_exp_mux(cnf, jb, p, g, k))
    else:
        raise ValueError(f"unknown factor base kind {opts.fb!r}")

    # the group law on the abscissae xs (as in encode.encode)
    if opts.direct:
        from .elimination import s4_symmetric

        x1, x2, x3 = enc.xs
        builder = PolyBuilder(cnf, p, None, opts.modular)
        e1 = cnf.sum_rows([(0, x1), (0, x2), (0, x3)])
        e2 = cnf.sum_rows([(0, cnf.mul(x1, x2)), (0, cnf.mul(x1, x3)), (0, cnf.mul(x2, x3))])
        e3 = cnf.mul(cnf.mul(x1, x2), x3)
        builder.assert_zero(s4_symmetric(p, a, b, R[0]), [e1, e2, e3], a, b)
        return enc
    links: list[tuple[Bits, Bits, Bits | int]] = []
    if m == 2:
        links.append((enc.xs[0], enc.xs[1], R[0]))
    else:
        t = cnf.vars(L)
        cnf.assert_less_than_const(t, p)
        enc.witnesses = [t]
        links.append((enc.xs[0], enc.xs[1], t))
        links.append((t, enc.xs[2], R[0]))
    for u, v, w_ in links:
        builder = PolyBuilder(cnf, p, None, opts.modular)
        e1 = cnf.add(u, v)
        e2 = cnf.mul(u, v)
        builder.assert_zero(S3_SYMMETRIC, [e1, e2, w_], a, b)
    return enc


# ---------------------------------------------------------------------------
# Jobs (one subprocess each, so a timeout is a hard kill)

VARIANTS: dict[str, dict] = {
    "a-interval": {"fb": "interval"},
    "b-table": {"fb": "table"},
    "b2-cover": {"fb": "table", "table_mode": "cover"},
    "c-power": {"fb": "power"},
    "d-sqmul": {"fb": "exp-sqmul"},
    "d2-mux": {"fb": "exp-mux"},
}

# bits -> (ell for m = 2, ell for m = 3): 2^(m ell) near p resp. a few times p
ELLS = {10: (5, 3), 12: (6, 4), 14: (7, 5), 16: (8, 5)}
GIVE_UP = 2  # a variant whose first GIVE_UP targets at a size all time out is not run further


@lru_cache(maxsize=None)
def curve_for(bits: int) -> tuple[int, int, int, int]:
    return alg_curve(bits, tuple(sorted(set(ELLS[bits]))))


def run_job(job: dict) -> dict:
    from .solve import solve

    bits, m, ell = job["bits"], job["m"], job["ell"]
    inst = alg_instance(tuple(job["curve"]), bits, job["target"])
    opts = AlgOptions(direct=(m == 3), **VARIANTS[job["variant"]])
    k = 1 << ell
    t0 = time.perf_counter()
    enc = encode_alg(inst.E, inst.R, m, k, opts, ell=ell)
    build = time.perf_counter() - t0
    res = solve(enc, "cadical195")
    interval = opts.fb == "interval"
    base = interval_base(inst.E, ell) if interval else subgroup_base(inst.E, k)
    t0 = time.perf_counter()
    truth = fb_decompositions(inst.E, inst.R, base, m)
    return {**job, "instance": inst.name, "p": inst.E.p, "N": inst.N, "fb_size": len(base),
            "fb_interval": len(interval_base(inst.E, ell)), "fb_subgroup": len(subgroup_base(inst.E, k)),
            "build_time": build, "status": res.status, "solve_time": res.solve_time,
            "conflicts": res.conflicts, "decisions": res.decisions, "nvars": res.nvars,
            "nclauses": res.nclauses, "spurious": res.spurious, "xs": list(res.xs) if res.xs else None,
            "truth_status": "sat" if truth else "unsat", "truth_count": len(truth),
            "brute_force_time": time.perf_counter() - t0,
            "agrees": (res.status == "sat") == bool(truth) and (res.xs is None or tuple(sorted(res.xs)) in truth)}


def _subprocess(job: dict) -> dict:
    cmd = [sys.executable, "-m", "pdpsat.algfb", "job", json.dumps(job)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=job["timeout"],
                              cwd=Path(__file__).resolve().parent.parent)
    except subprocess.TimeoutExpired:
        return {**job, "status": "timeout", "solve_time": job["timeout"]}
    if proc.returncode != 0:
        return {**job, "status": "error", "stderr": proc.stderr[-1500:]}
    return json.loads(proc.stdout.strip().splitlines()[-1])


def run(plan: list[tuple[int, int]], variants: list[str], out_path: str, targets: int = 6,
        timeout: int = 300, log=print) -> None:
    """plan: ascending (m, bits) pairs. One job at a time (a single core). A variant that times
    out on every target at one size is skipped at larger sizes of the same m."""
    done = set()
    if Path(out_path).exists():
        for line in open(out_path):
            r = json.loads(line)
            done.add((r["m"], r["bits"], r["variant"], r["target"]))
    dead: set[tuple[int, str]] = set()
    with open(out_path, "a") as f:
        for m, bits in plan:
            curve = curve_for(bits)
            ell = ELLS[bits][m - 2]
            for v in variants:
                if (m, v) in dead:
                    continue
                rs = []
                for t in range(targets):
                    if (m, bits, v, t) in done:
                        continue
                    r = _subprocess({"m": m, "bits": bits, "ell": ell, "target": t, "variant": v,
                                     "curve": list(curve), "timeout": timeout})
                    rs.append(r)
                    f.write(json.dumps(r) + "\n")
                    f.flush()
                    log(f"m={m} {bits}b ell={ell} {v:>10} t{t} {r['status']:>7} {r.get('solve_time', 0):7.1f}s "
                        f"{r.get('conflicts', 0):>9} confl  nv={r.get('nvars', 0)} truth={r.get('truth_status', '-')} "
                        f"agree={r.get('agrees', '-')}")
                    if len(rs) >= GIVE_UP and all(x["status"] == "timeout" for x in rs):
                        dead.add((m, v))
                        log(f"m={m}: {v} timed out on the first {len(rs)} targets at {bits} bits; skipping the rest and larger sizes")
                        break


# ---------------------------------------------------------------------------
# Report


def _geo(xs):
    return math.exp(statistics.fmean(math.log(max(x, 1)) for x in xs))


def _slope(pts):
    xs = {x for x, _ in pts}
    if len(xs) < 2:
        return None
    mx, my = statistics.fmean(x for x, _ in pts), statistics.fmean(y for _, y in pts)
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)


def report(rows: list[dict]) -> str:
    out = ["| m | bits | ell | variant | |FB| (int / sub) | sat / unsat / timeout / error | geo conflicts UNSAT | geo conflicts SAT "
           "| UNSAT conflicts / (FB^m) | median time (s) | nvars | nclauses | truth sat | agree |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    keys = sorted({(r["m"], r["bits"], r["ell"], r["variant"]) for r in rows},
                  key=lambda k: (k[0], k[1], sorted({r["variant"] for r in rows}).index(k[3])))
    for m, bits, ell, v in keys:
        g = [r for r in rows if (r["m"], r["bits"], r["ell"], r["variant"]) == (m, bits, ell, v)]
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        uns = [r for r in fin if r["status"] == "unsat"]
        sat = [r for r in fin if r["status"] == "sat"]
        to = sum(r["status"] == "timeout" for r in g)
        er = sum(r["status"] == "error" for r in g)
        fbs = next((r for r in g if "fb_size" in r), None)
        size = f"{fbs['fb_interval']} / {fbs['fb_subgroup']}" if fbs else "-"
        n = fbs["fb_size"] if fbs else None
        gu = _geo([r["conflicts"] for r in uns]) if uns else None
        gs = _geo([r["conflicts"] for r in sat]) if sat else None
        ratio = f"{gu / n ** m:.3f}" if gu and n else "-"
        ag = [r["agrees"] for r in fin if "agrees" in r]
        ts = sum(r.get("truth_status") == "sat" for r in g if "truth_status" in r)
        med = f"{statistics.median(r['solve_time'] for r in fin):.1f}" if fin else "-"
        nv = f"{int(statistics.median(r['nvars'] for r in fin)):,}" if fin else "-"
        nc = f"{int(statistics.median(r['nclauses'] for r in fin)):,}" if fin else "-"
        out.append(f"| {m} | {bits} | {ell} | {v} | {size} | {len(sat)} / {len(uns)} / {to} / {er} | "
                   f"{gu:,.0f} | " if gu else f"| {m} | {bits} | {ell} | {v} | {size} | {len(sat)} / {len(uns)} / {to} / {er} | - | ")
        out[-1] += (f"{gs:,.0f}" if gs else "-") + f" | {ratio} | {med} | {nv} | {nc} | {ts}/{len(g)} | " + \
                   ("-" if not ag else "yes" if all(ag) else "NO") + " |"
    out += ["", "Fit: slope of log2(geo-mean conflicts) against field bits (finished runs only; sizes with no finished run are absent).", "",
            "| m | variant | kind | sizes used | slope per field bit | per bit of m*ell |", "|---|---|---|---|---|---|"]
    for m, v in sorted({(r["m"], r["variant"]) for r in rows}):
        for kind in ("unsat", "sat"):
            by_bits: dict[int, list[int]] = {}
            for r in rows:
                if r["m"] == m and r["variant"] == v and r["status"] == kind:
                    by_bits.setdefault(r["bits"], []).append(r["conflicts"])
            pts = [(b, math.log2(_geo(c))) for b, c in sorted(by_bits.items())]
            s = _slope(pts)
            if s is None:
                out.append(f"| {m} | {v} | {kind.upper()} | {len(pts)} | - | - |")
            else:
                ells = {b: ELLS[b][m - 2] for b, _ in pts}
                s2 = _slope([(m * ells[b], y) for b, y in pts])
                out.append(f"| {m} | {v} | {kind.upper()} | {','.join(str(b) for b, _ in pts)} | {s:.2f} | {s2:.2f} |")
    return "\n".join(out)


def ratio_table(rows: list[dict]) -> str:
    """Geo-mean conflicts of finished runs, UNSAT then SAT, relative to the interval baseline (a-interval)."""
    variants = sorted({r["variant"] for r in rows})
    out = []
    for kind in ("unsat", "sat"):
        out += [f"Geo-mean {kind.upper()} conflicts (ratio to a-interval in parentheses; T = no finished run, - = no such targets).", "",
                "| m | bits | " + " | ".join(variants) + " |", "|---|---|" + "---|" * len(variants)]
        for m, bits in sorted({(r["m"], r["bits"]) for r in rows}):
            cells, base = [], None
            for v in variants:
                cs = [r["conflicts"] for r in rows if (r["m"], r["bits"], r["variant"], r["status"]) == (m, bits, v, kind)]
                tos = sum(1 for r in rows if (r["m"], r["bits"], r["variant"]) == (m, bits, v) and r["status"] == "timeout")
                n = sum(1 for r in rows if (r["m"], r["bits"], r["variant"]) == (m, bits, v))
                g = _geo(cs) if cs else None
                if v == "a-interval":
                    base = g
                cells.append((g, tos, n))
            row = []
            for g, tos, n in cells:
                if n == 0:
                    row.append("not run")
                elif g is None:
                    row.append("-" if not tos else f"T ({tos} timeouts)")
                else:
                    row.append(f"{g:,.0f}" + (f" ({g / base:.1f}x)" if base else "") + (f" +{tos} T" if tos else ""))
            out.append(f"| {m} | {bits} | " + " | ".join(row) + " |")
        out.append("")
    return "\n".join(out)


if __name__ == "__main__":
    if sys.argv[1] == "job":
        print(json.dumps(run_job(json.loads(sys.argv[2]))))
    elif sys.argv[1] == "run":
        # python -m pdpsat.algfb run OUT m1:bits1,m2:bits2 variant,variant [timeout] [targets]
        plan = [tuple(map(int, s.split(":"))) for s in sys.argv[3].split(",")]
        run(plan, sys.argv[4].split(","), sys.argv[2], timeout=int(sys.argv[5]) if len(sys.argv) > 5 else 300,
            targets=int(sys.argv[6]) if len(sys.argv) > 6 else 6)
    elif sys.argv[1] == "ratios":
        print(ratio_table([json.loads(l) for f in sys.argv[2:] for l in open(f)]))
    elif sys.argv[1] == "report":
        print(report([json.loads(l) for f in sys.argv[2:] for l in open(f)]))
