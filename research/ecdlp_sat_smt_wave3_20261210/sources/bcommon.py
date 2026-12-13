"""Shared helpers for category-B (point-operation encoding) experiments.

Instances are the same tiny prime-field ECDLP instances used by the feasibility
toy (toy/toy_ecdlp_z3.py), reproduced here with fixed parameters so every
lead experiment is on an identical ground instance and comparable.

Tier-1 structural metric = Z3 AST node counts (unique-subterm DAG walk +
occurrence count), BV/Bool variable census, and AST depth.
Tier-2 = Z3 solve wall time + coordinate-only verification [k]P == Q.
"""
import random, time
from z3 import *

# ---------------- ground instances (from toy runs; verified in log.md) ----------
# p: (a, b, Px, Py, r, d).  NOTE: the toy's point_order has an off-by-one; the
# r values recorded there (10, 47, 30) are one less than the TRUE orders
# (11, 48, 31). True orders below; d < true order, all solves/verifications valid.
INSTANCES = {
    61:  (6, 32, 1, 10, 11, 6),
    97:  (73, 68, 4, 6, 48, 21),
    101: (94, 68, 0, 13, 31, 11),
}

def inst(p):
    a, b, Px, Py, r, d = INSTANCES[p]
    return dict(p=p, a=a, b=b, Px=Px, Py=Py, r=r, d=d)

# ---------------- reference affine arithmetic over F_p ----------------
def finv(a, p): return pow(a, p - 2, p)

def pdbl(Pp, a, p):
    if Pp is None: return None
    x, y = Pp
    if y == 0: return None
    lam = (3 * x * x + a) * finv(2 * y, p) % p
    x3 = (lam * lam - 2 * x) % p
    y3 = (lam * (x - x3) - y) % p
    return (x3, y3)

def padd(P1, P2, a, p):
    if P1 is None: return P2
    if P2 is None: return P1
    x1, y1 = P1; x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        return pdbl(P1, a, p)
    lam = (y2 - y1) * finv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def pmul(k, Pp, a, p):
    R = None
    while k:
        if k & 1: R = padd(R, Pp, a, p)
        Pp = pdbl(Pp, a, p)
        k >>= 1
    return R

def verify(k, P, Q, a, p):
    """Verification gate: [k]P == Q from coordinates alone."""
    return pmul(k, P, a, p) == Q

def find_order(Pp, a, p, cap):
    """TRUE order: smallest m >= 1 with [m]P = O. (The toy's point_order has an
    off-by-one and reports m-1; recorded toy r values 10/47/30 are really 11/48/31.)"""
    R = Pp; m = 1
    while m <= cap:
        R = padd(R, Pp, a, p)   # R = [m+1]P
        if R is None: return m + 1
        m += 1
    return None

# ---------------- Z3 field helpers (same style as the toy) ----------------
def field_ops(p):
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p: w += 1
    def bv(x): return BitVecVal(x, w)
    def fadd(x, y):
        return Extract(w - 1, 0, URem(ZeroExt(1, x) + ZeroExt(1, y), BitVecVal(p, w + 1)))
    def fsub(x, y):
        return Extract(w - 1, 0, URem(ZeroExt(1, x) + ZeroExt(1, bv(p)) - ZeroExt(1, y), BitVecVal(p, w + 1)))
    def fmul(x, y):
        return Extract(w - 1, 0, URem(ZeroExt(w, x) * ZeroExt(w, y), BitVecVal(p, 2 * w)))
    def finv(x):
        res = bv(1)
        for bit in bin(p - 2)[2:]:
            res = fmul(res, res)
            if bit == '1': res = fmul(res, x)
        return res
    return w, bv, fadd, fsub, fmul, finv

# ---------------- Tier-1 structural metrics on a Z3 expression ----------------
def stats(expr):
    """DAG node count (unique subterms via z3 internal ids), occurrence count,
    var census, and AST depth."""
    dag, occ, bvars, boolvars, depth = {}, [0], set(), set(), [0]
    def walk(e):
        occ[0] += 1
        i = e.get_id()
        if i in dag:
            return dag[i]
        d = 0
        for c in e.children():
            d = max(d, 1 + walk(c))
        try:
            if e.decl().kind() == Z3_OP_UNINTERPRETED:
                if e.sort().kind() == Z3_BOOL_SORT:
                    boolvars.add(e.sexpr())
                else:
                    bvars.add(e.sexpr())
        except Exception:
            pass
        dag[i] = d
        depth[0] = max(depth[0], d)
        return d
    walk(expr)
    return dict(dag_nodes=len(dag), occurrences=occ[0],
                bv_vars=len(bvars), bool_vars=len(boolvars), depth=depth[0])

class Ops:
    """Counts field-operation calls while building an encoding (EFD-style M/S/I)."""
    def __init__(self, p):
        self.w, self._bv, self._fadd, self._fsub, self._fmul, self._finv = field_ops(p)
        self.counts = dict(fadd=0, fsub=0, fmul=0, finv=0)
    def bv(self, x): return self._bv(x)
    def fadd(self, x, y): self.counts['fadd'] += 1; return self._fadd(x, y)
    def fsub(self, x, y): self.counts['fsub'] += 1; return self._fsub(x, y)
    def fmul(self, x, y): self.counts['fmul'] += 1; return self._fmul(x, y)
    def finv(self, x):
        self.counts['finv'] += 1
        return self._finv(x)
    def total(self):
        c = self.counts
        return sum(c.values())

def solve_stats(name, solver, timeout_ms=120000):
    t0 = time.time()
    solver.set("timeout", timeout_ms)
    st = solver.check()
    dt = time.time() - t0
    print(f"{name}: {st}  time={dt:.2f}s")
    return st, dt

def bench(name, build_fn, timeout_ms=120000):
    """build_fn() -> (solver, readback) where readback(model)->bool|None.
    Prints Tier-1 stats over assertions + Tier-2 solve time + verification."""
    solver, readback = build_fn()
    aggs = dict(dag_nodes=0, occurrences=0, bv_vars=0, bool_vars=0, depth=0)
    for c in solver.assertions():
        st = stats(c)
        for k in ('dag_nodes', 'occurrences', 'bv_vars', 'bool_vars'):
            aggs[k] += st[k]
        aggs['depth'] = max(aggs['depth'], st['depth'])
    print(f"[{name}] tier1: assertions={len(solver.assertions())} "
          f"dag_nodes={aggs['dag_nodes']} occ={aggs['occurrences']} "
          f"bv_vars={aggs['bv_vars']} bool_vars={aggs['bool_vars']} max_depth={aggs['depth']}")
    st, dt = solve_stats(name, solver, timeout_ms)
    ok = None
    if st == sat and readback is not None:
        ok = readback(solver.model())
        print(f"[{name}] verify [k]P==Q: {ok}")
    return st, dt, aggs, ok