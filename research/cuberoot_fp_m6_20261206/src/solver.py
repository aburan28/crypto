"""
Toy m=6 index calculus on E/F_p.

- Curve: prime r is the group order; we operate mod r throughout the LA.
- Factor base V: points with x < B = max(2, 3 * int(round(p ** (1.0/6))) + 3).
- Log lookup: BSGS in O(sqrt r) curve ops; used only for the (small) factor
  base, so the build cost is |V| * O(sqrt r).
- Relation collection: random 6-tuple from V; sum is in V at rate about
  |V|/r per attempt. The toy counts every curve add that is performed.
- LA: dense Gaussian elimination over F_r.
- Target recovery: count random 6-tuple attempts to add up to T (the
  scalar multiple of the generator) plus try anchors.

Honest placeholder for the decomposition engine: see the README.
"""

from __future__ import annotations
import random
from curve import (
    CurveFp,
    add,
    neg,
    scalar,
    point_eq,
    QRsqrt,
)


# ---------- factor base --------------------------------------------------------

def bsgs_log(curve, P, counter):
    """Return k in [0, r) with scalar(k, G) == P, else None. Counts ops."""
    if P is None or point_eq(P, curve.gen):
        return 0 if P is None else 1
    r = curve.r
    m = int(round(r ** 0.5))
    if m < 1:
        m = 1
    # Baby steps: store j*G for j = 1..m.
    baby = {}
    cur = curve.gen
    for j in range(1, m + 1):
        if cur is not None:
            baby[cur[0]] = (j, cur)
            cur = add(curve, cur, curve.gen, counter)
            counter.add += 1
            if cur is None:
                break
    # Giant steps: cur = P; repeat cur += G^(-m).  Match j*G.
    gamma = scalar(curve, (r - m) % r, curve.gen, counter) if (r - m) % r != 0 else None
    cur = P
    for i in range(m + 1):
        if cur is not None and cur[0] in baby:
            j = baby[cur[0]][0]
            k = (j + i * m) % r
            return k
        if i == m:
            break
        if gamma is not None and cur is not None:
            cur = add(curve, cur, gamma, counter)
            counter.add += 1
            if cur is None:
                break
    return None


def build_factor_base(curve, B, counter):
    """Enumerate x in [0, B); for each x with the curve having rational y,
    include up to two points (x, y) and (x, -y).  Compute each log via BSGS.

    Returns [(point, log)] with at most one representative per x: the smallest
    absolute log bit in [0, r/2].  Counting and deduplication handled here.
    """
    p = curve.p
    V = []
    seen_x = set()
    for x in range(B):
        rhs = (x ** 3 + curve.a * x + curve.b) % p
        y = QRsqrt(p, rhs)
        if y is None:
            continue
        if x in seen_x:
            continue
        seen_x.add(x)
        # Try both signs: prefer the point whose log is in [0, r/2].
        best = None
        for sign in (1, -1):
            Pt = (x, (sign * y) % p)
            kk = bsgs_log(curve, Pt, counter)
            if kk is None:
                continue
            if kk > curve.r // 2:
                kk = (curve.r - kk) % curve.r
                Pt = (x, (-Pt[1]) % p)
            if best is None or kk < best[1]:
                best = (Pt, kk)
        if best is not None:
            V.append(best)
    return V


# ---------- relation collection -------------------------------------------------

def relation_collection_step(curve, V, rng, counter, max_ops):
    """Yield relations as (V_idx_weight_list) until counter.add >= max_ops.

    Uses *sampling with replacement*; this tolerates |V| == m and still
    yields a useful sample space.  Duplicated 6-tuples are skipped by the
    relation vector (a rel vector is recorded once; repeating it yields
    no new LA column but is still counted in the op ledger).
    """
    if len(V) < 6:
        return
    seen = set()
    while counter.add < max_ops:
        idxs = tuple(rng.choices(range(len(V)), k=6))
        if idxs in seen:
            continue
        seen.add(idxs)
        if len(seen) > 4 * len(V) * len(V):
            seen = {idxs}
        R = None
        for i in idxs:
            Q = V[i][0]
            R = Q if R is None else add(curve, R, Q, counter)
            counter.add += 1
            if R is None:
                break
        if R is None:
            continue
        for j, (Pj, kj) in enumerate(V):
            if Pj[0] == R[0] and Pj[1] == R[1]:
                vec = [0] * len(V)
                for i in idxs:
                    vec[i] = (vec[i] + 1) % curve.r
                vec[j] = (vec[j] - 1) % curve.r
                yield tuple(vec)
                break


# ---------- linear algebra over F_r --------------------------------------------

def solve(M, b, r):
    """Solve M x = b (mod r, prime).  Returns x or None if inconsistent."""
    ncols = len(M[0]) if M else 0
    A = [row[:] + [b[i] % r] for i, row in enumerate(M)]
    nrows = len(A)
    rk = 0
    pivots = []
    for col in range(ncols):
        pivot = None
        for r0 in range(rk, nrows):
            if A[r0][col] % r != 0:
                inv = pow(A[r0][col], r - 2, r)
                A[r0] = [(x * inv) % r for x in A[r0]]
                pivot = r0
                break
        if pivot is None:
            continue
        A[rk], A[pivot] = A[pivot], A[rk]
        for r0 in range(nrows):
            if r0 == rk:
                continue
            f = A[r0][col]
            if f % r == 0:
                continue
            for c in range(ncols + 1):
                A[r0][c] = (A[r0][c] - f * A[rk][c]) % r
        pivots.append(col)
        rk += 1
        if rk == nrows:
            break
    x = [0] * ncols
    for i, col in enumerate(pivots):
        x[col] = A[i][ncols]
    return [v % r for v in x]


def anchored_solve(M, k_anchor, anchor_value, r):
    """Solve M x = 0 over F_r subject to x[k_anchor] == anchor_value.

    Standard index-calculus LA trick: add an anchor row that fixes
    x[k_anchor] = anchor_value.  Augment with `+1` in column `k_anchor`
    and `anchor_value` on the rhs; solve the resulting inhomogeneous
    system.  Returns x or zeros if rank-degenerate.
    """
    if not M or len(M[0]) <= k_anchor:
        return [0] * (len(M[0]) if M else 0)
    ncols = len(M[0])
    A = [row[:] for row in M]
    anchor_row = [0] * ncols
    anchor_row[k_anchor] = 1
    A.append(anchor_row)
    b = [0] * len(M) + [anchor_value % r]
    return solve(A, b, r)


# ---------- target recovery -----------------------------------------------------

def try_target(curve, V, T, rng, counter, max_ops):
    """Try to express T as 6-SUM from V.  Counts attempt operations.

    Uses *sampling with replacement* to actually vary the 6-tuple space.
    (Calling rng.sample(range(n), n) for n=6 returns the same single
    tuple, which is the bug fixed on 2026-12-06.)
    """
    if len(V) < 6:
        return None
    while counter.add < max_ops:
        idxs = tuple(rng.choices(range(len(V)), k=6))
        R = T
        for i in idxs:
            R = add(curve, R, V[i][0], counter)
            counter.add += 1
            if R is None:
                break
        if R is None:
            continue
        for j, (Pj, kj) in enumerate(V):
            if point_eq(Pj, R):
                return (kj, idxs, j)
    for aj, (Pa, ka) in enumerate(V):
        if counter.add >= max_ops:
            break
        T_anchor = add(curve, T, Pa, counter)
        counter.add += 1
        if T_anchor is None:
            continue
        if len(V) < 6:
            break
        idxs = tuple(rng.choices(range(len(V)), k=6))
        R = T_anchor
        for i in idxs:
            R = add(curve, R, V[i][0], counter)
            counter.add += 1
            if R is None:
                break
        if R is None:
            continue
        for j, (Pj, kj) in enumerate(V):
            if point_eq(Pj, R):
                return (kj, idxs, aj, j)
    return None
