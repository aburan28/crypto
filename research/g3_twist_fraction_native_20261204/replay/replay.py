#!/usr/bin/env python3
"""G5 independent replay of S_L, c and the Jacobian/twist label.

Written without reading `native/` or the reference instrument code; it uses only
the frozen formula JSON files, the documented math and the data rows.

Field tower (q = p^7):
  Fq = F_p[x]/(f)                 elements: lists of 7 ints
  K1 = Fq[s]/(s^2 - n)            n in F_p a nonsquare (stays a nonsquare in Fq, 7 odd)
  K2 = K1[r]/(r^2 - m)            m = m0 + s, a nonsquare in K1 (norm m0^2 - n nonsquare in F_p)
K2 = F_{p^28} holds zeta8 and a fourth root of every element of Fq.

Even model x = t + 1/u: u_i = 1/(e_i - t) with e_i = z^(p^i) (label i = 0..6),
u_7 = 0 (point at infinity). Placement: sigma carries the formula's 4-subset
system onto the record's; E_k = u_{sigma(k)} (convention "forward").

Standard library only.
"""
import argparse
import itertools
import json
import random
import sys
import time


# ---------------------------------------------------------------- F_p helpers
def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_fp(a, p):
    """Square root in F_p by brute force-free Tonelli-Shanks."""
    a %= p
    if a == 0:
        return 0
    assert legendre(a, p) == 1
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


# ---------------------------------------------------------------- the tower
class Tower:
    def __init__(self, p, f):
        assert len(f) == 8 and f[7] % p == 1
        self.p = p
        self.f = [c % p for c in f]
        self.deg = 7
        self.q = p ** 7
        # x^k mod f for k = 7..12, as coefficient vectors
        red = {}
        cur = [(-c) % p for c in self.f[:7]]  # x^7
        red[7] = cur
        for k in range(8, 13):
            nxt = [0] + cur[:6]
            top = cur[6]
            nxt = [(nxt[j] + top * red[7][j]) % p for j in range(7)]
            red[k] = nxt
            cur = nxt
        self.red = red
        # nonsquare n in F_p
        n = 2
        while legendre(n, p) != -1:
            n += 1
        self.n = n
        # m = m0 + s with N(m) = m0^2 - n a nonsquare in F_p (so m nonsquare in K1:
        # N_{K1/Fq}(m) in F_p nonsquare in F_p => nonsquare in Fq)
        m0 = 0
        while legendre(m0 * m0 - n, p) != -1:
            m0 += 1
        self.m0 = m0
        # Tonelli-Shanks data for Fq: q - 1 = 2^S * Q, v2(q-1) = v2(p-1)
        Q, S = self.q - 1, 0
        while Q % 2 == 0:
            Q //= 2
            S += 1
        self.Q, self.S = Q, S
        self.tsz = self.const(pow(n, Q, p))  # generator of the 2-Sylow (n nonsquare)
        self.zero = [0] * 7
        self.one = self.const(1)

    # ---- Fq
    def const(self, a):
        return [a % self.p, 0, 0, 0, 0, 0, 0]

    def add(self, a, b):
        p = self.p
        return [(x + y) % p for x, y in zip(a, b)]

    def sub(self, a, b):
        p = self.p
        return [(x - y) % p for x, y in zip(a, b)]

    def neg(self, a):
        p = self.p
        return [(-x) % p for x in a]

    def smul(self, k, a):
        p = self.p
        return [(k * x) % p for x in a]

    def mul(self, a, b):
        p = self.p
        c = [0] * 13
        for i in range(7):
            ai = a[i]
            if ai:
                for j in range(7):
                    c[i + j] += ai * b[j]
        out = c[:7]
        red = self.red
        for k in range(7, 13):
            ck = c[k] % p
            if ck:
                rk = red[k]
                for j in range(7):
                    out[j] += ck * rk[j]
        return [x % p for x in out]

    def is_zero(self, a):
        return not any(a)

    def pow(self, a, e):
        result = self.one
        base = a
        while e:
            if e & 1:
                result = self.mul(result, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return result

    def inv(self, a):
        assert not self.is_zero(a)
        r = self.pow(a, self.q - 2)
        assert self.mul(r, a) == self.one
        return r

    def is_square(self, a):
        if self.is_zero(a):
            return True
        return self.pow(a, (self.q - 1) // 2) == self.one

    def sqrt(self, a):
        """Square root in Fq of a square a (Tonelli-Shanks); None if a is a nonsquare."""
        if self.is_zero(a):
            return self.zero
        Q, S = self.Q, self.S
        w = self.pow(a, (Q - 1) // 2)
        r = self.mul(a, w)              # a^((Q+1)/2)
        t = self.mul(r, w)              # a^Q
        c = self.tsz
        m = S
        while t != self.one:
            i, tt = 0, t
            while tt != self.one:
                tt = self.mul(tt, tt)
                i += 1
                if i >= m:
                    return None         # nonsquare
            b = c
            for _ in range(m - i - 1):
                b = self.mul(b, b)
            m = i
            c = self.mul(b, b)
            t = self.mul(t, c)
            r = self.mul(r, b)
        assert self.mul(r, r) == a
        return r

    # ---- K1 = Fq(s), s^2 = n ; elements (a, b) = a + b s
    def k1_mul(self, x, y):
        a, b = x
        c, d = y
        ac = self.mul(a, c)
        bd = self.mul(b, d)
        mid = self.mul(self.add(a, b), self.add(c, d))
        return (self.add(ac, self.smul(self.n, bd)), self.sub(self.sub(mid, ac), bd))

    def k1_add(self, x, y):
        return (self.add(x[0], y[0]), self.add(x[1], y[1]))

    def k1_norm(self, x):
        a, b = x
        return self.sub(self.mul(a, a), self.smul(self.n, self.mul(b, b)))

    def k1_inv(self, x):
        a, b = x
        ni = self.inv(self.k1_norm(x))
        return (self.mul(a, ni), self.neg(self.mul(b, ni)))

    def k1_is_zero(self, x):
        return self.is_zero(x[0]) and self.is_zero(x[1])

    def fq_sqrt_in_k1(self, a):
        """sqrt of a in Fq, returned in K1 (always exists)."""
        r = self.sqrt(a)
        if r is not None:
            return (r, self.zero)
        # a/n is a square in Fq; sqrt(a) = sqrt(a/n) * s
        r = self.sqrt(self.smul(pow(self.n, self.p - 2, self.p), a))
        assert r is not None
        return (self.zero, r)

    def k1_sqrt(self, x):
        """sqrt in K1 of x, or None if x is a nonsquare in K1."""
        a, b = x
        if self.is_zero(b):
            return self.fq_sqrt_in_k1(a)
        N = self.k1_norm(x)
        nu = self.sqrt(N)
        if nu is None:
            return None
        inv2 = (self.p + 1) // 2
        for sgn in (1, -1):
            cand = self.smul(inv2, self.add(a, self.smul(sgn, nu)))
            c = self.sqrt(cand)
            if c is not None and not self.is_zero(c):
                d = self.mul(b, self.inv(self.smul(2, c)))
                y = (c, d)
                assert self.k1_mul(y, y) == (a, b)
                return y
        raise AssertionError("k1_sqrt: no candidate")

    def k1_mul_m(self, x):
        # (a + b s)(m0 + s) = (m0 a + n b) + (a + m0 b) s
        a, b = x
        return (self.add(self.smul(self.m0, a), self.smul(self.n, b)),
                self.add(a, self.smul(self.m0, b)))

    def k1_m_inv(self):
        return self.k1_inv((self.const(self.m0), self.one))

    # ---- K2 = K1(r), r^2 = m ; elements (A, B) = A + B r
    def k2_mul(self, X, Y):
        A, B = X
        C, D = Y
        AC = self.k1_mul(A, C)
        BD = self.k1_mul(B, D)
        mid = self.k1_mul(self.k1_add(A, B), self.k1_add(C, D))
        cross = (self.sub(self.sub(mid[0], AC[0]), BD[0]), self.sub(self.sub(mid[1], AC[1]), BD[1]))
        return (self.k1_add(AC, self.k1_mul_m(BD)), cross)

    def k2_add(self, X, Y):
        return (self.k1_add(X[0], Y[0]), self.k1_add(X[1], Y[1]))

    def k1_sqrt_in_k2(self, x):
        """sqrt of x in K1, returned in K2 (always exists)."""
        y = self.k1_sqrt(x)
        z0 = (self.zero, self.zero)
        if y is not None:
            return (y, z0)
        y = self.k1_sqrt(self.k1_mul(x, self.k1_m_inv()))
        assert y is not None
        return (z0, y)

    def k2_from_k1(self, x):
        return (x, (self.zero, self.zero))

    def k2_one(self):
        return self.k2_from_k1((self.one, self.zero))


# ---------------------------------------------------------------- placement
def canon(system):
    return frozenset(frozenset(s) for s in system)


_SIGMA_CACHE = {}


def find_sigmas(formula_subsets, record_subsets):
    """All permutations sigma of 0..7 with {sigma(S)} == record system (as sets of sets)."""
    key = (canon(formula_subsets), canon(record_subsets))
    if key in _SIGMA_CACHE:
        return _SIGMA_CACHE[key]
    target = key[1]
    out = []
    for perm in itertools.permutations(range(8)):
        img = frozenset(frozenset(perm[k] for k in S) for S in formula_subsets)
        if img == target:
            out.append(perm)
    _SIGMA_CACHE[key] = out
    return out


# ---------------------------------------------------------------- evaluation
def load_formula(path):
    with open(path) as fh:
        d = json.load(fh)
    pairs = [tuple(x) for x in d["pairs"]]
    assert len(pairs) == 28
    factors = []
    for fac in d["formula"]:
        terms = []
        for k, exps in fac["terms"]:
            assert len(exps) == 28 and all(e in (0, 1, 2) for e in exps)
            terms.append((k % 8, exps))
        factors.append(terms)
    return {"pairs": pairs, "factors": factors, "L_subsets": d["report"]["L_subsets"], "path": path}


def weierstrass_u(T, t):
    """u_0..u_7 in Fq for the even model x = t + 1/u."""
    p = T.p
    z = [0, 1, 0, 0, 0, 0, 0]
    e = [z]
    for _ in range(6):
        e.append(T.pow(e[-1], p))
    assert T.pow(e[-1], p) == z, "Frobenius orbit length != 7 (f not irreducible?)"
    us = [T.inv(T.sub(ei, T.const(t))) for ei in e]
    us.append(T.zero)
    return us


def eval_SL(T, formula, us, sigma, convention="forward", rng=None, zeta_power=1):
    """S_L in K2. rng: if given, every fourth root is multiplied by a random 4th root of unity."""
    if convention == "forward":
        E = [us[sigma[k]] for k in range(8)]
    else:
        inv = [0] * 8
        for k in range(8):
            inv[sigma[k]] = k
        E = [us[inv[k]] for k in range(8)]
    # i = sqrt(-1), zeta8 = sqrt(i) in K2
    i1 = T.fq_sqrt_in_k1(T.const(-1))
    zeta = T.k1_sqrt_in_k2(i1)
    z2 = T.k2_mul(zeta, zeta)
    z4 = T.k2_mul(z2, z2)
    assert z4 == T.k2_from_k1((T.const(-1), T.zero)), "zeta8 not primitive"
    if rng is not None:
        zeta = _k2_pow(T, zeta, rng.choice([1, 3, 5, 7]))
    zeta = _k2_pow(T, zeta, zeta_power)
    zpows = [T.k2_one()]
    for _ in range(7):
        zpows.append(T.k2_mul(zpows[-1], zeta))
    i_k2 = T.k2_from_k1(i1)
    rho1, rho2 = [], []
    for (a, b) in formula["pairs"]:
        d = T.sub(E[b], E[a])
        assert not T.is_zero(d)
        sq = T.fq_sqrt_in_k1(d)          # rho^2 in K1
        rho = T.k1_sqrt_in_k2(sq)         # rho in K2
        if rng is not None:
            rho = _k2_pow_mul(T, rho, i_k2, rng.randrange(4))
            sq = T.k2_mul(rho, rho)
        else:
            sq = T.k2_from_k1(sq)
        chk = T.k2_mul(T.k2_mul(rho, rho), T.k2_mul(rho, rho))
        assert chk == T.k2_from_k1((d, T.zero)), "fourth root check failed"
        rho1.append(rho)
        rho2.append(sq)
    total = T.k2_one()
    for terms in formula["factors"]:
        acc = None
        for k, exps in terms:
            prod = zpows[k]
            for mi, ex in enumerate(exps):
                if ex == 1:
                    prod = T.k2_mul(prod, rho1[mi])
                elif ex == 2:
                    prod = T.k2_mul(prod, rho2[mi])
            acc = prod if acc is None else T.k2_add(acc, prod)
        total = T.k2_mul(total, acc)
    return total


def _k2_pow(T, X, e):
    r = T.k2_one()
    for _ in range(e):
        r = T.k2_mul(r, X)
    return r


def _k2_pow_mul(T, X, Y, e):
    for _ in range(e):
        X = T.k2_mul(X, Y)
    return X


def k2_to_fp(T, X):
    """Return the F_p value of X, or None if X is not in F_p."""
    (A, B) = X
    a, b = A
    if not (T.k1_is_zero(B) and T.is_zero(b) and not any(a[1:])):
        return None
    return a[0]


def fpoly(f, t, p):
    v = 0
    for c in reversed(f):
        v = (v * t + c) % p
    return v


# ---------------------------------------------------------------- driver
def iter_rows(path):
    """Complete JSON lines only: a trailing line without newline (file still being written) is skipped."""
    with open(path) as fh:
        for line in fh:
            if not line.endswith("\n"):
                break
            line = line.strip()
            if line:
                yield json.loads(line)


def assign_curve_index(rows):
    """Use field `curve` if present, else order of distinct (p, f) within each p."""
    seen = {}
    for r in rows:
        if "curve" in r and r["curve"] is not None:
            r["_curve"] = r["curve"]
        else:
            d = seen.setdefault(r["p"], {})
            key = tuple(r["f"])
            if key not in d:
                d[key] = len(d)
            r["_curve"] = d[key]
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--curves", type=int, default=None, help="first N curves per p (default all)")
    ap.add_argument("--formula", default=None, help="formula JSON (default reference f_001000.json)")
    ap.add_argument("--formula2", default=None, help="optional second formula for self-check")
    ap.add_argument("--convention", choices=["forward", "inverse"], default="forward")
    ap.add_argument("--selfcheck", type=int, default=0,
                    help="evals of the first K curves per p also get: random root re-choice, "
                         "zeta8->zeta8^3, another sigma, second formula")
    ap.add_argument("--continue-on-nonfp", action="store_true",
                    help="record S_L outside F_p as a failure and continue (diagnostics only; default aborts)")
    ap.add_argument("--every", type=int, default=1, help="deterministic subset: keep curves with index %% every == 0")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    import os
    here = os.path.dirname(os.path.abspath(__file__))
    ref_formulas = os.path.normpath(os.path.join(here, "..", "..", "g3_affine_twist_20261121", "formulas"))
    fpath = args.formula or os.path.join(ref_formulas, "f_001000.json")
    formula = load_formula(fpath)
    formula2 = None
    if args.selfcheck:
        formula2 = load_formula(args.formula2 or os.path.join(ref_formulas, "f_110111.json"))

    rows = assign_curve_index(list(iter_rows(args.data)))
    import hashlib
    _h = hashlib.sha256()
    with open(args.data, "rb") as fh:
        for raw in fh:
            if not raw.endswith(b"\n"):
                break
            _h.update(raw)
    data_digest = _h.hexdigest()
    sel = [r for r in rows
           if (args.curves is None or r["_curve"] < args.curves) and r["_curve"] % args.every == 0]

    summary = {
        "data": os.path.relpath(os.path.abspath(args.data), here),
        "formula": os.path.basename(fpath),
        "data_complete_lines_sha256": data_digest, "data_rows_read": len(rows),
        "convention": args.convention,
        "curves_limit": args.curves, "every": args.every,
        "rows": 0, "evals": 0, "curves": 0, "primes": {},
        "val_compared": 0, "val_mismatches": [], "c_compared": 0, "c_mismatches": [],
        "label_compared": 0, "label_mismatches": [], "val_null_in_record": 0,
        "not_in_Fp": [], "n_sigmas": {}, "selfcheck": [],
        "label_counts": {"+1": 0, "-1": 0, "0": 0},
        "label_counts_first_eval": {"+1": 0, "-1": 0, "0": 0},
    }
    rng = random.Random(20261204)
    towers = {}
    curves_seen = set()
    t_start = time.time()
    for r in sel:
        p, f = r["p"], r["f"]
        key = (p, tuple(f))
        curves_seen.add((p, r["_curve"]))
        summary["primes"].setdefault(str(p), {"rows": 0, "evals": 0})
        summary["primes"][str(p)]["rows"] += 1
        summary["rows"] += 1
        if key not in towers:
            towers = {key: Tower(p, f)}  # keep only the current curve
        T = towers[key]
        sigmas = find_sigmas(formula["L_subsets"], r["L_subsets"])
        summary["n_sigmas"][str(len(sigmas))] = summary["n_sigmas"].get(str(len(sigmas)), 0) + 1
        assert sigmas, "no placement sigma for row"
        sigma = sigmas[0]
        for ei, ev in enumerate(r["evals"]):
            t0 = time.time()
            t = ev["t"]
            us = weierstrass_u(T, t)
            S = eval_SL(T, formula, us, sigma, args.convention)
            val = k2_to_fp(T, S)
            ident = {"p": p, "curve": r["_curve"], "L": r.get("L"), "t": t, "f": f}
            if val is None:
                summary["not_in_Fp"].append(ident)
                if not args.continue_on_nonfp:
                    raise AssertionError("S_L not in F_p: %r" % ident)
                summary["evals"] += 1
                summary["primes"][str(p)]["evals"] += 1
                continue
            c = fpoly(f, t, p)
            label = 0 if val == 0 else legendre(-1, p) * legendre(c, p) * legendre(val, p)
            summary["label_counts"]["%+d" % label if label else "0"] += 1
            if ei == 0:
                summary["label_counts_first_eval"]["%+d" % label if label else "0"] += 1
            dt = time.time() - t0
            summary["evals"] += 1
            summary["primes"][str(p)]["evals"] += 1
            summary["primes"][str(p)].setdefault("sec", 0.0)
            summary["primes"][str(p)]["sec"] += dt
            if ev.get("val") is None:
                summary["val_null_in_record"] += 1
            else:
                summary["val_compared"] += 1
                if ev["val"] % p != val:
                    summary["val_mismatches"].append(dict(ident, record=ev["val"], replay=val))
            # The reference data's `c` has another meaning; compare c and label only on rows with `label`.
            if "label" in ev:
                if ev.get("c") is not None:
                    summary["c_compared"] += 1
                    if ev["c"] % p != c:
                        summary["c_mismatches"].append(dict(ident, record=ev["c"], replay=c))
                if ev.get("label") is not None:
                    summary["label_compared"] += 1
                    if ev["label"] != label:
                        summary["label_mismatches"].append(dict(ident, record=ev["label"], replay=label))
            if r["_curve"] < args.selfcheck:
                chk = {"p": p, "curve": r["_curve"], "L": r.get("L"), "t": t, "val": val}
                v = k2_to_fp(T, eval_SL(T, formula, us, sigma, args.convention, rng=rng))
                chk["fresh_roots"] = v == val
                v = k2_to_fp(T, eval_SL(T, formula, us, sigma, args.convention, zeta_power=3))
                chk["zeta8_cubed"] = v == val
                alt = sigmas[rng.randrange(len(sigmas))] if len(sigmas) > 1 else sigma
                v = k2_to_fp(T, eval_SL(T, formula, us, alt, args.convention))
                chk["other_sigma"] = v == val
                s2 = find_sigmas(formula2["L_subsets"], r["L_subsets"])
                v = k2_to_fp(T, eval_SL(T, formula2, us, s2[0], args.convention))
                chk["formula2"] = v == val
                chk["formula2_val"] = v
                summary["selfcheck"].append(chk)
    summary["curves"] = len(curves_seen)
    rows_per_curve = {}
    for r in sel:
        k = (r["p"], r["_curve"])
        rows_per_curve[k] = rows_per_curve.get(k, 0) + 1
    summary["curves_with_both_kernels"] = sum(1 for v in rows_per_curve.values() if v == 2)
    n_primes = len(summary["primes"])
    summary["complete"] = (args.curves is None or
                           summary["curves_with_both_kernels"] == args.curves * max(n_primes, 1) // args.every)
    summary["wall_sec"] = round(time.time() - t_start, 2)
    for pp in summary["primes"].values():
        pp["sec_per_eval"] = round(pp.pop("sec", 0.0) / max(pp["evals"], 1), 4)
        pp["sec_per_row"] = round(pp["sec_per_eval"] * pp["evals"] / max(pp["rows"], 1), 4)
    sc_ok = all(all(v for k, v in c.items() if k in ("fresh_roots", "zeta8_cubed", "other_sigma", "formula2"))
                for c in summary["selfcheck"])
    summary["selfcheck_all_pass"] = sc_ok
    summary["pass"] = (not summary["val_mismatches"] and not summary["c_mismatches"]
                       and not summary["label_mismatches"] and not summary["not_in_Fp"]
                       and summary["evals"] > 0 and sc_ok and summary["complete"])
    with open(args.out, "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(json.dumps({k: summary[k] for k in ("rows", "evals", "curves", "complete", "val_compared", "label_compared",
                                              "c_compared", "wall_sec", "pass", "selfcheck_all_pass")}))
    print("val mismatches:", len(summary["val_mismatches"]), "c:", len(summary["c_mismatches"]),
          "label:", len(summary["label_mismatches"]))
    return 0 if summary["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
