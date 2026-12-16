#!/usr/bin/env python3
"""
ecdlp_cnf.py -- bit-blasted DIMACS CNF encoder for the Elliptic Curve
Discrete Logarithm Problem over a prime field F_p.

Problem
-------
E : y^2 = x^3 + a x + b  over F_p, base point P=(Px,Py) of order r,
target Q = [d]P.  Decide / find  k in [1,r)  with  [k]P = Q.

Encoding
--------
k is a w_k-bit vector.  We unroll a RIGHT-TO-LEFT *fixed-base* double-and-add
over public precomputed multiples T_i = [2^i]P (affine constants):

    R_0 = O ;  for i = 0..w_k-1 :  if k_i then R_{i+1} = R_i + T_i

The running point lives in **Jacobian** coordinates (X:Y:Z), x=X/Z^2,
y=Y/Z^3, so no modular inversion is ever needed.  Mixed addition with the
*constant* affine point T (Z_T = 1), specialised "add-2007-bl"
(verified numerically against an affine reference for 300 random pairs):

    Z1Z1 = Z^2        Z13  = Z*Z1Z1
    U2   = tx*Z1Z1    S2   = ty*Z13
    H    = U2 - X     Rr   = S2 - Y
    H2   = H^2        H3   = H*H2      UH = X*H2
    X3   = Rr^2 - H3 - 2*UH
    Y3   = Rr*(UH - X3) - Y*H3
    Z3   = H*Z

Exception safety.  With 1 <= k < r the running scalar t_i = sum_{j<i} k_j 2^j
satisfies 0 <= t_i < 2^i and t_i + k_i 2^i <= k < r, hence
  * t_i = 0 (R_i = O) only while no 1-bit has been seen  -> one boolean `inf`;
  * t_i = +/- 2^i (mod r) is impossible: 0 < t_i + 2^i < 2^{i+1} <= r for
    i < w_k-1, and at the top bit t_i + 2^i = k < r.
So the addition formula is never applied at an exceptional pair and no extra
guards are needed.  (k >= r *can* create exceptions -- the encoder therefore
adds the bound k < r.)

Field arithmetic, Tseitin bit-blasting (all operands are w-bit literal lists
denoting values in [0,p), w = bitlength(p-1) rounded up so 2^w > p):
    add(x,y) : ripple-carry adder (w+1 bits) + conditional subtract p
    sub(x,y) : add(x, neg(y))
    mul(x,y) : Horner shift-and-add, MSB->LSB, w iterations of
               (double, conditional add)
    mul(x,c) : same but c a public constant (set bits only, no muxes)
Full adder = 14 clauses / 3 vars; full subtractor = 14 clauses / 3 vars;
Mux = 4 clauses / 1 var; And/Or/Xor = 3/3/4 clauses.

CLI
---
  gen    --p P --rmin A --rmax B --seed S [--out F] [--fixed i:v,...]
  solve  --in F [--solver cadical|cryptominisat|kissat|picosat] [-t SEC]
  info   --p P --rmin A --rmax B --seed S        (instance + size, no CNF)
"""
import argparse, random, subprocess, sys, time

# ---------------------------------------------------------------- literals --
# DIMACS convention: |l| is the 1-based variable index, sign is polarity.
# l > 0 : variable l is TRUE.   l < 0 : variable -l is FALSE.   NEG(l) = -l.
def NEG(l):
    return -l


class Circuit:
    def __init__(self):
        self.clauses = []
        self.nvars = 0
        self._true = None
        self._false = None

    @property
    def TRUE(self):
        if self._true is None:
            v = self.new_var()
            self.clauses.append([v])
            self._true = v
            self._false = NEG(v)
        return self._true

    @property
    def FALSE(self):
        self.TRUE
        return self._false

    def new_var(self):
        self.nvars += 1
        return self.nvars

    def clause(self, lits):
        seen = set()
        out = []
        for l in lits:
            if -l in seen:
                return False                      # tautology
            seen.add(l)
            out.append(l)
        if not out:
            raise ValueError("empty clause (UNSAT) produced by the encoding")
        self.clauses.append(out)
        return True

    def And(self, a, b):
        w = self.new_var()
        self.clause([NEG(w), a]); self.clause([NEG(w), b])
        self.clause([w, NEG(a), NEG(b)])
        return w

    def Or(self, a, b):
        """w <-> (a OR b):  (~w v a v b), (w v ~a), (w v ~b)."""
        w = self.new_var()
        self.clause([NEG(w), a, b])
        self.clause([w, NEG(a)])
        self.clause([w, NEG(b)])
        return w

    def Xor(self, a, b):
        w = self.new_var()
        self.clause([NEG(w), NEG(a), NEG(b)])
        self.clause([NEG(w), a, b])
        self.clause([w, NEG(a), b])
        self.clause([w, a, NEG(b)])
        return w

    def Mux(self, c, t, f):
        """r = c ? t : f."""
        if c == self.TRUE:
            return t
        if c == self.FALSE:
            return f
        if t == f:
            return t
        w = self.new_var()
        self.clause([NEG(w), NEG(c), t])
        self.clause([NEG(w), c, f])
        self.clause([NEG(c), NEG(t), w])
        self.clause([c, NEG(f), w])
        return w


# ------------------------------------------------------------ bit vectors --
def zero(C, w):
    return [C.FALSE] * w


def is_zero(C, v):
    return all(b == C.FALSE for b in v)


def is_one(C, v):
    return all(b == C.TRUE for b in v)


def const_vec(C, val, w):
    """w-bit literal list for the integer val (0 <= val < 2^w), as constants."""
    return [C.TRUE if ((val >> i) & 1) else C.FALSE for i in range(w)]


# ------------------------------------------------------- F_p arithmetic ----
def full_adder(C, a, b, cin):
    t = C.Xor(a, b)
    s = C.Xor(t, cin)
    co = C.new_var()                       # co = majority(a,b,cin)
    C.clause([NEG(co), a, b]); C.clause([NEG(co), a, cin]); C.clause([NEG(co), b, cin])
    C.clause([co, NEG(a), NEG(b)]); C.clause([co, NEG(a), NEG(cin)]); C.clause([co, NEG(b), NEG(cin)])
    return s, co


def full_subtractor(C, a, b, bin_):
    t = C.Xor(a, b)
    d = C.Xor(t, bin_)
    bo = C.new_var()                       # bo = majority(~a, b, bin)
    C.clause([NEG(bo), NEG(a), b]); C.clause([NEG(bo), NEG(a), bin_]); C.clause([NEG(bo), b, bin_])
    C.clause([bo, a, NEG(b)]); C.clause([bo, a, NEG(bin_)]); C.clause([bo, NEG(b), NEG(bin_)])
    return d, bo


def ripple_add(C, a, b):
    """Exact a+b (LSB-first); result length = max(la,lb)+1."""
    n = max(len(a), len(b))
    if is_zero(C, a):
        return list(b) + [C.FALSE]
    if is_zero(C, b):
        return list(a) + [C.FALSE]
    s = []
    cin = C.FALSE
    for i in range(n):
        ai = a[i] if i < len(a) else C.FALSE
        bi = b[i] if i < len(b) else C.FALSE
        si, co = full_adder(C, ai, bi, cin)
        s.append(si); cin = co
    s.append(cin)
    return s


def ripple_sub(C, a, b):
    """(d, borrow) with d = a-b (LSB-first) and borrow = 1 iff a < b."""
    n = max(len(a), len(b))
    d = []
    bin_ = C.FALSE
    for i in range(n):
        ai = a[i] if i < len(a) else C.FALSE
        bi = b[i] if i < len(b) else C.FALSE
        di, bo = full_subtractor(C, ai, bi, bin_)
        d.append(di); bin_ = bo
    return d, bin_


def reduce_mod(C, t, pbits, p, w):
    """t is a (w+1)-bit value < 2p; returns the w-bit t mod p."""
    if is_zero(C, t):
        return zero(C, w)
    n = len(t)
    pb = list(pbits) + [C.FALSE] * (n - len(pbits))
    d, borrow = ripple_sub(C, t, pb)
    return [C.Mux(borrow, t[i], d[i]) for i in range(w)]


def addmod(C, x, y, pbits, p, w):
    if is_zero(C, y):
        return list(x)
    if is_zero(C, x):
        return list(y)
    return reduce_mod(C, ripple_add(C, x, y), pbits, p, w)


def negmod(C, a, pbits, p, w):
    if is_zero(C, a):
        return zero(C, w)
    d, _ = ripple_sub(C, pbits, a)          # p - a  (w bits, value in (0,p])
    return reduce_mod(C, d + [C.FALSE], pbits, p, w)


def submod(C, a, b, pbits, p, w):
    return addmod(C, a, negmod(C, b, pbits, p, w), pbits, p, w)


def mulmod(C, x, y, pbits, p, w):
    """(x*y) mod p, Horner shift-and-add from the MSB down."""
    if is_zero(C, x) or is_zero(C, y):
        return zero(C, w)
    acc = zero(C, w)
    for i in range(w - 1, -1, -1):
        acc = reduce_mod(C, [C.FALSE] + acc, pbits, p, w)     # acc := 2*acc
        s = addmod(C, acc, x, pbits, p, w)                    # acc := acc + x
        acc = [C.Mux(y[i], s[j], acc[j]) for j in range(w)]
    return acc


def mulmod_c(C, x, c, pbits, p, w):
    """(x*c) mod p with c a public constant integer."""
    if c == 0:
        return zero(C, w)
    if c == 1:
        return list(x)
    acc = zero(C, w)
    for i in range(w - 1, -1, -1):
        acc = reduce_mod(C, [C.FALSE] + acc, pbits, p, w)
        if (c >> i) & 1:
            acc = addmod(C, acc, x, pbits, p, w)
    return acc


# ---------------------------------------------------- Jacobian point ops ----
def pt_add_const(C, R, tx, ty, pbits, p, w):
    """R' = R + (tx,ty);  R = (X,Y,Z) w-bit lists, (tx,ty) constant affine."""
    X, Y, Z = R
    Z1Z1 = mulmod(C, Z, Z, pbits, p, w)
    Z13 = mulmod(C, Z, Z1Z1, pbits, p, w)
    U2 = mulmod_c(C, Z1Z1, tx, pbits, p, w)
    S2 = mulmod_c(C, Z13, ty, pbits, p, w)
    H = submod(C, U2, X, pbits, p, w)
    Rr = submod(C, S2, Y, pbits, p, w)
    H2 = mulmod(C, H, H, pbits, p, w)
    H3 = mulmod(C, H, H2, pbits, p, w)
    UH = mulmod(C, X, H2, pbits, p, w)
    R2 = mulmod(C, Rr, Rr, pbits, p, w)
    twoUH = reduce_mod(C, [C.FALSE] + UH, pbits, p, w)
    X3 = submod(C, submod(C, R2, H3, pbits, p, w), twoUH, pbits, p, w)
    A = submod(C, UH, X3, pbits, p, w)
    Y3 = submod(C, mulmod(C, Rr, A, pbits, p, w),
                mulmod(C, Y, H3, pbits, p, w), pbits, p, w)
    Z3 = mulmod(C, H, Z, pbits, p, w)
    return (X3, Y3, Z3)


def eq_vec(C, a, b):
    """Literal TRUE iff the two equal-length literal lists are equal."""
    eq = C.TRUE
    for i in range(len(a)):
        eq = C.And(eq, NEG(C.Xor(a[i], b[i])))
    return eq


def less_than(C, kv, r, w):
    """Literal TRUE iff the w-bit vector kv (LSB-first) is < r."""
    rb = const_vec(C, r, w)
    _, borrow = ripple_sub(C, kv, rb)
    return borrow


# ------------------------------------------------------- reference (F_p) ----
def _inv(a, p):
    return pow(a, p - 2, p)


def _dbl(Pp, a, p):
    if Pp is None:
        return None
    x, y = Pp
    if y == 0:
        return None
    lam = (3 * x * x + a) * _inv(2 * y, p) % p
    x3 = (lam * lam - 2 * x) % p
    return (x3, (lam * (x - x3) - y) % p)


def _add(P1, P2, a, p):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1; x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        return _dbl(P1, a, p)
    lam = (y2 - y1) * _inv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def _mul(k, Pp, a, p):
    R = None
    while k:
        if k & 1:
            R = _add(R, Pp, a, p)
        Pp = _dbl(Pp, a, p)
        k >>= 1
    return R


def _order(Pp, a, p, cap):
    R = Pp; m = 1
    while m <= cap:
        R = _add(R, Pp, a, p)
        if R is None:
            return m
        m += 1
    return None


def _factor(n):
    f = {}; d = 2; m = n
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1; m //= d
        d += 1 if d == 2 else 2
    if m > 1:
        f[m] = f.get(m, 0) + 1
    return f


def _is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def find_instance(p, rmin, rmax, seed=0, prime_order=True):
    """Random-search a curve over F_p with a base point of order in [rmin,rmax].

    Counts #E(F_p) in O(p), factors it, and returns a point of order r for a
    prime factor r of #E in the requested window (r prime => order([#E/r]Q)=r
    for any Q with [#E/r]Q != O).  Fast for p up to ~10^5.
    """
    if not _is_prime(p):
        raise ValueError("p=%d is not prime" % p)
    rnd = random.Random(seed * 1000003 + p)
    sqrep = {}
    sqcnt = {}
    for y in range(p):
        s = y * y % p
        sqrep.setdefault(s, y)
        sqcnt[s] = sqcnt.get(s, 0) + 1
    for _ in range(800):
        a = rnd.randrange(0, p); b = rnd.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            continue
        n = 1                                    # + infinity
        for x in range(p):
            n += sqcnt.get((x * x % p * x + a * x + b) % p, 0)
        fac = _factor(n)
        cands = sorted([q for q in fac if rmin <= q <= rmax and _is_prime(q)])
        if not cands:
            continue
        r = cands[-1]
        m = n // r
        for _ in range(60):
            x = rnd.randrange(0, p)
            rhs = (x * x % p * x + a * x + b) % p
            if rhs not in sqrep:
                continue
            R = _mul(m, (x, sqrep[rhs]), a, p)
            if R is not None:
                return (a, b, R, r)
    return None


# ------------------------------------------------------------- the encoder --
def encode(p, a, b, Px, Py, Qx, Qy, r, fixed=None, bound_k=True, exclude_k=None):
    """Return (Circuit, meta) encoding  exists k in [1,r) . [k]P = Q.

    exclude_k=d adds the single clause "k differs from d in at least one bit",
    i.e. it asserts uniqueness of the discrete log; the resulting instance is
    UNSAT and is a natural target for a DRAT certificate (lead D5).
    """
    fixed = dict(fixed or {})
    w = max(2, (p - 1).bit_length())
    if (1 << w) <= p:
        w += 1
    wk = max(1, r.bit_length())
    C = Circuit()
    pbits = const_vec(C, p, w)

    # public T_i = [2^i]P, affine
    T = []
    cur = (Px % p, Py % p)
    for _ in range(wk):
        T.append(cur)
        cur = _dbl(cur, a, p)

    # scalar bits.  NOTE: a fixed bit is represented directly by the shared
    # TRUE/FALSE literal -- those already carry their own unit clause, so we
    # must NOT add another one (that would force var(TRUE) both ways).
    kbits = []
    for i in range(wk):
        if i in fixed:
            kbits.append(C.TRUE if fixed[i] else C.FALSE)
        else:
            kbits.append(C.new_var())

    if exclude_k is not None:
        # "k differs from exclude_k in at least one bit" -- one clause of size wk
        lits = [kbits[i] if not ((exclude_k >> i) & 1) else NEG(kbits[i])
                for i in range(wk)]
        if not C.clause(lits):
            raise ValueError("exclude_k collides with the pinned bits")

    # R = O = (1,1,0);  inf boolean
    one = const_vec(C, 1, w)
    X, Y, Z = list(one), list(one), zero(C, w)
    inf = C.TRUE

    for i in range(wk):
        tx, ty = T[i]
        Rn = pt_add_const(C, (X, Y, Z), tx, ty, pbits, p, w)
        tbx = const_vec(C, tx, w)
        tby = const_vec(C, ty, w)
        UX = [C.Mux(inf, tbx[j], Rn[0][j]) for j in range(w)]
        UY = [C.Mux(inf, tby[j], Rn[1][j]) for j in range(w)]
        UZ = [C.Mux(inf, C.TRUE if j == 0 else C.FALSE, Rn[2][j]) for j in range(w)]
        kb = kbits[i]
        X = [C.Mux(kb, UX[j], X[j]) for j in range(w)]
        Y = [C.Mux(kb, UY[j], Y[j]) for j in range(w)]
        Z = [C.Mux(kb, UZ[j], Z[j]) for j in range(w)]
        inf = C.And(inf, NEG(kb))

    C.clause([NEG(inf)])                                  # R != O  (k != 0)
    Z2 = mulmod(C, Z, Z, pbits, p, w)
    Z3 = mulmod(C, Z, Z2, pbits, p, w)
    C.clause([eq_vec(C, X, mulmod_c(C, Z2, Qx, pbits, p, w))])   # X == Qx*Z^2
    C.clause([eq_vec(C, Y, mulmod_c(C, Z3, Qy, pbits, p, w))])   # Y == Qy*Z^3
    if bound_k:
        C.clause([less_than(C, kbits, r, wk)])

    meta = dict(p=p, a=a, b=b, P=(Px, Py), Q=(Qx, Qy), r=r, w=w, wk=wk,
                T=T, kbits=kbits, fixed=fixed, nvars=C.nvars,
                nclauses=len(C.clauses))
    return C, meta


def make_instance(p, rmin, rmax, seed=0, prime_order=True):
    inst = find_instance(p, rmin, rmax, seed, prime_order)
    if inst is None:
        return None
    a, b, (Px, Py), r = inst
    rnd = random.Random(seed * 7919 + p * 31 + r)
    d = rnd.randrange(1, r)
    Q = _mul(d, (Px, Py), a, p)
    return dict(p=p, a=a, b=b, P=(Px, Py), Q=Q, r=r, d=d)


def write_dimacs(C, path, comment=None):
    with open(path, "w") as f:
        if comment:
            f.write("c " + comment + "\n")
        f.write("p cnf %d %d\n" % (C.nvars, len(C.clauses)))
        for cl in C.clauses:
            f.write(" ".join(map(str, cl)) + " 0\n")


# ---------------------------------------------------------------- driver ----
def run_solver(solver, path, timeout=120, extra=None):
    """Run a DIMACS solver; return (status, lits_or_None, seconds, tail_text)."""
    if solver == "cadical":
        cmd = ["cadical", "-q", "-t", str(timeout)]
    elif solver == "cryptominisat":
        cmd = ["cryptominisat", "--verb=0", "--maxtime=%d" % timeout]
    elif solver == "kissat":
        cmd = ["kissat", "-q", "--time-limit=%d" % timeout]
    elif solver == "picosat":
        cmd = ["picosat", "-L", str(timeout)]
    elif solver == "minisat":
        cmd = ["minisat", path]
    else:
        cmd = [solver]
    if extra:
        cmd += extra
    cmd.append(path)
    t0 = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 30)
    except subprocess.TimeoutExpired:
        return "timeout", None, time.time() - t0, ""
    dt = time.time() - t0
    txt = r.stdout
    lits = []
    for line in txt.splitlines():
        s = line.strip()
        if s.startswith("v ") or s.startswith("V "):
            lits += [int(t) for t in s.split()[1:] if t.lstrip("+-").isdigit()]
    if not lits:
        lits = None
    status = "unknown"
    up = txt.upper()
    if "UNSATISFIABLE" in up or r.returncode == 20:
        status = "unsat"
    elif "SATISFIABLE" in up or r.returncode == 10 or lits is not None:
        status = "sat"
    tail = "\n".join(l for l in txt.splitlines() if l.strip().startswith(("s ", "c ")))[-400:]
    return status, lits, dt, tail


def k_from_model(lits, kbits, C):
    """Extract the integer value of the scalar from a satisfying assignment."""
    assign = {}
    for l in lits:
        assign[abs(l) - 1 if l < 0 else l] = l > 0
    val = 0
    for i, kb in enumerate(kbits):
        v = kb if kb >= 0 else NEG(kb)
        if assign.get(v, False):
            val |= (1 << i)
    return val


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["gen", "info", "solve"])
    ap.add_argument("--p", type=int, default=97)
    ap.add_argument("--rmin", type=int, default=8)
    ap.add_argument("--rmax", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    ap.add_argument("--in", dest="inp", default=None)
    ap.add_argument("--solver", default="cadical")
    ap.add_argument("-t", type=int, default=120)
    ap.add_argument("--fixed", default=None, help="i:v,i:v  force scalar bits")
    ap.add_argument("--no-bound", action="store_true")
    args = ap.parse_args()

    if args.cmd == "solve":
        st, lits, dt, txt = run_solver(args.solver, args.inp, args.t)
        print("solver=%s status=%s time=%.2fs" % (args.solver, st, dt))
        if lits:
            print("model literals: %d" % len(lits))
        return 0 if st in ("sat", "unsat") else 1

    inst = make_instance(args.p, args.rmin, args.rmax, args.seed)
    if inst is None:
        print("no instance found for p=%d r in [%d,%d]" % (args.p, args.rmin, args.rmax))
        return 1
    fixed = {}
    if args.fixed:
        for tok in args.fixed.split(","):
            i, v = tok.split(":"); fixed[int(i)] = int(v)
    C, meta = encode(inst["p"], inst["a"], inst["b"], inst["P"][0], inst["P"][1],
                     inst["Q"][0], inst["Q"][1], inst["r"], fixed=fixed,
                     bound_k=not args.no_bound)
    print("p=%d a=%d b=%d P=(%d,%d) r=%d  hidden d=%d Q=(%d,%d)"
          % (inst["p"], inst["a"], inst["b"], inst["P"][0], inst["P"][1],
             inst["r"], inst["d"], inst["Q"][0], inst["Q"][1]))
    print("w=%d wk=%d  CNF: %d vars, %d clauses" % (meta["w"], meta["wk"],
          meta["nvars"], meta["nclauses"]))
    if args.out:
        write_dimacs(C, args.out,
                     comment="p=%d r=%d d=%d w=%d wk=%d" %
                     (inst["p"], inst["r"], inst["d"], meta["w"], meta["wk"]))
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
