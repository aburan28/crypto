"""
SAT-based decomposition oracle: a new lead to test.

Encode the Semaev m=3 decomposition of R into three points with
x-coordinates in [1,B] (B = floor(p^{1/3}), density one) as a CNF, using the
group-law circuit with inversion witnesses, and time Kissat on it.

If SAT scales better than the p^{2/3} enumeration (or the p^{1/2} MITM), this
is a new decomposition mechanism; if not, the SAT door is closed with data.

Usage: python3 sat_decomp.py <bits> <planted|random> <seed>
"""
import random
import subprocess
import sys
import time


class CNF:
    def __init__(self):
        self.n = 0
        self.clauses = []

    def new(self):
        self.n += 1
        return self.n

    def const(self, v):
        return v

    def and_(self, a, b):
        o = self.new()
        self.clauses += [[-a, -b, o], [a, -o], [b, -o]]
        return o

    def xor(self, a, b):
        o = self.new()
        self.clauses += [[-a, -b, -o], [a, b, -o], [a, -b, o], [-a, b, o]]
        return o

    def or_(self, a, b):
        o = self.new()
        self.clauses += [[a, b, -o], [-a, o], [-b, o]]
        return o

    def not_(self, a):
        return -a

    # ---- arithmetic over b-bit words, modulus p = 2^bits - 1 (Mersenne) ----
    def full_adder(self, a, b, cin):
        s = self.xor(self.xor(a, b), cin)
        cout = self.or_(self.and_(a, b), self.and_(cin, self.xor(a, b)))
        return s, cout

    def add_words(self, A, B):
        bits = len(A)
        S, c = [], self.const(0)  # constant 0: use a var fixed false
        z = self.new()
        self.clauses.append([-z])
        c = z
        for i in range(bits):
            s, c = self.full_adder(A[i], B[i], c)
            S.append(s)
        return S, c

    def sub_words(self, A, B):
        """A - B, returns (diff, borrow) with borrow=1 if A < B."""
        bits = len(A)
        D, bor = [], self.const(0)
        z = self.new(); self.clauses.append([-z]); bor = z
        for i in range(bits):
            # d = a xor b xor bor ; b_out = (~a & b) | (~(a^b) & bor) = (~a&b) | ((a==b)&bor)
            axb = self.xor(A[i], B[i])
            d = self.xor(axb, bor)
            nbor = self.or_(self.and_(self.not_(A[i]), B[i]), self.and_(self.not_(axb), bor))
            D.append(d); bor = nbor
        return D, bor

    def mux(self, sel, A, B):
        """sel=1 -> A else B."""
        return [self.or_(self.and_(sel, A[i]), self.and_(self.not_(sel), B[i])) for i in range(len(A))]

    def geq_const(self, A, const):
        """Returns var true iff A >= const (const fits in bits)."""
        bits = len(A)
        # compute const - 1 - A borrow: A >= const iff A > const-1 iff borrow when computing (const-1)-A is 1
        C = self.const_bits((const - 1) % (2 ** bits), bits)
        _, borrow = self.sub_words(C, A)  # borrow=1 iff const-1 < A iff A > const-1
        return borrow

    def const_bits(self, v, bits):
        out = []
        for i in range(bits):
            lit = v >> i & 1
            z = self.new()
            if lit:
                self.clauses.append([z])
            else:
                self.clauses.append([-z])
            out.append(z)
        return out

    def mul_mod(self, A, B, pbits):
        """(A*B) mod p, p = 2^pbits - 1, via shift-add + fold."""
        bits = len(A)
        assert len(B) == bits and bits == pbits
        acc = [self.zero() for _ in range(2 * bits)]
        for i in range(bits):
            term = ([self.zero() for _ in range(i)]
                    + [self.and_(A[i], B[j]) for j in range(bits)]
                    + [self.zero() for _ in range(bits - i)])
            # 2b-bit ripple add
            carry = self.zero()
            newacc = []
            for j in range(2 * bits):
                sm, carry = self.full_adder(acc[j], term[j], carry)
                newacc.append(sm)
            acc = newacc
        lo = acc[:bits]
        hi = acc[bits:]
        s1, c1 = self.add_words(hi, lo)
        s1 = s1 + [c1]
        for _ in range(2):
            pC = self.const_bits((2 ** bits - 1) % (2 ** (bits + 1)), bits + 1)
            d, bor = self.sub_words(s1, pC)
            sel = self.not_(bor)
            s1 = self.mux(sel, d, s1)
        return s1[:bits]

    def zero(self):
        z = self.new(); self.clauses.append([-z]); return z

    def add_bits(self, a, b):
        return self.xor(a, b)


def build(bits, B, xR, yR, a, b, seed, planted):
    rnd = random.Random(seed)
    C = CNF()
    p = 2 ** bits - 1
    x1 = [C.new() for _ in range(bits)]
    x2 = [C.new() for _ in range(bits)]
    x3 = [C.new() for _ in range(bits)]
    y1 = [C.new() for _ in range(bits)]
    y2 = [C.new() for _ in range(bits)]
    y3 = [C.new() for _ in range(bits)]

    def const(x):
        return C.const_bits(x % p, bits)

    def addm(A, Bv):
        s, c = C.add_words(A, Bv)
        s = s + [c]
        pC = C.const_bits(p % (2 ** (bits + 1)), bits + 1)
        d, bor = C.sub_words(s, pC)
        sel = C.not_(bor)
        r = C.mux(sel, d, s)
        return r[:bits]

    def negm(A):
        # (p - A) mod p, with 0 -> 0
        pC = C.const_bits(p % (2 ** bits), bits)
        d, _ = C.sub_words(pC, A)
        # is-zero flag
        nz = C.const_bits(0, bits)  # dummy to keep API
        zs = [C.not_(A[i]) for i in range(bits)]
        acc = zs[0]
        for z in zs[1:]:
            acc = C.and_(acc, z)
        zeroC = C.const_bits(0, bits)
        return C.mux(acc, zeroC, d)

    def subm(A, Bv):
        return addm(A, negm(Bv))

    def mulm(A, Bv):
        return C.mul_mod(A, Bv, bits)

    def inv_witness(A):
        u = [C.new() for _ in range(bits)]
        one = C.const_bits(1, bits)
        prod = mulm(A, u)
        eq(prod, one)
        return u

    def eq(A, Bv):
        for i in range(len(A)):
            C.clauses.append([-A[i], Bv[i]])
            C.clauses.append([A[i], -Bv[i]])

    def nonzero(A):
        C.clauses.append([A[i] for i in range(len(A))])

    def leq(A, constv):
        g = C.geq_const(A, constv + 1)
        C.clauses.append([-g])

    # curve membership y^2 = x^3 + a x + b
    for (x, y) in ((x1, y1), (x2, y2), (x3, y3)):
        x2m = mulm(x, x)
        x3m = mulm(x2m, x)
        ax = mulm(const(a), x)
        rhs = addm(addm(x3m, ax), const(b))
        y2m = mulm(y, y)
        eq(y2m, rhs)

    # lambda1 = (y2-y1)/(x2-x1)
    u1 = inv_witness(subm(x2, x1))
    lam1 = mulm(subm(y2, y1), u1)
    x12 = subm(subm(mulm(lam1, lam1), x1), x2)
    y12 = subm(mulm(lam1, subm(x1, x12)), y1)
    # lambda2 = (y3-y12)/(x3-x12)
    u2 = inv_witness(subm(x3, x12))
    lam2 = mulm(subm(y3, y12), u2)
    x3p = subm(subm(mulm(lam2, lam2), x12), x3)
    y3p = subm(mulm(lam2, subm(x12, x3p)), y12)
    eq(x3p, const(xR))
    eq(y3p, const(yR))
    # x1 != x2, x3 != x12
    d1 = [C.xor(x1[i], x2[i]) for i in range(bits)]
    C.clauses.append(d1)
    # box: 1 <= x_i <= B
    for x in (x1, x2, x3):
        nonzero(x)
        leq(x, B)
    return C


def run(bits, mode, seed, timeout=400):
    p = 2 ** bits - 1
    B = int(round(p ** (1 / 3.0)))
    a, b = -3 % p, 21
    rnd = random.Random(seed)

    def lift(x):
        rhs = (x * x * x + a * x + b) % p
        if pow(rhs, (p - 1) // 2, p) != 1 and rhs != 0:
            return None
        if p % 4 == 3:
            y = pow(rhs, (p + 1) // 4, p)
        else:
            y = None
            for t in range(2, p):
                if pow(t, (p - 1) // 2, p) == p - 1:
                    # Tonelli-Shanks
                    q, s = p - 1, 0
                    while q % 2 == 0:
                        q //= 2; s += 1
                    m, c, tt, r = s, pow(t, q, p), pow(rhs, q, p), pow(rhs, (q + 1) // 2, p)
                    while tt != 1:
                        i, t2 = 0, tt
                        while t2 != 1:
                            t2 = t2 * t2 % p; i += 1
                        bb = pow(c, 1 << (m - i - 1), p)
                        m, c = i, bb * bb % p
                        tt, r = tt * c % p, r * bb % p
                    y = r
                    break
        if y is None:
            return None
        return (x, y)

    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    if mode == "planted":
        while True:
            pts = []
            while len(pts) < 3:
                x = rnd.randrange(1, B + 1)
                pt = lift(x)
                if pt: pts.append(pt)
            P1, P2, P3 = pts
            if P1[0] == P2[0]:
                continue
            P12 = add(P1, P2)
            if P12 is None:
                continue
            if P3[0] == P12[0]:
                continue
            R = add(P12, P3)
            if R is None:
                continue
            break
        xR, yR = R
    else:
        x = rnd.randrange(1, p)
        R = lift(x)
        xR, yR = R
    C = build(bits, B, xR, yR, a, b, seed, mode == "planted")
    dimacs = f"p cnf {C.n} {len(C.clauses)}\n" + "\n".join(
        " ".join(map(str, cl)) + " 0" for cl in C.clauses)
    fn = f"/Volumes/SSD990/llm/tmp/opencode/sat_{bits}_{mode}_{seed}.cnf"
    open(fn, "w").write(dimacs)
    t0 = time.time()
    r = subprocess.run(["/opt/homebrew/bin/kissat", fn], capture_output=True, text=True, timeout=timeout)
    dt = time.time() - t0
    sat = "s SATISFIABLE" in r.stdout
    return {"bits": bits, "mode": mode, "vars": C.n, "clauses": len(C.clauses),
            "time_s": round(dt, 3), "sat": sat}


if __name__ == "__main__":
    bits = int(sys.argv[1]); mode = sys.argv[2]; seed = int(sys.argv[3])
    print(run(bits, mode, seed))
