"""A small CNF builder with integer-arithmetic gadgets.

Everything the point-decomposition encodings need is built from a handful of
Tseitin gates: AND, XOR, a full adder, and a comparator. Integers are
bit-vectors of literals, least significant bit first, with the usual
*integer* semantics (no wrap-around: an adder returns one more bit than its
widest input, a multiplier returns the full product). Modular arithmetic is
done the way SAT encodings of number theory always do it, by existential
witness: `x mod p` is a fresh vector `r` together with a fresh quotient `q`
and the constraint `x = q * p + r`, `r < p`.

Two things keep the formulas small enough to be useful:

* **Constant folding.** The literals `TRUE` and `FALSE` (variable 1 and its
  negation) flow through every gate, so a multiplication by a constant costs
  a shifted sum of copies rather than a tree of AND gates, and the adders
  that absorb constant bits shrink to half adders or disappear.
* **Column compression.** Sums of many rows (a multiplier's partial products,
  the monomials of a polynomial) are reduced column by column with full
  adders, so each addend costs one full adder per bit regardless of how
  many rows there are. There is no final carry-propagate adder: the carries
  simply land in the next column and are compressed there.

The builder records plain clauses only; the XOR constraints inside the
adders are expanded into CNF, so the output is a standard DIMACS formula any
solver accepts.
"""

from __future__ import annotations

from collections import defaultdict

Lit = int
Bits = list[Lit]  # least significant first


class CNF:
    TRUE: Lit = 1
    FALSE: Lit = -1

    def __init__(self) -> None:
        self.nvars = 1
        self.clauses: list[list[Lit]] = [[self.TRUE]]
        self.gates = 0  # non-trivial gates created, for reporting

    # -- variables and clauses ------------------------------------------------

    def var(self) -> Lit:
        self.nvars += 1
        return self.nvars

    def vars(self, n: int) -> Bits:
        return [self.var() for _ in range(n)]

    def clause(self, *lits: Lit) -> None:
        self.clauses.append(list(lits))

    @staticmethod
    def is_const(lit: Lit) -> bool:
        return abs(lit) == 1

    # -- gates ----------------------------------------------------------------

    def AND(self, a: Lit, b: Lit) -> Lit:
        if a == self.FALSE or b == self.FALSE or a == -b:
            return self.FALSE
        if a == self.TRUE or a == b:
            return b
        if b == self.TRUE:
            return a
        z = self.var()
        self.gates += 1
        self.clause(-z, a)
        self.clause(-z, b)
        self.clause(z, -a, -b)
        return z

    def OR(self, a: Lit, b: Lit) -> Lit:
        return -self.AND(-a, -b)

    def XOR(self, a: Lit, b: Lit) -> Lit:
        if a == self.FALSE:
            return b
        if b == self.FALSE:
            return a
        if a == self.TRUE:
            return -b
        if b == self.TRUE:
            return -a
        if a == b:
            return self.FALSE
        if a == -b:
            return self.TRUE
        z = self.var()
        self.gates += 1
        self.clause(-z, a, b)
        self.clause(-z, -a, -b)
        self.clause(z, -a, b)
        self.clause(z, a, -b)
        return z

    def ITE(self, c: Lit, t: Lit, e: Lit) -> Lit:
        """c ? t : e"""
        if c == self.TRUE:
            return t
        if c == self.FALSE:
            return e
        if t == e:
            return t
        if t == self.TRUE and e == self.FALSE:
            return c
        if t == self.FALSE and e == self.TRUE:
            return -c
        z = self.var()
        self.gates += 1
        self.clause(-c, -t, z)
        self.clause(-c, t, -z)
        self.clause(c, -e, z)
        self.clause(c, e, -z)
        return z

    def half_adder(self, a: Lit, b: Lit) -> tuple[Lit, Lit]:
        return self.XOR(a, b), self.AND(a, b)

    def full_adder(self, a: Lit, b: Lit, c: Lit) -> tuple[Lit, Lit]:
        """(sum, carry) = a + b + c, with the constant cases folded."""
        lits = [a, b, c]
        consts = [l for l in lits if self.is_const(l)]
        if consts:
            rest = [l for l in lits if not self.is_const(l)]
            ones = consts.count(self.TRUE)
            if ones == 0:
                if len(rest) == 2:
                    return self.half_adder(rest[0], rest[1])
                if len(rest) == 1:
                    return rest[0], self.FALSE
                return self.FALSE, self.FALSE
            if ones == 1:
                if len(rest) == 2:
                    # a + b + 1: sum = NOT(a xor b), carry = a or b
                    return -self.XOR(rest[0], rest[1]), self.OR(rest[0], rest[1])
                if len(rest) == 1:
                    return -rest[0], rest[0]
                return self.TRUE, self.FALSE
            if ones == 2:
                if len(rest) == 1:
                    return rest[0], self.TRUE
                return self.FALSE, self.TRUE
            return self.TRUE, self.TRUE
        # Equal or complementary inputs: fold as well.
        if a == b:
            return c, a  # 2a + c: sum c, carry a
        if a == -b:
            return -c, c  # a + not a + c = 1 + c
        if a == c:
            return b, a
        if b == c:
            return a, b
        if a == -c:
            return -b, b
        if b == -c:
            return -a, a
        s = self.var()
        cy = self.var()
        self.gates += 2
        # s = a xor b xor c, written out over all eight assignments
        for x in (a, -a):
            for y in (b, -b):
                for w in (c, -c):
                    # Under the assignment that makes x, y and w all true, input
                    # a is true exactly when x is a (not its negation), and so on;
                    # s must equal the parity of the number of true inputs.
                    trues = (x == a) + (y == b) + (w == c)
                    self.clause(-x, -y, -w, s if trues % 2 == 1 else -s)
        # cy = majority(a, b, c)
        self.clause(-a, -b, cy)
        self.clause(-a, -c, cy)
        self.clause(-b, -c, cy)
        self.clause(a, b, -cy)
        self.clause(a, c, -cy)
        self.clause(b, c, -cy)
        return s, cy

    # -- integers -------------------------------------------------------------

    def const(self, value: int, width: int | None = None) -> Bits:
        if value < 0:
            raise ValueError("only non-negative constants")
        width = value.bit_length() if width is None else width
        if value >> width:
            raise ValueError("constant does not fit")
        return [self.TRUE if value >> i & 1 else self.FALSE for i in range(width)]

    def sum_rows(self, rows: list[tuple[int, Bits]]) -> Bits:
        """The integer sum of shifted bit-vectors, by column compression.

        Each row is (shift, bits), standing for bits * 2^shift. The result is
        wide enough to hold the sum exactly.
        """
        cols: dict[int, list[Lit]] = defaultdict(list)
        top = -1
        for shift, bits in rows:
            for i, lit in enumerate(bits):
                if lit != self.FALSE:
                    cols[shift + i].append(lit)
                    top = max(top, shift + i)
        out: Bits = []
        i = 0
        while i <= top or (i in cols and cols[i]):
            col = cols[i]
            # Pairs of constant ones are a carry into the next column.
            ones = col.count(self.TRUE)
            col = [l for l in col if l != self.TRUE]
            if ones >= 2:
                cols[i + 1].extend([self.TRUE] * (ones // 2))
                top = max(top, i + 1)
            if ones % 2:
                col.append(self.TRUE)
            while len(col) >= 3:
                s, cy = self.full_adder(col.pop(), col.pop(), col.pop())
                col.append(s)
                if cy != self.FALSE:
                    cols[i + 1].append(cy)
                    top = max(top, i + 1)
            if len(col) == 2:
                s, cy = self.half_adder(col[0], col[1])
                if cy != self.FALSE:
                    cols[i + 1].append(cy)
                    top = max(top, i + 1)
                out.append(s)
            elif len(col) == 1:
                out.append(col[0])
            else:
                out.append(self.FALSE)
            i += 1
        return out or [self.FALSE]

    def add(self, a: Bits, b: Bits) -> Bits:
        return self.sum_rows([(0, a), (0, b)])

    def mul(self, a: Bits, b: Bits) -> Bits:
        """Schoolbook product: one AND per bit pair, then column compression."""
        rows = [(j, [self.AND(x, y) for x in a]) for j, y in enumerate(b) if y != self.FALSE]
        return self.sum_rows(rows) if rows else [self.FALSE]

    def square(self, a: Bits) -> Bits:
        """a^2 using the symmetry a_i a_j = a_j a_i: the cross terms appear
        once, shifted up by one, and the diagonal is a_i itself."""
        rows: list[tuple[int, Bits]] = []
        n = len(a)
        for i in range(n):
            rows.append((2 * i, [a[i]]))
            cross = [self.AND(a[i], a[j]) for j in range(i + 1, n)]
            if cross:
                rows.append((2 * i + 1 + 1, cross))  # 2 * a_i a_j 2^(i+j), j > i
        return self.sum_rows(rows)

    def mul_const(self, a: Bits, c: int) -> Bits:
        """a * c for a non-negative constant c: a shifted sum of copies of a."""
        if c < 0:
            raise ValueError("only non-negative constants")
        rows = [(j, a) for j in range(c.bit_length()) if c >> j & 1]
        return self.sum_rows(rows) if rows else [self.FALSE]

    def product(self, factors: list[Bits]) -> Bits:
        out = factors[0]
        for f in factors[1:]:
            out = self.mul(out, f)
        return out

    def less_than(self, a: Bits, b: Bits) -> Lit:
        """The literal a < b (unsigned)."""
        n = max(len(a), len(b))
        a = a + [self.FALSE] * (n - len(a))
        b = b + [self.FALSE] * (n - len(b))
        lt = self.FALSE  # a[0..i] < b[0..i]
        for i in range(n):
            lt = self.OR(self.AND(-a[i], b[i]), self.AND(-self.XOR(a[i], b[i]), lt))
        return lt

    def assert_true(self, lit: Lit) -> None:
        if lit == self.FALSE:
            raise ValueError("asserting a constant false: the formula is trivially unsatisfiable")
        if lit != self.TRUE:
            self.clause(lit)

    def assert_equal(self, a: Bits, b: Bits) -> None:
        n = max(len(a), len(b))
        a = a + [self.FALSE] * (n - len(a))
        b = b + [self.FALSE] * (n - len(b))
        for x, y in zip(a, b):
            if self.is_const(x) and self.is_const(y):
                if x != y:
                    raise ValueError("constants differ: the formula is trivially unsatisfiable")
            elif self.is_const(x):
                self.clause(y if x == self.TRUE else -y)
            elif self.is_const(y):
                self.clause(x if y == self.TRUE else -x)
            elif x != y:
                self.clause(-x, y)
                self.clause(x, -y)

    def assert_less_than_const(self, a: Bits, c: int) -> None:
        self.assert_true(self.less_than(a, self.const(c)))

    # -- modular arithmetic -----------------------------------------------------

    def reduce(self, x: Bits, p: int, mode: str = "witness") -> Bits:
        """x mod p, as an L-bit vector, by one of three constructions.

        witness    fresh r and quotient q with x = q p + r, r < p. Smallest, but q
                   is free: the solver has to search for it.
        restoring  long division, one conditional subtraction per bit. Every bit
                   is a function of x, so unit propagation computes the remainder
                   once x is known.
        fold       for p = 2^L - c with small c: hi 2^L + lo = hi c + lo, repeated,
                   then two conditional subtractions. Also fully determined.
        """
        L = p.bit_length()
        if all(self.is_const(l) for l in x):
            value = sum(1 << i for i, l in enumerate(x) if l == self.TRUE)
            return self.const(value % p, L)
        if len(x) < L:
            return x  # below 2^(L-1) <= p
        if mode == "witness":
            qwidth = max(1, len(x) - L + 1)  # x < 2^w  =>  q = floor(x / p) < 2^(w - L + 1)
            q = self.vars(qwidth)
            r = self.vars(L)
            self.assert_less_than_const(r, p)
            self.assert_equal(self.sum_rows([(0, self.mul_const(q, p)), (0, r)]), x)
            return r
        if mode == "restoring":
            return self.reduce_restoring(x, p)
        if mode == "fold":
            return self.reduce_fold(x, p)
        raise ValueError(f"unknown reduction mode {mode!r}")

    def conditional_subtract(self, r: Bits, p: int) -> Bits:
        """r - p if r >= p else r, with the width of r (at least L + 1 bits).

        r + (2^w - p) has its bit w set exactly when r >= p, so one adder gives
        both the comparison and the difference. The caller truncates once it
        knows the result is below p.
        """
        L = p.bit_length()
        w = max(len(r), L + 1)
        r = r + [self.FALSE] * (w - len(r))
        s = self.sum_rows([(0, r), (0, self.const((1 << w) - p))])
        s = s + [self.FALSE] * (w + 1 - len(s))
        ge = s[w]
        return [self.ITE(ge, s[i], r[i]) for i in range(w)]

    def reduce_restoring(self, x: Bits, p: int) -> Bits:
        L = p.bit_length()
        if len(x) <= L:
            return self.conditional_subtract(x, p)[:L]  # x < 2^L < 2p
        r = x[len(x) - (L - 1):]  # the top L-1 bits are below 2^(L-1) <= p
        for i in range(len(x) - L, -1, -1):
            r = self.conditional_subtract([x[i]] + r, p)[:L]  # 2r + x_i < 2p
        return r

    def reduce_fold(self, x: Bits, p: int) -> Bits:
        L = p.bit_length()
        c = (1 << L) - p
        if c <= 0 or c.bit_length() > L // 2:
            raise ValueError("fold needs p = 2^L - c with c small")
        while len(x) > L + 1:
            hi, lo = x[L:], x[:L]
            x = self.sum_rows([(0, lo), (0, self.mul_const(hi, c))])
        # x < 2^(L+1) = 2p + 2c: two conditional subtractions leave it below p.
        return self.conditional_subtract(self.conditional_subtract(x, p), p)[:L]

    def assert_zero_mod(self, rows: list[tuple[int, Bits]], p: int, mode: str = "witness") -> None:
        """Assert that the integer sum of `rows` is divisible by p."""
        total = self.sum_rows(rows)
        L = p.bit_length()
        if mode == "witness":
            qwidth = max(1, len(total) - L + 1)
            q = self.vars(qwidth)
            self.assert_equal(self.mul_const(q, p), total)
        else:
            self.assert_equal(self.reduce(total, p, mode), [])

    def exclude(self, bits: Bits, value: int) -> None:
        """Forbid bits == value."""
        lits = []
        for i, lit in enumerate(bits):
            want = value >> i & 1
            if self.is_const(lit):
                if (lit == self.TRUE) != bool(want):
                    return  # already excluded
                continue
            lits.append(-lit if want else lit)
        if not lits:
            raise ValueError("excluding the only possible value")
        self.clause(*lits)

    # -- output -------------------------------------------------------------------

    def dimacs(self) -> str:
        lines = [f"p cnf {self.nvars} {len(self.clauses)}"]
        lines.extend(" ".join(map(str, c)) + " 0" for c in self.clauses)
        return "\n".join(lines) + "\n"


def lit_true(lit: Lit, model: set[Lit]) -> bool:
    """Whether a literal holds under a model given as the set of true variables."""
    if lit == CNF.TRUE:
        return True
    if lit == CNF.FALSE:
        return False
    return (lit in model) if lit > 0 else (-lit not in model)


def value_of(bits: Bits, model: set[Lit]) -> int:
    """Decode a bit-vector under a model given as the set of true variables."""
    out = 0
    for i, lit in enumerate(bits):
        if lit_true(lit, model):
            out |= 1 << i
    return out
