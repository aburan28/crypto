# A SAT solver for the prime-field point decomposition problem

Status: working solver with measured results on toy fields (12 to 20 bits). The measurements
below were made on 4 cores; conflict counts are the machine-independent figure, wall-clock
times are indicative.

This directory holds a SAT-based solver for the step of elliptic-curve index calculus that
decides everything: writing a random point as a sum of factor-base points, on a curve over a
prime field. It encodes Semaev's summation polynomials as CNF, runs any of eight CDCL
solvers on the result, checks every answer against the group law, and measures how the cost
grows. The finding is negative and specific: on every encoding tried, the solver's work grows
like the number of candidate tuples, $2^{m\ell}$, so it never does better than enumerating the
factor base, and it is roughly $2^{\ell}$ times worse than the trivial algorithm that fixes
$m-1$ points and looks the last one up. The one design choice that changed the exponent was
eliminating the intermediate witness for $m = 3$; nothing changed it for the better beyond the
enumeration bound.

## The problem

Let $E / \mathbf{F}_p$: $y^2 = x^3 + ax + b$ have prime order $N$, and let the factor base be
the interval set

$$\mathcal{F}_\ell = \{\, P \in E(\mathbf{F}_p) : 0 \le x(P) < 2^{\ell} \,\},$$

about $2^{\ell}$ points, $2^{\ell - 1}$ up to sign. The **point decomposition problem** (PDP) with
parameters $(\ell, m)$: given $R \in E(\mathbf{F}_p)$, find $P_1, \dots, P_m \in \mathcal{F}_\ell$
with $\pm P_1 \pm \dots \pm P_m = R$, or report that there are none. Index calculus calls this
about $|\mathcal{F}_\ell|$ times to collect relations, then does linear algebra mod $N$; the
decomposition probability is about $2^{m\ell}/(m!\,p)$, so $m\ell \approx \log_2 p$ is the
useful regime, with success rates near $1 - e^{-1/2} \approx 39\%$ for $m = 2$ and
$15\%$ for $m = 3$. Over an extension field the natural factor base is a subfield and Weil
descent turns the problem into a polynomial system over the small field; over a prime field there
is no subfield, the "smallness" of $x$ is a condition on an integer, and this is the setting in
which no algebraic method has beaten generic algorithms (see the lab's
[summation polynomials](../../cryptanalysis/summation-polynomials.html) page and the
[three settings](../../notes/index-calculus-three-settings.html) note).

Two trivial algorithms set the bar. **Enumeration**: for each $x_1 \in \mathcal{F}_\ell$ (and
each sign), compute $R \mp P_1$ and check whether its $x$ is below $2^\ell$, in $O(2^{\ell})$
group operations; for general $m$, enumerate $m - 1$ points and look the last one up, $O(2^{(m-1)\ell})$.
**Pollard rho** solves the whole ECDLP in $\sqrt{\pi N / 2} \approx 1.25 \cdot 2^{\log_2 p / 2}$
operations, without any decomposition at all. For $m = 2$ and $2\ell = \log_2 p$ the two cost the
same, $2^{\log_2 p/2}$, so an index-calculus attack can only win if its decomposition routine
is *cheaper than enumerating the factor base*. That is the question the solver answers.

## Encodings

All encodings are $x$-only, through Semaev's third summation polynomial

$$S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2\big((x_1 + x_2)(x_1 x_2 + a) + 2b\big)x_3 + (x_1 x_2 - a)^2 - 4b(x_1 + x_2),$$

which vanishes exactly when points with those $x$-coordinates sum to $O$ over the algebraic
closure. The unknowns are the $\ell$ bits of each $x_i$; the integer value of a polynomial in
them is computed by an adder-tree circuit and asserted to be $0 \bmod p$.

**Witness chain** (`default`, any $m$). Rather than Semaev's $S_{m+1}$, which has degree
$2^{m-1}$ in every variable, the chain keeps the intermediate sums as free $\log_2 p$-bit
witnesses $t_i$:

$$S_3(x_1, x_2, t_1) = 0,\quad S_3(t_1, x_3, t_2) = 0,\quad \dots,\quad S_3(t_{m-2}, x_m, x_R) = 0.$$

Elimination is what makes $S_{m+1}$ expensive for Gröbner methods; a SAT solver pays nothing
to *write down* an existential variable, so every equation stays quadratic in each argument.
Each $S_3$ is written in the symmetric functions $e_1 = u + v$, $e_2 = uv$ of its two inputs
(9 monomials instead of 13; `symmetric=False` uses the plain form).

**Soundness of $x$-only.** $S_3 = 0$ allows points over $\overline{\mathbf{F}}_p$. Since the
$x_i$ are in $\mathbf{F}_p$, each point is either rational or on the quadratic twist, embedded in
$E(\mathbf{F}_{p^2})$ as the points negated by Frobenius; those form a subgroup $H$. A rational
$R$ of order $> 2$ is not in $H$, and $-R - P_1$ for $P_1 \in H$ is neither in $H$ nor rational
unless $2R = O$. So with $x_R$ rational, every solution of the chain is a genuine decomposition
up to signs, which are recovered afterwards by trying them (a 2-torsion intermediate could in
principle admit a twist solution, so every model is verified by point arithmetic and blocked
if it fails; in all runs below no spurious model was ever produced).

**Direct $S_4$** (`direct=True`, $m = 3$). The eliminated polynomial
$S_4 = \mathrm{Res}_T\big(S_3(x_1, x_2, T), S_3(T, x_3, x_R)\big)$, computed symbolically as the
$4 \times 4$ Sylvester determinant and rewritten in the elementary symmetric functions
$e_1, e_2, e_3$ of $x_1, x_2, x_3$: 35 monomials of degree at most 4 in each $x_i$, instead of
125 (`elimination.py`, checked against the group law in `tests/test_encode.py`).

**Modular reduction.** Three constructions of "$X \equiv 0 \pmod p$" for an integer circuit $X$:

- `witness`: a free quotient $q$ and the integer equality $X = q \cdot p$;
- `restoring`: long division, one conditional subtraction per bit, in which the borrow of a single
  adder serves as the comparator, so every bit is a function of $X$ and unit propagation
  computes the remainder once $X$ is known;
- `fold`: for pseudo-Mersenne $p = 2^L - c$, the shape of the Curve25519 and secp256k1 primes,
  $\mathrm{hi} \cdot 2^L + \mathrm{lo} \equiv \mathrm{hi} \cdot c + \mathrm{lo}$ repeated, then
  two conditional subtractions.

`reduce="lazy"` reduces once per equation; `reduce="eager"` also reduces every intermediate
product wider than $p$.

**Options that shape the search.** `symmetry` imposes $x_1 \le x_2 \le \dots \le x_m$ (a
decomposition is a multiset); `table` adds one clause per $x < 2^\ell$ that is *not* the
$x$-coordinate of a rational point, which is the factor base written out as a table and halves
each variable's domain.

**Circuits.** `cnf.py` is a small Tseitin builder: AND, XOR, ITE, a full adder with its 3-input
XOR and majority written out directly, column compression for sums of many rows (one full adder
per addend bit, no final carry-propagate adder), schoolbook and squaring multipliers, a
comparator, constant multiplication as shifted copies, and constant folding so that constants
never create gates. Every gadget is checked exhaustively on small widths against Python's integers
(`tests/test_cnf.py`), including a fuzz over sums whose full adders are fed negated literals,
which is where the one real bug in the first version lived.

**Solvers.** Through `python-sat`: CaDiCaL 1.9.5 and 1.5.3, Kissat 4.0.4, Glucose 4, MapleChrono,
Lingeling, MiniSat 2.2; and CryptoMiniSat 5 through `pycryptosat`. Timeouts are enforced at the
process level by the benchmark runner, because CaDiCaL and Kissat cannot be interrupted from
Python.

## Protocol

Instances are deterministic: for each field size, `instances.py` derives one prime-order curve
(random prime, or the largest pseudo-Mersenne prime of that size) and six targets $R = kG$ from
labelled SHA-256 counter-mode generators, so every number below can be re-derived from its name.
For every instance with $2^{(m-1)\ell} \le 2^{20}$ the brute-force answer (all decompositions)
is computed and the solver's verdict must agree with it; the `agree` column records this. Every
SAT answer is additionally verified by point arithmetic. Each job runs in its own process with a
hard timeout. The grids (`bench.py`):

| grid | what varies | fixed |
|---|---|---|
| `scaling2` | field size 12, 14, 16, 18, 20 bits | $m = 2$, $\ell = L/2$, default encoding, CaDiCaL |
| `scaling3` | field size 12, 15, 18 bits | $m = 3$, $\ell = L/3$, witness chain, CaDiCaL |
| `length` | $m = 2, 3, 4$ with $\ell = 8, 6, 4$ | 16-bit field |
| `elimination` | witness chain vs direct $S_4$ | $m = 3$, 12 and 15 bits |
| `ablation` | each option in turn | 16-bit field, $m = 2$ |
| `fold` | witness, restoring, fold, fold+eager | $p = 2^{16} - 15$, $m = 2$ |
| `solvers` | eight backends | 16-bit field, $m = 2$, default encoding |

The primary measure is the number of **conflicts**, which does not depend on the machine or on
what else was running; times are reported as medians over the six targets of one grid and were
taken with four jobs sharing four cores. SAT and UNSAT instances are reported separately: in
relation collection most calls are UNSAT, so that is the cost that matters.

Reproduce everything with

```sh
cd experiments/sat-pdp
pip install -r requirements.txt
python3 -m unittest discover -s tests          # ~2 min; every gadget and encoding against brute force
python3 -m pdpsat.cli bench ablation            # or fold, solvers, scaling2, length, scaling3, elimination
python3 -m pdpsat.cli report results/*.jsonl > results/REPORT.md
python3 -m pdpsat.cli solve --bits 16 --ell 8 --m 2 --solver kissat4    # one instance, JSON out
python3 -m pdpsat.cli solve --bits 16 --ell 8 --m 2 --dimacs pdp.cnf   # just the formula
python3 -m pdpsat.index_calculus --bits 14 --ell 7                      # the whole attack, SAT inside
```

## Results

{{RESULTS}}

## What this does and does not show

{{DISCUSSION}}

## Files

- `pdpsat/cnf.py`: the CNF builder and arithmetic gadgets.
- `pdpsat/semaev.py`: $S_3$ as monomial tables, plain and symmetric, with a closed-form check.
- `pdpsat/elimination.py`: $S_4$ by resultant and its rewriting in $e_1, e_2, e_3$.
- `pdpsat/encode.py`: the instance-to-CNF encodings and their options.
- `pdpsat/solve.py`: solver backends, model verification, blocking, statistics.
- `pdpsat/ecc.py`, `truth.py`, `linalg.py`: curve arithmetic, prime-order curve generation by
  baby-step giant-step point counting, brute-force decomposition, Gaussian elimination mod $N$.
- `pdpsat/index_calculus.py`: the full attack with the SAT decomposer inside.
- `pdpsat/instances.py`, `bench.py`, `cli.py`: deterministic instances, grids, runner, report.
- `results/`: raw per-job JSON lines, the rendered report, the index-calculus run.

## References

{{REFERENCES}}
