> **Provenance.** Imported on 2026-12-13 from `isogeny-labs/isogeny-labs`, directory `experiments/sat-pdp`
> at commit `e103ef9` (PR #29, merged 2026-11-22, and PR #121), with its full history (`git subtree`).
> The study is written in Python. Under this repository's AGENTS.md ("Implementation language: no Python")
> it is kept here as a **source snapshot and historical measurements, labelled as Python-provenance
> evidence**: it is not a working harness of this repository, no Python run is added here, and no new
> performance claim is made from it. Every timing below is a historical Python timing. Continuing the line
> requires a native (Rust) replacement of the decomposer and harness before any further comparison.
> The former lane instructions are in `LANE_RULES.md` (renamed from `CLAUDE.md` so that they do not act
> as instructions in this repository); AGENTS.md governs. Rho comparisons in this file are recorded as
> distance remaining, not as a gate (AGENTS.md "Success criterion"). All results `[pcc:unverified]`.
> Six raw result files over 64 KiB are not in the tree: see `results/LARGE_RESULTS_MANIFEST.md` for their
> hashes and the one-line extraction from this repository's history.

# A SAT solver for the prime-field point decomposition problem

Status: working solver with measured results on toy fields (12 to 20 bits). The measurements
below were made on 4 cores; conflict counts are the machine-independent figure, wall-clock
times are indicative.

This directory holds a SAT-based solver for the step of elliptic-curve index calculus that
decides everything: writing a random point as a sum of factor-base points, on a curve over a
prime field. It encodes Semaev's summation polynomials as CNF, runs any of eight CDCL
solvers on the result, checks every answer against the group law, and measures how the cost
grows. The finding is negative and specific: on every encoding tried, the solver's conflicts grow
like the number of candidate tuples, $2^{m\ell}$ (fitted exponent 0.86 to 0.95 per bit of
$m\ell$), so it never does better than enumerating the factor base, and it is a factor $2^{\ell}$
in operations, and five orders of magnitude in time at 20 bits, behind the trivial algorithm that
fixes $m - 1$ points and looks the last one up. Encoding choices move the constant: symmetry
breaking and an explicit factor-base table by 2 to 4 times, and eliminating the intermediate
witness for $m = 3$ by 25 to 50 times. Nothing moved the exponent below the enumeration bound.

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

All numbers are from `results/REPORT.md`, rendered from the raw per-job files in `results/`
by `python3 -m pdpsat.cli report`. 240 jobs were run; in every one that finished, the solver's
verdict agreed with brute force, and no spurious model was ever produced. Conflicts are
geometric means over the six targets of a class; times are medians.

### The solver enumerates the factor base

$m = 2$, $\ell = L/2$, default encoding (witness chain, symmetry, lazy reduction), CaDiCaL 1.9.5:

| field | UNSAT conflicts | UNSAT time | SAT conflicts | SAT time | brute force, all solutions | $2^{2\ell}$ |
|---|---|---|---|---|---|---|
| 12 bits, $\ell = 6$ | 4,087 | 0.63 s | 3,086 | 0.52 s | < 1 ms | 4,096 |
| 14 bits, $\ell = 7$ | 21,396 | 4.1 s | 6,724 | 1.5 s | < 1 ms | 16,384 |
| 16 bits, $\ell = 8$ | 56,135 | 17 s | 21,523 | 9.9 s | 2 ms | 65,536 |
| 18 bits, $\ell = 9$ | 213,482 | 94 s | 76,086 | 31 s | 2 ms | 262,144 |
| 20 bits, $\ell = 10$ | 908,281 | 467 s | 343,844 | 213 s | 6 ms | 1,048,576 |

A least-squares fit of $\log_2(\text{conflicts})$ against $m\ell$ over all 13 UNSAT runs has
slope **0.95** (SAT: 0.88); the time slope is 1.18, since the formula also grows with $L$. At 20
bits the UNSAT conflict count is $0.87 \cdot 2^{2\ell}$: the solver refutes an instance by
visiting, up to a constant, every ordered pair of $x$-coordinates. The trivial enumeration visits
$2^{\ell} \approx 10^3$ of them and finishes in milliseconds; brute force here computes *all*
decompositions, and is still five orders of magnitude faster than the SAT refutation.

With the best options from the ablation (the factor-base table added to the default; grid
`best`), the slope is 0.89 and the 20-bit UNSAT count drops to $0.21 \cdot 2^{2\ell}$ (218,887
conflicts, 110 s): a constant-factor gain of about 4, the exponent unchanged.

### Options change the constant, not the exponent

16-bit field, $m = 2$, $\ell = 8$, geometric-mean conflicts over the same six targets:

| change from the default | all | UNSAT | effect |
|---|---|---|---|
| default (witness, lazy, symmetry, symmetric $S_3$) | 29,627 | 56,135 | |
| `restoring` reduction | 27,443 | 56,225 | none |
| `fold` reduction on $p = 2^{16} - 15$ (grid `fold`, witness there: 33,686 / 58,634) | 28,037 | 56,068 | none |
| plain $S_3$ in $x_1, x_2$ instead of $e_1, e_2$ | 33,442 | 51,763 | none |
| no symmetry breaking | 61,691 | 218,195 | 4x worse on UNSAT |
| `eager` reduction (every wide product reduced through its own witness) | 640,351 | 1,320,470 | 20x worse |
| factor-base `table` | 8,233 | 25,786 | 2 to 4x better |

The three constructions of modular reduction give the same counts to within noise: whether the
quotient is a free witness, a restoring-division circuit or a pseudo-Mersenne fold, the solver's
search is over the $x$ bits, and witness-freeness buys nothing. What hurts is *adding*
existential bits (eager reduction), and what helps is shrinking the domain the solver must cover
(symmetry breaking halves the ordered pairs; the table halves each variable's domain), by about
the factor the domain shrinks.

### The one encoding decision that matters: eliminate the witness

$m = 3$, same instances, witness chain against the direct symmetric $S_4$ (grids `elimination`,
`length`):

| field | chain conflicts | chain time | direct $S_4$ conflicts | direct time | $2^{3\ell}$ |
|---|---|---|---|---|---|
| 12 bits, $\ell = 4$ (6 UNSAT) | 77,574 | 28 s | 3,159 | 7.0 s | 4,096 |
| 15 bits, $\ell = 5$ (4 UNSAT) | 1,475,599 | 956 s | 31,125 | 92 s | 32,768 |
| 16 bits, $\ell = 6$ | 5 of 6 timed out (4 at 1800 s, 1 at 900 s) | | 54,104 (1 of 6 timed out at 900 s) | 674 s | 262,144 |
| 18 bits, $\ell = 6$ (3 UNSAT) | not run | | 100,196 | 860 s | 262,144 |

The chain is 25 to 50 times more conflicts than the direct polynomial on the same instance: the
free $L$-bit intermediate $t_1$ is a second search space the solver cannot propagate away. The
direct $S_4$ formula is 4 to 6 times larger (373k clauses at 18 bits) and slower per conflict,
but its UNSAT counts sit at $0.4$ to $0.95 \cdot 2^{3\ell}$ with a fitted slope of 0.86 per bit of
$m\ell$ (grid `scaling3`): again the enumeration bound, now for triples, against $2^{2\ell}$ for
the meet-in-the-middle enumeration. With two witnesses ($m = 4$, $\ell = 4$, $2^{16}$ candidate
tuples) no instance finished in 900 s. For Gröbner methods, elimination is the expensive step;
for a SAT solver, on this problem, it is the cheap one.

### Backends

16-bit field, $m = 2$, default encoding, same six instances (grid `solvers`): CaDiCaL 1.5.3 and
1.9.5, Kissat 4.0.4 and CryptoMiniSat 5.17 finish within a factor of two of one another (medians
16 to 24 s); Glucose 4 and MapleChrono need about 5 times the conflicts, Lingeling 2 times, and
MiniSat 2.2 about 20 times (median 174 s). CryptoMiniSat's XOR reasoning does not help: the
XORs here are the local 3-input sums inside adders, not long linear constraints.

### The whole attack

`results/index_calculus_sat_14b.json` and `results/index_calculus_bruteforce_14b.json`: the same
14-bit prime-order curve ($p = 15307$, $N = 15271$), factor base $x < 2^7$ (66 points), $m = 2$,
the same random walk of targets $R = aG + bQ$, decomposed once by the SAT solver and once by
brute force. Both recovered $k = 5426$, verified by $kG = Q$.

| | SAT (CaDiCaL 1.9.5) | brute force |
|---|---|---|
| targets drawn / relations | 170 / 75 | 170 / 75 |
| decomposition rate | 44% | 44% |
| time in SAT calls / in UNSAT calls | 141 s / 346 s | |
| total | 488 s | 0.08 s |
| cost per relation | 6.5 s | 0.9 ms |

Seventy-one percent of the solver's time went into proving that a target does *not* decompose,
which is the normal case in relation collection and the one the method has to be good at.
Pollard rho on this group needs about $\sqrt{\pi N / 2} \approx 155$ group operations.

## What this does and does not show

**What was measured.** On every encoding tried, and on every solver, the number of conflicts
needed to refute a point decomposition instance over a prime field tracks the number of candidate
tuples, $2^{m\ell}$, with a fitted exponent of 0.86 to 0.95 per bit and a constant between 0.2 and
0.9. The encoding options move the constant by the factor they shrink the domain; the
construction of the modular arithmetic does not move it at all; a full-size existential variable
multiplies it by 25 to 50. The solver is doing a disguised exhaustive search over the factor
base, and doing it with a clause database rather than a dictionary.

**Why.** CDCL earns its keep when a partial assignment implies something: a unit clause fires, a
conflict is learned, a region of the search space is cut. The constraint here is a polynomial
identity modulo $p$. Fixing the high bits of $x_1$ and $x_2$ says nothing about whether
$S_3(x_1, x_2, x_R) \equiv 0$, because the reduction modulo $p$ mixes every bit of the product
into every bit of the result; only a complete assignment can be refuted, and then the circuit
propagates to a conflict in one pass. The learned clauses cover a few assignments each (the ratio
below 1 in the conflicts column), which is all the structure there is. The trivial algorithm does
better because it has a tool the solver cannot express: given $x_1$, it *solves* for $x_2$ with
one square root in $\mathbf{F}_p$, where the solver must guess $x_2$ bit by bit.

This is the SAT counterpart of what Petit, Kosters and Messeng found for Gröbner bases over prime
fields, and the mirror image of the binary-field situation. Over $\mathbf{F}_{2^n}$ the Weil
descent writes each unknown in a basis of the field over $\mathbf{F}_2$, so the Boolean variables
*are* field coordinates and the descended system is a set of low-degree Boolean polynomials;
Trimoska, Ionica and Dequen's WDSat exploits the resulting XOR structure and beats F4 by two
orders of magnitude. Over $\mathbf{F}_p$ the binary digits of a field element have no algebraic
meaning; the carry chains destroy the locality that propagation needs. The interval factor base
is a condition on an *integer*, not on a field element, and the two structures do not talk.

**The boundary.** As encoded here, SAT-based decomposition costs at least $2^{m\ell}$ conflicts
per target, against $2^{(m-1)\ell}$ group operations for enumeration and $2^{\log_2 p / 2}$ for
Pollard rho on the whole problem. Since $m\ell \approx \log_2 p$, relation collection would cost
$|\mathcal{F}| \cdot m! \cdot 2^{\log_2 p}$ conflicts: worse than rho by a factor of $p^{1/2}$ before
counting the cost of a conflict. There is no field size at which this crosses over, because the
measured exponent is already at the enumeration bound and cannot go below it without the solver
pruning partial assignments, which no encoding here made it do. The practical reading for
prime-field curves is the one the lab's
[summation polynomials](../../cryptanalysis/summation-polynomials.html) page already gives:
unaffected, and now with a measured SAT baseline attached.

**What would have to change.** A factor base whose membership predicate propagates under
partial assignments of the field element (not an interval, which propagates only through the
integer order); an endomorphism or automorphism that identifies many targets so that one
refutation serves several, as in the lab's
[automorphism-orbit plan](../../research/automorphism-orbit-experiments.md); or a representation
of $\mathbf{F}_p$ in which the constraint becomes nearly linear. None of these is known. A lattice
view of the same equation, treating the monomials in $x_1, x_2$ as small unknowns in one modular
linear relation, runs into Coppersmith-type bounds that need the unknowns far below $p^{1/2}$,
where decompositions are too rare to be useful; that is the other half of why this problem has
resisted.

**Limitations of the measurement.** Fields of 12 to 20 bits, six targets per class, one curve per
field size; CaDiCaL for all scaling runs; wall-clock times with four jobs on four cores, so the
conflict counts are the figure to compare. The $m = 3$ chain at 16 bits mixes 1800 s and 900 s
timeouts (the limit was lowered after the first four instances expired). The absence of a
propagating encoding is an empirical statement about the encodings tried, not a theorem.

## Follow-up experiments

Two further rounds were run on the same deterministic instances; raw results are in
`results/`, with `results/PRIMEFIELD.md`, `results/collect_14b.txt`, `results/variants_14b_16b.txt`,
`results/incremental.json`, `results/cubes_idle.json` and the `orbit_14b_*.json` files holding
the numbers quoted here. Every variant was checked against brute force before it was timed.

**Engineering of the search (ten variants, `pdpsat/{incremental,parallel,automorphism,variants,cpsat,batch,collect}.py`).**
None changed the exponent. In conflicts at 16 to 20 bits: cube-and-conquer on 16 cubes gives
3.7 to 4.0x less wall time on four cores for UNSAT and 5 to 6x for SAT (idle machine); the
OR-Tools CP-SAT model has the same fitted exponent (1.00 per bit) and 2 to 10x less wall time,
13% of $2^{2\ell}$ conflicts with the factor base as its domain; early rank stop needs about a
third fewer relations; the canonicalised automorphism-orbit factor base on $j = 0$ curves gives
the expected halving of relations needed at equal points (`orbit-ell6` vs `interval-ell7`:
43 vs 76 relations, 57 vs 144 targets, 255 vs 438 s). Incremental solving with $x_R$ as
assumptions saves 10 to 25% of conflicts but the variable-$x_R$ circuit is 3 to 4x slower;
the $(e_1, d)$ coordinates, the prefix-trie table, batching targets behind a selector,
harvesting every decomposition, a conflict budget and the in-formula orbit multiplexer were
all neutral or worse (batching 4 to 5x worse per relation, the multiplexer about 50x).

**Prime-field structure (`pdpsat/primefield.py`, `primefield_extra.py`, grids `smallb`, `square`).**

| idea | measured | reading |
|---|---|---|
| $a = 0$, smallest prime-order $b$ | exponent 0.91 vs 0.95; 462k vs 475k conflicts at 20 bits | the circuit is 8% smaller, the search unchanged |
| enumerate $x_1$ natively, solver decides the single-unknown quadratic in $x_2$ | per sub-instance 443/128, 742/256, 1027/512 conflicts per candidate at 14, 16, 18 bits; UNSAT totals 1.0 to 1.9x baseline; wall time 4 to 7x lower | no propagation gain; faster only because each formula is tiny and SAT targets exit early |
| membership as a square-root witness $y^2 = x^3 + ax + b$ | 2 to 5x more conflicts than default; the flat table stays 4 to 10x better | a free $L$-bit witness per point costs what the eager reductions cost |
| 2-adic locality: cubes on the low bits of both unknowns, and low-bits-first numbering | within noise of high-bit cubes and native order; 0 of 96 low-bit cubes refuted in under 50 conflicts at every size | the solver does not use the structure modulo $2^k$ |

The cheaply refuted high-bit cubes (12 to 18 of 96) are the ones the $x_1 \le x_2$ constraint
rules out, not arithmetic. The conclusion of the main write-up stands after both rounds: the
measured work tracks $2^{m\ell}$ on every formulation, and what can be bought is a constant.

## Decomposing into m = 4 .. 9 points

Larger $m$ shrinks the factor base ($\ell \approx L/m$) but needs a cheaper decomposition:
index calculus beats rho only if one decomposition costs less than $p^{1/2 - 1/m}$, that is
$e < 1/2 - 1/m$ if the work is $2^{e m \ell}$. Generic meet-in-the-middle already sits at $e = 1/2$,
so only an encoding that uses the algebra could get there. Three encodings were tried, each checked
against brute force (`tests/test_multim.py`, `test_lookup.py`, `test_cpsat_multi.py`):

- **Witness tree** (`pdpsat/multim.py`): the $m$ leaves of a balanced or left-deep tree, an $L$-bit
  witness $T$ per internal node with $S_3(u, v, T) = 0$, factor-base table, strict order. $m - 2$ witnesses.
- **Witness-free lookup** (`pdpsat/lookup.py`): each leaf selects a signed factor-base point
  through a constant multiplexer, and the points are summed by the complete projective addition
  formulas of Renes, Costello and Batina in a balanced tree; root check $X = x_R Z$.
- **CP-SAT** (`pdpsat/cpsat_multi.py`): the witness tree in OR-Tools with the factor base as domain.

**The index-calculus diagonal stops at $m = 5$.** With $\ell$ chosen for about one expected
decomposition, CaDiCaL on the witness tree solves $m = 4$ at 12 bits (6/6 UNSAT, 275k conflicts,
4.2 times $2^{m\ell}$) and times out at 1200 s on every target at $m = 4$, 16 bits and $m = 5$,
13 bits. CP-SAT times out at 900 s on every target at $m = 4$, 16 bits (347k to 577k conflicts
reached) and $m = 5$, 20 bits; its finished runs at smaller sizes all close in presolve because
fewer than $m$ factor-base abscissas exist. The diagonal sizes for $m = 6 .. 9$ were not run.

**The work tracks the field, not the candidates.** At $m = 4$, $\ell = 4$ (about 560 leaf
combinations at every size), conflicts per $2^{m\ell}$ go 0.07, 1.04, 4.2 and about 10 at 8, 10,
12 and 14 bits, with 16 bits timing out; at fixed $p$ (10 bits) the fitted UNSAT exponent is 1.6.
The solver searches the witness and carry space.

**At fixed $p$ and factor base, more points never help** (`pdpsat/msweep.py`, `results/msweep.jsonl`).
Holding $p$ and $\ell = 5$ fixed and raising $m$ from 4 to 9 adds one witness per step. The exact
number of signed solutions $S$ for every $(m, \text{target})$ comes from a dynamic program over the
discrete logs of the factor-base points (exact against brute force), which gives the expected
number of random trials for a blind sampler, $\binom{|FB|}{m} 2^m / S \approx N$, independent of $m$.
Four targets per cell, 300 s limit; geometric means over finished runs only, so the cells with
timeouts flatter the solver:

| bits | m | tree: solved, conflicts | lookup: solved, conflicts | random trials | tree conflicts / trial |
|---|---|---|---|---|---|
| 10 | 4 | 4/4, 87k | 4/4, 165k | 836 | 100 |
| 10 | 5 | 4/4, 106k | 4/4, 649k | 896 | 120 |
| 10 | 6 | 4/4, 193k | 2/4, 639k | 899 | 210 |
| 10 | 7 | 3/4, 177k | 3/4, 786k | 869 | 200 |
| 10 | 8 | 2/4, 379k | 2/4, 865k | 871 | 430 |
| 10 | 9 | 2/4, 238k | 1/4, 891k | 880 | 270 |
| 12 | 4 | 3/4, 315k | 4/4, 343k | 2,544 | 120 |
| 12 | 5 | 1/4, 133k | 1/4, 855k | 2,586 | 52 |
| 12 | 6 | 1/4, 142k | 1/4, 832k | 2,532 | 56 |
| 12 | 7 | 0/4 | 0/4 | 2,486 | - |

The number of solutions grows by a factor of about 300 from $m = 4$ to $m = 9$, yet the solver's
work rises and its success rate falls. A blind sampler needs about $N$ trials at every $m$; the
solver spends 50 to 430 conflicts per such trial and stops finishing at $m = 7$ on a 12-bit field.
Removing the witnesses (lookup) does not help: it costs 2 to 6 times more than the witness tree,
because the solver then branches on the intermediate wires of the point additions instead.

**Verdict for $m \ge 4$.** No measured encoding comes near $e < 1/2 - 1/m$; none beats random
sampling at equal work on the sizes it can finish. Each extra point adds an $L$-bit unknown
that CDCL treats as search space, so the cost grows with both $m$ and $L$, which is the opposite of
what larger $m$ needs. What would have to change is the representation: the leaves alone would have
to carry the search, with the group law checked by something that propagates. Over prime fields
no Weil-descent-like structure is known to supply that, and these runs found none.

## Four attempts at the obstacle

The $m \ge 4$ results suggest why nothing works: with a factor base of small integers, the abscissa of
a sum is a pseudorandom function of the summands' bits, so a search that branches on leaf bits can
learn nothing from a partial assignment and is capped at meet-in-the-middle ($e = 1/2$, above the
rho threshold $1/2 - 1/m$). Four ideas aimed at that obstacle were built and measured, each checked
against brute force first; per-idea write-ups and tables are in `results/PROPAGATOR.md`,
`TWOLEVEL.md`, `EDWARDS.md` and `ALGFB.md`.

**A group-law propagator: leaves only, the curve checked natively** (`pdpsat/propagator.py`).
The CNF holds only each leaf's factor-base index, a sign and the ordering; the group law is checked
by a Python propagator attached to CaDiCaL 1.9.5 through IPASIR-UP (PySAT 1.9 `connect_propagator`,
about $10^9$ callbacks without fault). Two propagators: *enum* forces or refutes the last leaf once
the others are set, and *mitm* looks the last $k$ leaves up in a table of signed $k$-subset sums.
1,419 runs, none timed out.

| instance | CNF witness tree | enum | mitm |
|---|---|---|---|
| m = 4, 12 bits | 275k conflicts | 70 | 13 |
| m = 4, 16 bits; m = 5, 13 bits | no target solved in 1200 s | 904; 210 | 40; 26 |
| exhaustive, 32 bits, m = 4 / 5 / 6 | - | 1.3M / 4.0M / 0.94M | 12k / 81k / 75k |

Removing the witnesses and carries gains three to four orders of magnitude, and the cap holds:
conflicts equal 0.5 to 1.1 times the number of partial assignments, so clause learning removes none,
and the *mitm* time exponent is 0.53 to 0.72 against the thresholds 0.25 to 0.33. Residues of the
partial sums modulo small numbers and interval bounds look uniform (chi-square $|z| \le 1.5$), so no
sound early cut exists short of the lookup table. The best version is generic meet-in-the-middle with
CaDiCaL as its loop, and plain Python does the same lookups 3 to 7 times faster.

**Bounded witnesses and a large-prime variation** (`pdpsat/twolevel.py`, `MultiOptions.witness_bits`).
Capping every internal witness at $w$ bits makes each run cheap (0.2 to 5 s) but the probability $P$
that a target decomposes collapses: at 14 and 16 bits no $w \le L/2$ gave $P > 0.18$, most gave 0.
Conflicts per relation (mean conflicts / $P$ over 50 targets) were no better than unbounded within
the noise of four targets (best: 20k against 54k at $m = 3$, 12 bits, $\ell = 6$, $w = 8$), and every
cell lost to random sampling (2.4k to 68k trials per relation). Leaving one witness unbounded raises
$P$ (0.02 to 0.54 at $m = 4$, 12 bits, $w = 7$), but such relations are already complete, and genuine
partial relations would need about $\sqrt{p\,|FB|}$ collisions, more than rho. Not run: $m = 4$ at
14 and 16 bits beyond one cell, and SAT runs with a large witness.

**Torsion symmetry on Edwards curves** (`pdpsat/edwards.py`). On complete Edwards curves with group
$\mathbb{Z}/4N$, $S_3$ in the $y$ coordinate is
$d y_1^2y_2^2y_3^2 - d(y_1^2y_2^2 + y_1^2y_3^2 + y_2^2y_3^2) + (y_1^2 + y_2^2 + y_3^2) + 2(d-1)y_1y_2y_3 - 1$,
linear in the invariants $w_i = y_i^2$, $z = y_1y_2y_3$ (5 monomials against 13). Decompositions modulo
the 2-torsion point still give relations after multiplying by the cofactor. Over 14 to 20 bits, with
equal factor bases on the same curves (272 jobs, 4 timeouts), UNSAT costs 0.8 to 1.2 $n^2$ conflicts for
the Weierstrass baseline, the $y$ form and the $w = y^2$ form alike; the $w$ form gets twice the relations
per conflict (0.84 against 1.70 $n^2$ pooled), because one call covers $R$ and $R + T_2$, and that factor
is bounded by $|\langle T_2 \rangle| = 2$. Keeping $z$ as a free witness is about 300 times worse. The
degree reduction that helps Gröbner-basis solvers does not reach CDCL.

**An algebraic factor base** (`pdpsat/algfb.py`). On prime-order curves over primes with
$2^\ell \mid p - 1$, the factor base $\{x \in H\}$ for the subgroup $H \subset \mathbb{F}_p^*$ of order
$2^\ell$ was compared with the interval factor base at equal size on the same curve (sizes within one
point), $m = 2$ and $m = 3$, 235 jobs, 4 timeouts. Membership was encoded as an explicit table of
$L$-bit values, as the same table with dyadic-prefix covering clauses, as $x^{2^\ell} = 1$ by a
squaring chain, as $x = g^j$ by square-and-multiply on an $\ell$-bit exponent, and as $x = g^j$ by a
constant multiplexer. Geometric-mean UNSAT conflicts relative to the interval baseline:

| m, bits | table | prefix cover | squaring chain | $g^j$ circuit | $g^j$ multiplexer |
|---|---|---|---|---|---|
| 2, 12 | 7x | 1.5x | 44x | 64x | 3x |
| 2, 14 | 11x | 1.7x | 66x | 111x | 7x |
| 2, 16 | 11x | 1.2x | timeout | not run | 18x |
| 3, 12 | 13x | 1.1x | 27x | 19x | 4x |
| 3, 14 / 16 | 13x / not run | 0.6x / 0.7x | not run | not run | not run |

Only the prefix cover ties the interval, within noise and with formulas five to six times larger,
and it is a table, not algebra. The two algebraic membership circuits are 19 to 111 times worse.
The structure of $H$ is multiplicative; the summation polynomial is additive in the
coordinates, and CDCL sees neither.

**Reading of the four.** Every attempt either moved a constant (the propagator by three to four
orders of magnitude, torsion symmetry by exactly 2) or made things worse (bounded witnesses,
algebraic factor bases). None changed the exponent, and the best of them is meet-in-the-middle in
disguise. The obstacle is not the encoding: no representation tried makes a partial choice of points
informative about their sum, and without that the decomposition is a generic search.

## The attack with the best decomposer

`pdpsat/attack.py` puts the group-law propagator inside the index-calculus loop
(`index_calculus(..., decomposer=...)`) and removes two avoidable costs. The meet-in-the-middle
table of signed $k$-subset sums depends only on the factor base, so it is built once and shared by
every target. The targets $R = aG + bQ$ come from an $r$-adding walk, one addition each instead of
two scalar multiplications (`walk=True`). Every curve addition is counted, including the table, the
walk and the propagator's own additions. Pollard rho is measured the same way, with an $r$-adding
walk that stores every point and no negation map on either side.

**On the original 14-bit instance** (same curve, walk and parameters, $\ell = 7$, $m = 2$), the full
attack recovers the same $k$ in 0.27 s with the propagator, against 488 s with the CNF encoding
(`results/index_calculus_propagator_14b.json`).

**Against rho, 14 to 22 bits** (`results/attack.jsonl`, `results/ATTACK.md`; best of 5 to 7
parameter choices per method, rho the mean of 5 runs, setup included):

| bits | rho additions | best index calculus, additions | ratio | time |
|---|---|---|---|---|
| 14 | 931 | 5,968 ($\ell = 5$, $m = 3$, $k = 2$) | 6.4 | under 0.1 s |
| 16 | 1,221 | 9,366 ($\ell = 6$, $m = 4$, $k = 2$) | 7.7 | under 0.1 s |
| 18 | 1,823 | 28,453 ($\ell = 7$, $m = 3$, $k = 2$) | 15.6 | under 0.1 s |
| 20 | 2,145 | 61,739 ($\ell = 7$, $m = 3$, $k = 2$, propagator) | 28.8 | 0.4 s |
| 22 | 3,984 | 149,155 ($\ell = 7$, $m = 3$, $k = 2$, propagator) | 37.4 | 1.2 s |

The SAT propagator and a plain Python meet-in-the-middle cost the same number of additions within
about 1.5x; the propagator is 4 to 8 times slower in wall time. $m = 2$ is 190 to 3,500 times rho.

**Why it cannot win.** A relation is a collision between the set $A$ of points $R_j$ minus a signed
$(m - k)$-prefix sum and the set $B$ of signed $k$-subset sums; each pair collides with probability
$1/N$ and about $F$ relations are needed, so $|A|\,|B| \ge F N$ and the work is at least
$2\sqrt{F N}$, above rho's $\sqrt{\pi N / 2}$ by about $\sqrt{F}$ for every $m$, $k$ and decomposer.
The measured attacks sit 4 to 6 times above that bound, and the ratio to rho grows with the field as
the bound says. Shrinking $F$ moves the bound toward rho, but the tables then come in coarse
combinatorial sizes that cannot be balanced (at 20 bits, $F = 8$ to 14 with $m = 4$ to 6 cost
59 to 930 times the expected rho walk). Generic index calculus is rho with extra steps; only a
decomposition that is cheaper than generic search could change that, and none was found.

## The gap to rho, for every decomposer

From here on every decomposer is judged by the gap between the full attack and Pollard rho on the
same curve (`pdpsat/rhogap.py`; the rule is in `CLAUDE.md`). Both sides are counted in curve
additions and in wall time; a SAT solver performs no curve additions, so for the CNF decomposers the
additions undercount the attack and the time gap is the honest one. Rho is the mean of 5 runs; a
timeout (900 s) gives a lower bound. Full table: `results/RHOGAP.md`.

| decomposer | 12 bits | 14 bits | 16 bits | 18 bits | 20 bits | 22 bits | 24 bits |
|---|---|---|---|---|---|---|---|
| CNF, m = 2 (time) | 25,880 | 50,931 | 206,575 | - | - | - | - |
| CNF, direct $S_4$, m = 3 (time) | 486,636 | > 1,070,541 | > 813,381 | - | - | - | - |
| propagator, enumeration, m = 3 (time) | - | 440 | 1,071 | 2,387 | 4,905 | 10,094 | - |
| propagator, shared MITM, m = 3 (time) | - | 57 | 63 | 56 | 153 | 202 | 316 |
| propagator, shared MITM, m = 3 (additions) | - | 6.8 | 8.9 | 16.7 | 28.8 | 37.4 | 49.5 |
| Python MITM, m = 3 (time) | - | 7 | 13 | 16 | 27 | 30 | 41 |
| Python MITM, m = 3 (additions) | - | 6.4 | 8.1 | 15.6 | 33.0 | 45.7 | 58.4 |

No decomposer gets below 1 at any size, and every gap grows with the field. The best, the shared
meet-in-the-middle table, grows roughly like $\sqrt{F}$, as the bound $2\sqrt{F N}$ predicts; the
SAT propagator costs about the same additions as plain Python and 3.5 to 8 times its wall time.

## Attack v2: closing part of the gap

Four inefficiencies in the shared-table attack were removed, and the yardstick was made stronger at
the same time (`pdpsat/attack.py`, `pdpsat/tune.py`, `pdpsat/rhogap.py`):

- **Table at 2 additions per pair.** Only the sums whose first sign is $+$ are computed, incrementally;
  the other half are free negations (8 additions per pair before).
- **Unordered suffix matching.** A table hit counts whenever the suffix is disjoint from the prefix,
  not only when its indices lie above the prefix, so every split of a decomposition is found: about
  $\binom{m}{k}$ times more hits per attempt. A one-point prefix costs one addition, not two.
- **Early stop.** The system is solved from $F/2$ relations on, at intervals growing with $F$,
  and collection stops once $k$ is determined.
- **Parameters chosen elsewhere.** A cost model ranks $(\ell, m, k)$ with the real factor-base sizes;
  the best four are run on two other curves and the winner is used on the evaluation curve, so no
  gap below is a best-of-sweep on its own instance. Each tuned cell is the mean of 3 targets.
- **Stronger rho.** The baseline is now the better of plain rho and rho with the negation map, 20
  runs each per field size (`results/rho_baseline.json`); all gaps, old and new, are recomputed
  against it. Rho's fixed setup (about 720 additions for 20 step points) is included and dominates
  below 20 bits.

Gap to rho (attack / rho, curve additions; wall time in brackets; `results/RHOGAP.md`):

| bits | rho | v1 Python MITM | v2 Python MITM ($\ell$, $m$, $k$) | v2 SAT propagator |
|---|---|---|---|---|
| 14 | 933 | 6.4 | 2.7 [3] (5, 3, 2) | 3.9 [32] |
| 16 | 1,140 | 8.6 | 6.5 [12] (5, 4, 3) | 7.6 [30] |
| 18 | 1,612 | 17.7 | 5.4 [6] (5, 4, 3) | 6.7 [52] |
| 20 | 2,003 | 35.3 | 14.9 [18] (7, 3, 2) | 10.8 [95] |
| 22 | 3,263 | 55.8 | 10.4 [25] (6, 4, 3) | 12.5 [143] |
| 24 | 4,673 | 73.7 | 22.9 [103] (9, 3, 2) | 42.3 [344] |
| 26 | 7,614 | - | 32.9 [117] (7, 4, 3) | - |
| 28 | 12,482 | - | 47.8 [208] (10, 3, 2) | - |
| 30 | 22,629 | - | 95.6 [119] (6, 6, 4) | - |

v2 needs 1.3 to 5.4 times fewer additions than v1 at equal size, and the best tuned choices move to
$m = 4$ with a three-point table. The gap still grows with the field (2.7 at 14 bits, 96 at 30 bits),
as $2\sqrt{F N}$ predicts, so no amount of tuning of this family reaches 1. The SAT propagator
keeps the ordered matching, needs somewhat more additions, and is 2.5 to 11 times slower than Python in wall time.

## Speedup over the index-calculus baseline

The current yardstick (`pdpsat/icgap.py`, rule in `CLAUDE.md`) is index calculus as usually stated:
the interval factor base, exhaustive decomposition (every sorted, signed $(m-1)$-subset, the last
point looked up by abscissa), a fresh $aG + bQ$ per target and $|F| + 9$ relations. Each attack is
compared with it on the same curve, at the same $(\ell, m)$ and tuned against tuned (the baseline's
own best $(\ell, m)$, chosen by a cost model and runs on two other curves, as for the attack).
Speedup = baseline cost / attack cost. Baseline cells modelled above $3 \times 10^7$ additions were not
run (tuned baseline from 26 bits on). Full table: `results/ICGAP.md`.

Tuned attack against tuned baseline (additions; wall time in brackets):

| bits | baseline ($\ell$, $m$): additions | v1 Python MITM | v2 Python MITM | v2 SAT propagator |
|---|---|---|---|---|
| 14 | (8, 2): 19,610 | 3.3 [5.1] | 7.9 [7.3] | 5.4 [0.7] |
| 16 | (9, 2): 42,045 | 4.3 [6.9] | 5.7 [5.0] | 4.8 [2.0] |
| 18 | (10, 2): 208,069 | 7.3 [13] | 23.8 [27] | 19.3 [3.1] |
| 20 | (11, 2): 858,430 | 12.1 [34] | 28.8 [32] | 39.8 [6.1] |
| 22 | (11, 2): 3,385,086 | 18.6 [39] | 99.9 [52] | 82.7 [9.1] |
| 24 | (12, 2): 9,451,627 | 27.5 [50] | 88.3 [17] | 47.8 [5.2] |

At the same $(\ell, m)$ the v2 decomposer is 24 to 161 times cheaper in additions than exhaustive
decomposition (14 to 20 bits). The tuned speedup grows with the field, though not at every step, because the baseline's
decomposition costs about $F^{m-1}$ per target and the shared table cuts that to about $F^{m-1-k}$.
The CNF decomposers are 1,500 to 30,000 times slower than the baseline in wall time (their additions
look favourable only because a SAT solver performs none), and the enumeration propagator costs 0.6 to
1.1 times the baseline's additions while running 4 to 8 times slower.

## The Petit-Kosters-Messeng route with Groebner bases

The one published line toward a subexponential decomposition over prime fields (Petit, Kosters,
Messeng, PKC 2016) takes the factor base $V = \{x : x^{2^n} = 1\}$, a subgroup of $\mathbb{F}_p^*$
($p \equiv 1 \bmod 2^n$), and writes membership as a tower of squarings $t_{j+1} = t_j^2$,
$t_{n-1}^2 = 1$. The decomposition becomes a system of many low-degree equations, the prime-field
analogue of Weil descent, and is subexponential only if the Groebner solving degree stays small
enough as $n$ grows. SAT on the same tower was already 19 to 111 times worse than the interval
factor base (`algfb.py`, "c-power"), so this round measures the Groebner side directly
(`pdpsat/pkm.py`, msolve 0.6.5 F4, planted decompositions, $p \approx 2^{m n + 2}$, 600 s limit;
`results/PKM.md`). Control: the interval factor base in bits ($x = \sum 2^j b_j$, $b_j^2 = b_j$).

| m | n | p bits | tower: F4 max degree, time | bits: F4 max degree, time |
|---|---|---|---|---|
| 2 | 5 | 12 | 4, 0.02 s | 6, 0.18 s |
| 2 | 7 | 16 | 5, 0.54 s | 7, 118 s |
| 2 | 9 | 20 | 5, 45 s | timeout (degree $\ge 8$) |
| 2 | 10 | 22 | timeout (degree $\ge 6$) | - |
| 3 | 3 | 11 | 12, 0.04 s | 12, 0.68 s |
| 3 | 4 | 14 | 12, 14.6 s | 13, 173 s |
| 3 | 6 | 20 | timeout (degree $\ge 12$) | - |

msolve crashed (segmentation fault) on every instance tried at $m = 2$, $n = 8$ and $m = 3$, $n = 5$;
those cells are missing, not results.

The tower beats the bit encoding, and its F4 degree barely moves (4 to 6 for $m = 2$, 12 for
$m = 3$), but the matrices still widen by about $2^{1.1}$ per step of $n$ (about $\sqrt{p}$ for
$m = 2$) and the time grows by about $2^{1.6}$ per bit of $p$ for $m = 2$ and $2^{2.8}$ for $m = 3$:
the $2^n$ roots of the tower reappear as standard monomials, so the Groebner basis enumerates them.
**Speedup over the index-calculus baseline** (exhaustive decomposition of the same target over the
same factor base, `results/pkm_vs_baseline.json`): $10^{-3}$ at 6 bits falling to
$2 \times 10^{-6}$ at 20 bits for $m = 2$, and $5 \times 10^{-4}$ falling to $3 \times 10^{-7}$ at
14 bits for $m = 3$. (Groebner returns every decomposition and the baseline stops at the first; the
gap is far larger than that difference.) The route gives no sign of subexponential behaviour at
these sizes; consistent with the literature's later findings on first-fall-degree heuristics, a
bounded degree does not bound the cost here.

## Searching for a structure that makes partial choices informative

Every decomposer above is generic search because a partial choice of points says nothing about
whether the rest can be completed. After choosing points, the residual target $R'$ is known exactly;
a partial choice is informative only if some cheap function $f(R')$ predicts
$D_j(R') = [R'$ is a sum of $j$ factor-base points$]$ better than its base rate. This round searched
for such an $f$ (`pdpsat/informative*.py`, `fourier.py`, `learn.py`; `results/INFORMATIVE.md`).

**Protocol.** Exact $D_2$ and $D_3$ labels for every class $\{R, -R\}$ of two 18-bit prime-order
curves (densities 0.43 to 0.49 for $D_2$); mutual information of each feature against 200 label
permutations, Bonferroni over all tests, and a feature counts only if it is significant on both
curves, computed independently. Positive controls (one enumeration step) score $z \approx 258$ to
$605$; the learners recover $D_1$ ($x < 2^\ell$) at AUC 0.998 to 0.9996.

| search | what was tried | outcome |
|---|---|---|
| single features (200 tests, threshold $z > 3.89$) | residues and bits of $x$, $y$; quadratic, cubic, quartic characters; $x(kR)$; rational approximation and continued fractions of $x/p$; discriminants of $S_3$; images under rational 7-, 11-, 13-isogenies (Velu/Kohel); $p$-adic (Smart-map) lifts; twist and Frobenius-trace multiples; lattice small-root detectors (linearisation, Howgrave-Graham, rational reconstruction) | none significant on both curves; largest $z$ on curve A 2.75 |
| learners on bits | logistic regression with all pairwise products of the bits of $x, y$; a 256-unit network on bits of $x, y, x(2R)$, Legendre symbols and residues | AUC 0.498 to 0.501 on the held-out curve |
| Fourier, field characters | every additive character $e(ax/p)$ and multiplicative character of $\mathbb{F}_p^*$ | flat: at the permutation null |
| Fourier, group characters | every character of $E(\mathbb{F}_p) \cong \mathbb{Z}/N$ | peaks, but exactly those of the sumset of a random factor base of the same size ($z = -0.7$, $-0.1$); evaluating them needs discrete logarithms |

Three size-type features of $x$ were significant on curve B only. Across 16 curves no decile of $x$
passed correction; the one candidate (higher $D_2$ density for $x < p/10$, pooled $z = 2.9$) was then
tested as a pre-registered hypothesis on 32 fresh curves and failed ($z = 1.31$, $p \approx 0.1$).
The lattice detectors cannot work in principle: for every $x_R$ the box of $(e_1, e_2)$ holds about
$2^{10.5}$ roots of $S_3$ modulo $p$, so the genuine root is not distinguished.

**Reading.** The information about decomposability exists, but only in discrete-logarithm
coordinates, where the decomposable set is a sumset; in every coordinate where a point is cheap it
looks random to every function class tried. The one cheap structure that makes partial choices
exactly informative is a homomorphism to a small quotient group ($\varphi(\sum P_i) = \sum \varphi(P_i)$,
the Pohlig-Hellman lever); a prime-order group has none, and on a curve with cofactor $h$ it prunes by
at most $h$. Correlations with field characters are bilinear character sums over curve points from
short intervals, which the literature bounds (Shparlinski and others), consistent with the flat
spectra. No structure was found, so there is no new decomposer and no speedup over the
index-calculus baseline to report from this round.

## Riemann-Roch decomposition and other towers

Two further attempts at an informative partial choice (rule and barriers: `THEORY.md`).

**Decomposition by curves through the points** (`pdpsat/rr.py`, registered as `rr-mk`). By Abel's
theorem $-R, P_1, \dots, P_m$ sum to $O$ exactly when they are the zeros of one function in
$L((m+1)O)$. After a partial choice, the functions vanishing at the chosen points form a linear
space $W$ (linear algebra, no enumeration), and the remaining points are its residual zeros. The
decomposer matches brute force at 10 to 14 bits for $m = 2$ to 5. Against the index-calculus baseline
at the same harness settings (3 targets per cell; additions with field operations converted at
inversion = 10 multiplications, then wall time):

| bits | $m = 2$ | $m = 3$ | $m = 4$ | tuned against tuned |
|---|---|---|---|---|
| 14 | 0.67, 0.41 | 0.92, 0.47 | - | 0.68, 0.59 |
| 16 | 0.64, 0.54 | 1.00, 0.57 | 0.85, 0.45 | 0.68, 0.85 |
| 18 | 0.61, 0.53 | 1.04, 0.73 | 0.75, 0.37 | 0.62, 0.66 |
| 20 | 0.59, 0.57 | 1.03, 0.68 | - | 0.59, 0.67 |

No speedup. The space $W$ depends on the partial choice only through the residual target $R'$, and
its residual zeros are exactly the decompositions of $R'$; with two points left, the condition is
Semaev's $S_3$ in $(e_1, e_2)$ coordinates. A lattice attempt at the remaining small-values problem
found a valid completion in 0 of 263 planted cases at 14 to 20 bits: about $2^{3\ell+1}/p$ relaxed
solutions (1.5 to 41) share the search box. It works only on 52 to 72-bit curves with factor bases
so small that decompositions almost never exist (8 to 20 of 20 found as the ratio falls from 1.4 to
0.08).

**Other towers for the Petit-Kosters-Messeng factor base** (`pdpsat/pkm2.py`, msolve F4, planted
decompositions; `results/pkm2.jsonl`): cube ($\mu_{3^n}$), Chebyshev ($T_{2^n}(x) = 1$, usable for
$p \equiv -1 \bmod 2^n$) and mixed ($\mu_{2^a 3^b}$) towers behave like the 2-power tower. The degree
stays at 4 to 7 for $m = 2$ (12 for $m = 3$), but the time tracks the factor-base size: cube tower
$|V| = 81, 243, 729$ in 0.09, 1.7, 48 s; mixed tower $|V| = 216, 432, 1296$ in 2.1, 13.6, 537 s;
roughly $|V|^{2.7}$ to $|V|^{3.3}$, against about $|V|$ for exhaustive decomposition. msolve 0.6.5 crashes on
every instance near 18-bit primes, which caps the 2-power and Chebyshev series.

**Semaev's split system** (`pdpsat/semaev_chain.py`, `results/semaev_chain.jsonl`). Semaev (2015)
replaced $S_{m+1}$ by a chain of $S_3$ equations with $m - 2$ auxiliary unknowns and conjectured a low
degree of regularity under Groebner bases, which would make the decomposition subexponential. With
the factor base cut out by the mixed tower ($|V| \approx p^{1/m}$) and msolve's F4: for $m = 3$ the
degree rises with the factor base (6, 7, at least 8 at $|V| = 6, 12, 36$) and the time goes from
0.04 s to 1.5 s to a 600 s timeout, no better than the direct $S_4$ system on the same towers (1.0 s,
then a timeout); $m = 4$ took 1.6 s at $|V| = 6$ and crashed msolve at $|V| = 12$. The measured degree
grows, as the later critiques of the first-fall-degree heuristic found.

## Integer conditions and additive energy: closing the last loophole

`THEORY.md` §5 explains the flat spectra by the equidistribution of *low-degree* coordinate
conditions, and §6b explains why that does not stop index calculus in $\mathbb{F}_p^*$: there the
factor base is an *integer* condition on a lift (smoothness), invisible modulo $p$. The last
loophole was therefore a factor base cut out by an integer, non-algebraic condition on $x(R')$.
This round tests it, and measures the §4 barrier directly (`pdpsat/informative_integer.py`,
`pdpsat/energy.py`; `results/INFORMATIVE.md`, `results/energy.json`, `results/smooth_check.json`).

**Battery 3** (25 features, same harness: two 18-bit curves, mutual information against 200 label
permutations, Bonferroni over all 250 tests now in the file, threshold $z > 3.94$, replication on
the held-out curve required): smoothness of $x$, $x + 1$, $p - x$ and $y$ as integers ($B = 64$, 256,
1024, and the largest prime factor), number of prime factors with and without multiplicity,
primality, smallest prime factor, representability by $a^2 + b^2$ and $a^2 + ab + b^2$ over
$\mathbb{Z}$, and 2-adic valuations of $x + 1$ and $p - x$. Nothing replicates. The largest score
on curve A is 3.09 ($x = a^2 + b^2$, $D_2$; held-out $-0.66$). The one held-out-only hit, "$x$ is
1024-smooth" at $z = 5.02$ on curve B, is the same curve that produced the earlier size-of-$x$
artefacts, and smoothness correlates with size; on eight fresh curves it gives a pooled
$z = -0.43$. The positive control fires at $z = 258$ and 288 as before.

**Additive energy.** For $A = \pm\mathcal F$ in $E(\mathbb{F}_p) \cong \mathbb{Z}/N$,
$E(A) = \#\{(a, b, c, d) \in A^4 : a + b = c + d\}$, computed from the discrete logarithms, for three
factor bases of equal size on the same curve, against 40 random symmetric sets of that size and an
arithmetic progression of that size as the positive control (six 18-bit curves, $|A| = 444$ to 824):

| factor base | $E(A)$ / mean $E$(random), range over curves | $z$ range | progression / random |
|---|---|---|---|
| interval $x < 2^9$ | 0.9956 to 1.0023 | $-1.23$ to $+0.52$ | 73 to 83 |
| subgroup of $\mathbb{F}_p^*$ (4 curves had a divisor of the right size) | 0.9973 to 1.0038 | $-0.96$ to $+0.70$ | 18 to 87 |
| $x$ a $B$-smooth integer, $B$ chosen for equal size | 0.9956 to 1.0010 | $-1.32$ to $+0.32$ | 73 to 83 |

Every cheap factor base has the additive energy of a random set of its size, to within 0.4%,
while a set with the structure an attacker would need (the progression, which cannot be built
without discrete logarithms) has 18 to 87 times more. This is the content of §4 measured whole
rather than through one Fourier coefficient. No structure was found, so there is no new decomposer
and no speedup over the index-calculus baseline to report from this round.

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
- `pdpsat/incremental.py`, `parallel.py`, `automorphism.py`, `variants.py`, `cpsat.py`, `batch.py`,
  `collect.py`, `primefield.py`, `primefield_extra.py`: the follow-up experiments above.
- `pdpsat/multim.py`, `lookup.py`, `cpsat_multi.py`, `msweep.py`: the $m \ge 4$ encodings, grids and exact solution counts.
- `pdpsat/propagator.py`, `twolevel.py`, `edwards.py`, `algfb.py`: the four attempts at the obstacle.
- `pdpsat/attack.py`: the full attack with shared-table decomposers, counted against Pollard rho.
- `pdpsat/rhogap.py`: the gap to rho for every registered decomposer; `LANE_RULES.md` (formerly `CLAUDE.md`): the rule that every experiment reports it.
- `pdpsat/tune.py`: cost-model parameter choice on separate tuning curves.
- `pdpsat/icgap.py`: speedup over the index-calculus baseline, the current yardstick.
- `pdpsat/pkm.py`, `pkm2.py`: Groebner (msolve) degree and cost of Petit-Kosters-Messeng tower systems.
- `pdpsat/rr.py`: decomposition through the Riemann-Roch space $L((m+1)O)$.
- `pdpsat/semaev_chain.py`: Semaev's split summation system under F4.
- `THEORY.md`: the barriers behind the negative results, and what a breakthrough would need.
- `pdpsat/informative.py` (+ `informative_features.py`, `informative_isogeny.py`, `informative_lattice.py`, `informative_integer.py`), `fourier.py`, `fourier_null.py`, `learn.py`, `energy.py`: the search for an informative structure, and the additive energy of cheap factor bases.
- `results/`: raw per-job JSON lines, the rendered report, the index-calculus run.

## References

- I. Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*,
  IACR ePrint [2004/031](https://eprint.iacr.org/2004/031). The polynomials $S_m$ and the
  decomposition idea.
- P. Gaudry, *Index calculus for abelian varieties of small dimension and the elliptic curve
  discrete logarithm problem*, J. Symbolic Computation 44(12), 2009,
  [doi:10.1016/j.jsc.2008.08.005](https://doi.org/10.1016/j.jsc.2008.08.005) (ePrint
  [2004/073](https://eprint.iacr.org/2004/073)). The subfield factor base and the
  $\tilde O(q^{2 - 2/n})$ attack over $\mathbf{F}_{q^n}$.
- C. Diem, *On the discrete logarithm problem in elliptic curves*, Compositio Math. 147 (2011),
  [doi:10.1112/S0010437X10005075](https://doi.org/10.1112/S0010437X10005075).
- C. Petit, M. Kosters, A. Messeng, *Algebraic approaches for the elliptic curve discrete
  logarithm problem over prime fields*, PKC 2016, LNCS 9615,
  [doi:10.1007/978-3-662-49387-8_1](https://doi.org/10.1007/978-3-662-49387-8_1). The
  Gröbner-basis counterpart of this experiment: summation polynomials with a small factor base
  over a prime field, "only practical for small parameters".
- I. Semaev, *New algorithm for the discrete logarithm problem on elliptic curves*, IACR ePrint
  [2015/310](https://eprint.iacr.org/2015/310); and M.-D. Huang, M. Kosters, S. L. Yeo, *Last
  fall degree, HFE, and Weil descent attacks on ECDLP*, CRYPTO 2015, ePrint
  [2015/573](https://eprint.iacr.org/2015/573), which gives computational evidence against the
  first-fall-degree assumption that the former's analysis rests on.
- J.-C. Faugère, L. Perret, C. Petit, G. Renault, *Improving the complexity of index calculus
  algorithms in elliptic curves over binary fields*, EUROCRYPT 2012,
  [doi:10.1007/978-3-642-29011-4_4](https://doi.org/10.1007/978-3-642-29011-4_4). Symmetric
  functions of the $x_i$, which this encoder uses in both $S_3$ and $S_4$.
- S. D. Galbraith, S. W. Gebregiyorgis, *Summation polynomial algorithms for elliptic curves in
  characteristic two*, INDOCRYPT 2014, ePrint [2014/806](https://eprint.iacr.org/2014/806). An
  experimental comparison of SAT solvers and Gröbner bases on the binary-field systems; Pollard
  rho remains much faster.
- M. Trimoska, S. Ionica, G. Dequen, *A SAT-based approach for index calculus on binary elliptic
  curves*, AFRICACRYPT 2020, [doi:10.1007/978-3-030-51938-4_11](https://doi.org/10.1007/978-3-030-51938-4_11)
  (ePrint [2019/313](https://eprint.iacr.org/2019/313)). The WDSat solver with XOR reasoning and
  symmetry breaking for the Weil-descent systems: the binary-field setting in which SAT genuinely
  helps, and the contrast case for the prime-field result here.
- S. D. Galbraith, P. Gaudry, *Recent progress on the elliptic curve discrete logarithm problem*,
  Designs, Codes and Cryptography 78(1), 2016,
  [doi:10.1007/s10623-015-0146-7](https://doi.org/10.1007/s10623-015-0146-7).

We found no published work that applies SAT solvers to point decomposition over *prime* fields
(the published SAT work is for binary fields, and the prime-field work uses Gröbner bases), so
the measurements above are, as far as we know, the first such baseline. The search was limited
to the web, not DBLP or Google Scholar; a thesis or a recent preprint could have been missed.
