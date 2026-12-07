# Dickson-trace quartic search: a conditional three-parameter oracle

This is a proposed **coordinate-input experiment**, not a decomposition oracle or
an ECDLP speed claim. The previous E40 m = 4 study
(`../m61_p25_ic_20261129/REPORT.md`, especially §§3–4, M4) already observes
that checking whether a *given* quartic divides a sparse base polynomial is
cheap. This note makes the missing search explicit without materializing its
pair spectrum. The December 3 explicit-invariant result
(`../pplus_s5_invariant_norm_20261203/REPORT.md`) rules out an explicit
`Theta(B²)` swap-invariant state; it does not analyze this three-parameter
system. Semaev (ePrint 2004/031) and Petit–Kosters–Messeng (PKC 2016,
§3.3) motivate the summation-polynomial and root-base setting but supply no
bound for solving the system below. The research-KB MCP tools and the local
`scripts/research-kb` wrapper were unavailable in this runtime; these
repository records and primary papers are the source review, with no novelty
claim.

## Exact reduction on the selected curve

Work over `F_p`, `p = 2^61-1`, on `E: y²=f(x)=x³+αx+β`, with
`α=-3, β=40`. Because `p+1=2^61`, the norm-one torus in `F_{p²}`
contains primitive elements of order `4B` for `B=2^t`, `t<=59`. Their
traces form exactly the `B` distinct roots in `F_p` of the Dickson
polynomial `D_B(x)`, defined by `D_1=x` and
`D_{2n}=D_n²-2`. Retain the roots with square `f(x)`, taking both signs
as factor-base points. At `B≈p^(1/5)`, this gives about `B/2` x-columns
and about `B` signed points. Constructing the roots and square tests costs
`O(B polylog p)` field operations once per curve.

Let the **coordinate input** be `R=(r,s)`, with `s²=f(r)` and with `r`
outside the base roots for the simple contract below. A section of
`L(5O)` through `-R` has, after scaling its `xy` coefficient to one,

```
F(x,y) = A(x) + y(x+v),
A(x) = a x² + b x + c,
c = s(r+v) - a r² - b r.
```

The scaling is valid for four distinct nonzero base points and `-R`:
a section with zero `xy` coefficient lies in `L(4O)` and cannot have
five zeros counted with multiplicity. Put `H=A²-f(x)(x+v)²`. It has
`H(r)=0` and leading coefficient `-1`, so

```
Q(x) = -H(x)/(x-r) = x⁴+q3 x³+q2 x²+q1 x+q0,
q3 = r + 2v - a²,
q2 = r q3 + v² + α - 2ab,
q1 = r q2 + 2αv + β - b² - 2ac,
q0 = r q1 + αv² + 2βv - 2bc.
```

The candidate system is the **four coefficient equations**

```
             D_B(x) mod Q_{R,a,b,v}(x) = 0                         (1)
```

in **three unknowns** `a,b,v`. Evaluate its circuit by starting with
`U_0=x mod Q` and repeating `U_{j+1}=U_j²-2 mod Q` for `t` levels.
This takes `O(log B)` operations in the *symbolic quartic quotient*;
it is not an `O(log B)` ordinary-field solver. Each coefficient of
`Q` has degree at most two in the unknowns. Expansion of the four
equations has degree `O(B)` and permits `O(B³)` parameter monomials.

If (1) has an `F_p` solution, `Q` divides the squarefree polynomial
`D_B`, so its four distinct roots are base x-columns. Since `r` is not
a base root, `x_i+v` cannot vanish at any root: a common zero of
`A` and `x+v` would give a double root of `Q`. Thus
`P_i=(x_i,-A(x_i)/(x_i+v))` are four rational curve points with
distinct base columns. The divisor of `F` is
`P_1+P_2+P_3+P_4+(-R)`, hence their group sum is `R`.
Conversely, every such four-point decomposition determines the unique
section and an `F_p` solution of (1). An implementation must independently
replay all point equations and the sum. Targets with `r` in the base
require a separate multiplicity/denominator branch or may be refused and
handled by direct base lookup; this note does not count them as proved by
the simple contract.

## Small discriminating controls

On the public toy `p=8191`, the same `α=-3, β=40`, and `B=8`, the eight
roots of `D_8` contain five rational x-columns. The four points

```
(1294,6577), (1594,284), (2037,7148), (6897,4981)
```

sum to `R=(5653,7768)`, whose x-coordinate is not a root of `D_8`.
The normalized section has `(a,b,c,v)=(1557,1926,6294,7501)`.
Its quartic is

```
Q=x⁴-3631x³-130x²+883x+3223   (coefficients modulo 8191),
```

and repeated Dickson squaring gives `D_8 mod Q=0`. The standalone Rust
control [`quartic/control.rs`](quartic/control.rs) exhaustively checks all
`5 choose 4` column selections and 16 sign choices, finding 80 distinct
target points. `(0,2791)` and its negative are absent, providing an exact
refusal control. It separately checks the planted hyperplane values, the
quartic's four roots and `D_8 mod Q=0`. It **does not solve** (1) on a new
target. Reproduce with:

```sh
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/rustc -O -D warnings \
  research/m61_root_spectrum_20261203/quartic/control.rs \
  -o /tmp/m61-quartic-control
/tmp/m61-quartic-control
```

Expected exact output:

```
CONTROL_OK p=8191 dickson_degree=8 roots=8 rational_columns=5 tuples=80 distinct_targets=80 planted=1 miss=1 quartic_roots=4 remainder_zero=1
```

For a first solver test, freeze the planted and refusal inputs above,
then `B=4,8,16` on the same curve and a second prime with `4B|(p+1)`.
Compare a solver's complete `F_p` solution set with exhaustive
distinct-column enumeration. Count symbolic expansion, all Gröbner or
resultant operations, field-root extraction, rejected extension-field
solutions, witness recovery, and empty-query certification. Run a planted
point and an independently enumerated miss in every cell. Record the
maximum intermediate degree, number of basis monomials, field-operation
count, wall and memory. A local SymPy `grevlex` development attempt at
`B=8` expanded 351 parameter monomials of maximum degree 10 on the
planted target and 201 on the miss, but **neither Gröbner solve finished
within 40 seconds**; the `B=4` miss returned basis `{1}` immediately.
These are diagnostics, not a solver benchmark or a general lower bound.

## Required cost gate

Write `C(B)` for the **mean cost per coordinate query, including empty
queries**, after charging any precomputation, and `S(B)` for setup. Here
`B` is the Dickson degree: about `B/2` rational x-columns and `B`
signed points. The uniform-yield model gives
`16 binom(B/2,4)/N≈B⁴/(24N)` exact decompositions of a uniform
full-group residual, where `N=#E(F_p)=7r`, so about
`T≈12N/B³=Theta(r^(2/5))` residuals are needed for `B/2` rows.
For projected subgroup relations, acceptance allows any of the seven
rational 7-torsion offsets. The nominal trial count then falls to
`12r/B³`, but a quartic solver for one exact coordinate target must be
called on all seven offsets and charge them, unless a shared target
algorithm is supplied. The cold
ledger is

```
S(B) + T C(B) + sparse-LA(B) + coordinate descent(G,Q),
```

with `sparse-LA(B)=~O(B²)` and each direct full-group target descent
needing about `N/B⁴=Theta(B)` trials under the same model. Only a solver with
`C(B)=r^o(1)` on successes **and misses**, plus charged setup no larger
than `~O(B²)`, preserves the proposed `r^(2/5+o(1))` exponent. The E40
study's finite `B=2447` gate is for its cofactor-projected base and
permits only about 14.87 group additions per trial after its other
charges, whereas generic 2+2 costs 11,970,724; it is a reference
requirement, not a measured budget for this unprojected quartic base.
field operations require a measured matched conversion before any finite
comparison. An `O(B)` solver would give relation phase `r^(3/5)` at this
balance, and explicit quartic-factor enumeration has `Theta(B⁴)`
candidate factors before verification and is much
worse. The system's compact circuit does not bound `C(B)`.

**Status:** conditional search representation. The first direct solver
probe is negative at tiny size; no empty-inclusive sublinear solver or
coordinate-input ECDLP result has been established.
