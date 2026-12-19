# Why a fixed number of 2-power descents cannot bound rank uniformly

For any integers $B,D ≥ 0$, there are twists $E_d$ of $y^2=x^3-x$
over the rationals with **Mordell–Weil rank zero** for which **every**
Selmer rank at levels $2,4,\ldots,2^{D+1}$ exceeds $B$. At the next level
the bound is zero. This is a consequence of Smith's distribution theorem
and the Kummer inequality. The Lean proof takes both as explicit inputs.

For example, the sequence $2,2,0,0,\ldots$ has limiting frequency $c/6$,
at least $1/18$, in the integer parameter count below. The 8-Selmer bound
forces rank zero, even though the 2- and 4-Selmer bounds each allow rank two.

## Arithmetic inputs outside Lean

Let $E_d$ be $y^2=x^3-d^2x$ for a nonzero integer $d$. Write $R(d,i)$
for Smith's $r_n(E_d/\mathbb Q)$ at $n=2^{i+1}$, starting at $i=0$.
This is the largest $r$ for which $(\mathbb Z/n)^r$ embeds in the
$n$-Selmer group modulo the Kummer image of rational torsion.

* **Kummer inequality.** The free part of the rational points modulo $n$
  injects into this quotient by the Kummer sequence. Hence the rank is at
  most $R(d,i)$ for every $i$. This uses no finiteness conjecture for the
  Tate–Shafarevich group. See [Smith I, p. 2](https://arxiv.org/pdf/2207.05674#page=2).
* **Base curve.** The three distinct roots $0,1,-1$ give full rational
  2-torsion. The three products in [Smith II, Example 3.1, equation
  (3.1)](https://arxiv.org/pdf/2207.05143#page=11) are $-1,2,2$.
  Lean checks the factorization and nonsquares. The criterion excluding a
  rational cyclic 4-isogeny is external. Thus case (3) of Smith I,
  Assumption 1.1 applies.
* **Distribution.** [Smith I, Definition 1.4 and Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
  gives the joint law of the entire sequence. The alternating matrix
  probabilities are given in [Smith II, Case 2.13](https://arxiv.org/pdf/2207.05143#page=9).
  The specialization to the sequence below is the Lean hypothesis
  `Distribution R`. The arithmetic construction of $R$ and the theorem
  establishing that law remain external.

The count uses all $0<|d|<H$ divided by $2H$, with $H$ tending to infinity
through integers. Repeated isomorphism classes count. This does not give a
density for squarefree parameters or for the restricted residue conditions
in [the elementary 2-descent proof](https://github.com/isogeny-labs/crypto/pull/8607).

## Deriving the frequency

Fix $r=2m$. Prescribe $R(d,i)=r$ for $0≤i≤D$ and zero thereafter. Define

$$
s(r)=2^{-r(r-1)/2},\quad
a_m=\prod_{j=0}^{m-1}(1-2^{-2j-1}),\quad
c=\lim_{m\to\infty}a_m,\quad
b_r=\prod_{j=1}^{r}(1-2^{-j})^{-1}.
$$

The initial probability is $c\,s(r)b_r/2$ by the parity average.
An alternating binary matrix has full nullity only when every off-diagonal
bit is zero, giving the probability $s(r)$ of staying at $r$. There are
$D$ such transitions, followed by a transition to zero of probability
$a_m$. Zero is absorbing. The resulting frequency is

$$
M(m,D)=(c/2)s(r)b_r\,s(r)^D a_m \ge s(r)^{D+1}/18.
$$

Indeed $a_m≥(1+2\cdot4^{-m})/3$, so $c≥1/3$, and $b_r≥1$.
For each fixed $m,D$ the observed frequency eventually exceeds
$s(r)^{D+1}/36$. There is no effective threshold for $H$ here.
Take $m=\lfloor B/2\rfloor+1$. The first $D+1$ bounds exceed $B$
on the same twist. Its next bound forces rank zero.

## Proof record

All declarations are in [Depth.lean](Depth.lean), namespace
`EllipticRank.Depth`. Each row passed the local Lean audit. Hypotheses
are arguments of the theorems and do not appear in the axiom report.

| Declaration | Inputs | Checked conclusion |
|---|---|---|
| `base_checks` | None | Cubic factorization and three rational nonsquares |
| `drop_lower` | Natural $m$ | Finite product lower bound |
| `drop_limit` | None | Convergence to the infimum |
| `limit_lower` | Convergence to $c$ | $c≥1/3$ |
| `correction_lower` | Natural $r$ | $b_r≥1$ |
| `two_four_eight_mass` | Real $c$ | $M(1,1)=c/6$ |
| `mass_lower` | Convergence to $c$ | Lower bound for $M(m,D)$ |
| `eventual_frequency` | Distribution | Eventual strict bound for the count divided by $2H$ |
| `plateau_exists` | Distribution | A nonzero parameter realizes the entire prescribed sequence |
| `simultaneous_failure` | Distribution and Kummer | One rank-zero twist exceeds any fixed threshold through any fixed depth |
| `adaptive_depth_unbounded` | Same, plus a level selector certifying $R≤B$ on every rank-zero twist | The selected levels are unbounded |

## Reproduction and independent controls

Use a prepared Mathlib checkout at `56a005855ea17e0b0958f73ec801ae140b0a1679`
with Lean 4.35.0. Run from this directory with Bash.

```bash
set -o pipefail
sha256sum -c SHA256SUMS
exp build -- bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

Outside the lab omit the `exp build --` wrapper. The script checks the
Mathlib revision, compiles with warnings fatal, and compares the axiom
reports against the theorem names. It allows only `propext`,
`Classical.choice` and `Quot.sound`.

[The C test](controls.c) enumerates all alternating binary matrices of
dimensions one through six and all vectors in each kernel by direct
evaluation. It checks the full-nullity counts, parity and probability of
zero nullity. Flipping a diagonal bit produces parity violations in every
dimension. Replacing odd exponents by even ones fails in every even
dimension. These finite checks cover the transitions. They cannot verify
Smith's arithmetic distribution. See [the archived output](verification.log).

## What remains open

The existence of a single bound on ranks over $\mathbb Q$ remains open.
This rules out taking the smallest raw Selmer rank in any fixed initial
segment as such a bound. It leaves open arguments using other arithmetic
information or arbitrarily deep descent. In particular, a proof via the
limiting 2-Selmer corank would need to control exceptional twists as well
as typical ones, then extend beyond this family. A density-zero exceptional
set can still have unbounded ranks.
