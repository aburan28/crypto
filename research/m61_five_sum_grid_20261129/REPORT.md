# M61 five-sum grid: cheap exclusion, expensive extraction

## Scoped result

For the selected curve $E:y^2=x^3-3x+40$ over $p=2^{61}-1$,
the exact first-column exclusion in a six-point relation search can be
expressed using a constant number of shared five-sum coefficient queries.
When a target has one signed distinct-column six-point decomposition,
the static grid of exclusion counts reveals the entire witness without
adaptive backtracking. Selected-field and toy controls verify these
identities. A purely abstract-group algorithm that supplied this exact
grid in $\widetilde O(B^2)$ total work for arbitrary $B$-point bases
would contradict Shoup's generic discrete-log lower bound. The needed
coordinate-aware coefficient extractor has not been found.

Three coordinate leads were tested in parallel. Additive-difference
fibers give exact quartic pair queries, but reproduce the existing
$O(B)$ pair-locator cost and offer no cheap six-point intersection.
Product/remainder trees evaluate the interval polynomial and a pair-sum
polynomial on the whole first grid at $\widetilde O(B^2)$ cost; the direct
five-point resultant expands to $\Theta(B^5)$ states and early reduction
does not close under elliptic translation. A doubling-orbit base gives
$B-1$ exact rows nearly for free, but its tested coordinate descent has
too little three-sum coverage and a huge six-sum table. These are exact
or measured limits of the tested constructions, not a lower bound on
every coordinate algorithm.

The following twelve components were checked at explicit scopes. The
analytic cost rows are conditional on the specified implementation;
the supply estimates are labeled models.

| Component | Check | Outcome |
| :--- | :--- | :--- |
| Full interval candidate polynomial | Prior independent [twist census](../m61_interval_locator_20261129/REPORT.md) | Sound for distinct five-x nonzero rational targets below $X=5000$. |
| Difference-fiber quartic | [Rust and SymPy pair controls](additive_difference_quartic_toy.rs) | Exact pair witnesses; no six-sum batch operator. |
| Restricted small differences | [Selected pair support](additive_difference_support_m61.py) | Exact support; fixed-target supply remains small under the stated uniform model. |
| Carry-free small ordinate | [Selected and toy census](mersenne_carry_free_ordinate_gate.py) | Selected base empty; toy positive control passes. |
| Full $F_X$ multipoint test | [Toy batch evaluation](m61_interval_full_fx_batch.py) | Exact one-point bits on the first grid. |
| Pair-sum eliminant batch | Same [toy batch evaluation](m61_interval_full_fx_batch.py) | Exact pair hits; one repeated-column hit rejected. |
| Direct five-point norm | [Selected small supports](interval_full_fx_five_support.py) | Nominal degree at three sizes; explicit state cost $\Theta(B^5)$. |
| Shared count with column deletion | [Selected $B=8$ control](m61_interval_leaveout_sparse_shift.py) | Exact 21-term identity; shared coefficient extraction absent. |
| Static unique-witness recovery | [Complete toy target census](m61_static_grid_witness_toy.py) | Six marginal hits reconstruct one six-leaf witness. |
| Doubling-orbit rank | [Rust M61 and toy control](m61_orbit_rows.rs) | $B-1$ exact rows; explicit target table too large. |
| Normalized orbit triple | [All-target toy control](m61_orbit_gap_locator.py) | $O(B^2)$ seeds; M61 triple coverage tiny. |
| Coordinate quartic halving | [Toy half-step control](m61_orbit_quartic_half.py) | 40 correct halves; does not improve six-sum coverage. |

## Input, sources, and required budget

The [preceding interval study](../m61_interval_locator_20261129/REPORT.md)
certifies $\#E=7r$ with prime $r=329406144237565159$ and finds $B=1764$
rational interval x columns for $X=3500$. Its independent Rust and C++
twist censuses show that a five-leaf algebraic-closure hit with five
distinct x values below 5000 and **nonzero rational target** has rational
lifts. The zero-target case must be handled separately; the certificate
does not justify applying the full interval polynomial to it.

The prior [M61 locator contract](../m61_root_relation_20261126/locator_contract.md)
already has an $O(B)$ inverse-chord pair locator and a ratio-fiber quartic.
[Semaev (2004)](https://eprint.iacr.org/2004/031.pdf) defines the
summation polynomial over the algebraic closure and leaves bounded-root
search as the hard operation. [Petit, Kosters and Messeng (2016)](https://www.iacr.org/archive/pkc2016/96140156/96140156.pdf)
charge a separate decomposition time $T(E,m,L)$; their composed
factor-base polynomial is no proof of a fast solver. [Amadori, Pintore
and Sala (2017)](https://eprint.iacr.org/2017/609.pdf) reduce a
prime-field variant to one polynomial-system solve. [Shoup (1997)](https://www.shoup.net/papers/dlbounds1.pdf),
Theorem 1, bounds generic-group discrete-log success after $m$ oracle
operations by $O(m^2/r)$. The research KB tools were unavailable, so
repository notes and these primary sources were used directly.

The raw six-tuple supply model at $B=1764$ is
$\mu=64\binom{B}{6}/\#E=1.151628$ per uniformly sampled full-group
target. Under a Poisson approximation, the chance of any decomposition
is $0.683878$ and the chance of exactly one is $0.364055$. These are
models, not observed M61 yields or row ranks. Even at the modeled
$K=4846$ queries needed for $B$ single-witness rows, there are
$2KB=17,096,688$ first-leaf residual entries before rank slack.
Seven cofactor shifts, if used, multiply query charges. A complete
$\widetilde O(p^{1/3})=\widetilde O(B^2)$ attack must include base
construction, all failed queries, witness recovery, at least $B-1$
independent relations, sparse linear algebra, and coordinate-input
descents for $G$ and arbitrary $Q$. No selected-field rank or complete
ECDLP timing is claimed here.

## Static exclusion counts and witnesses

Let $[P]$ denote a basis element of the integral group ring, put
$a_i=[P_i]+[-P_i]$, and let
$e_k=[z^k]\prod_i(1+za_i)$. Choosing column $i$ first requires
$e_5^{(-i)}$, the coefficient after deleting its factor. Exact division
of the generating product gives

$$
e_5^{(-i)}=\sum_{m=0}^5(-1)^m a_i^m e_{5-m},\qquad
a_i^m=\sum_{h=0}^m\binom mh[(2h-m)P_i].
$$

Thus $e_5^{(-i)}[Q_j-\epsilon P_i]$ needs 21 shared coefficient
terms at shifts $Q_j-tP_i$ with $|t|\le6$. Across both signs for one
$(j,i)$, only nine distinct high-arity requests of types $e_3,e_4,e_5$
remain; $e_2$ can use an explicit $O(B^2)$ pair-count table. The
[selected $B=8$ control](m61_interval_leaveout_sparse_shift.py) checks
the identity against all direct deletion dictionaries and on an
eight-target grid: 128 residuals, 2,688 raw terms, 484 distinct
high-arity requests, and exactly six first-leaf hits for one planted
six-tuple. This removes exclusion as an *additional exponent* if a
fast shared coefficient oracle exists. It does not supply that oracle.

For any target $Q$, the exact static counts satisfy

$$
\sum_{i,\epsilon\in\{\pm1\}}
e_5^{(-i)}[Q-\epsilon P_i]=6e_6[Q].
$$

If $e_6[Q]=1$, precisely six entries are positive. Their signed
first-column labels give all six columns of the witness; verify their
point sum before making a row. The [toy static-grid control](m61_static_grid_witness_toy.py)
on $p=131071$, $B=12$ found 38,828 nonzero targets with one six-tuple
and 8,344 with two. The one-witness target was reconstructed from its
six positive labels; the two-witness target was resolved by checking
six-subsets of its twelve positive labels. Count dictionaries in this
control are exhaustive, so it measures information sufficiency, not
fast count extraction. The selected $K=4846$ and related finite
constants above remain unverified yield estimates.

The shared Newton group-ring circuit from the [prior result](../m61_interval_locator_20261129/REPORT.md)
is a compact *description* of $e_5$. Direct coefficient recursion on
the first grid asks for lower-degree values on translated grids. A
[selected $B=K=20$ control](m61_selected_shift_grid_20.py) finds 800 distinct first-residual x classes
and 15,200 distinct second-residual x classes after excluding repeated
columns. This is a materialized-grid cost, not a circuit lower bound.

## Generic-group boundary for the exact count grid

The static count interface itself cannot have an $\widetilde O(B^2)$
generic-group implementation for arbitrary point lists. Take a prime
group of order $r$, $B=\lfloor r^{1/6}\rfloor$, independent uniform known
scalars $a_i$, $P_i=a_iG$, and a uniform unknown $Q=kG$. There are
$M=64\binom B6$ distinct signed six-column coefficient vectors. If
$Z=e_6[Q]$ and $\mu=M/r\to4/45$, pairwise linear-equation counting gives

$$
\mathbb E Z=\mu,\qquad
\mathbb E[Z(Z-1)]=M(M-1)/r^2.
$$

For every integer $z\ge2$, $z\le z(z-1)$, so
$\Pr(Z=1)\ge\mu-M(M-1)/r^2\to164/2025>0.08$.
On this event, the $2B$ exact exclusion counts give the six signed
labels and hence $k=\sum\epsilon_i a_i\pmod r$. Constructing the base
costs $O(B\log r)$ generic operations. If the grid evaluator required
$K=\Theta(B)$ targets, pad with known shifted targets and read the
counts for $Q$; the same total bound applies. Zero or duplicate base
points have probability $O(B^2/r)$ and can be rejected. An
$\widetilde O(B^2)$ generic evaluator would therefore solve random
generic DLP with constant probability using
$o(\sqrt r)=o(B^3)$ operations, contradicting Shoup's theorem. This
argument uses opaque group encodings. It leaves open algorithms that
use the arithmetic of the selected interval x coordinates.

## Coordinate tests and exact costs

For a pair $x_2=x_1+d$, substituting into
$S_3(x_1,x_1+d,x(R))$ gives a monic quartic in $x_1$ for each $d>0$.
Field roots still require interval, rational-lift, sign, and full-point
checks. The independent [Rust toy](additive_difference_quartic_toy.rs)
checks 843 polynomial evaluations and recovers seven planted distinct
pairs from target coordinates, rejecting opposite-y and x-only false
candidates. The [SymPy factorization toy](additive_difference_quartic_toy.py)
finds the same seven witnesses by full-field quartic roots and compares
them to the existing inverse-chord locator. The Rust code enumerates
interval roots; only the Python toy exercises factoring. [Selected
support enumeration](additive_difference_support_m61.py) finds
1,554,966 valid unordered pairs at $X=3500$.
Here the exact resultant is
$\operatorname{Res}_x(f(x),f(x+d))=
d^3(d^6-18d^4+81d^2+43092)$ for $f=x^3-3x+40$.
The odd curve order makes $f$ irreducible. If two of its roots differed
by rational nonzero $d$, Frobenius cycling the three roots would make
all three cyclic differences $d$, forcing $3d=0$. Thus no nonzero
rational difference produces a shared-root, exceptional low-genus
fiber on this curve. All
$\Theta(B)$ differences are needed for modeled constant six-point
supply; the direct pair locator still costs $\Theta(B)$ per query, and
the missing intersection of three pair lists remains the dominant step.

The full interval polynomial $F_X(T)=\prod_{a=0}^{X-1}(T-a)$ and an
explicit signed-pair x polynomial can both be evaluated on a supplied
$\Theta(B^2)$ grid by standard product/remainder trees in
$\widetilde O(B^2)$ field work. The [toy batch control](m61_interval_full_fx_batch.py)
checks multipoint values against direct evaluation and rejects a pair
hit that reuses the first column. For five leaves, the direct
ordered $S_6$ norm lives in a split algebra of dimension $X^5$.
Its rational distinct-five subfactor has nominal degree
$16\binom B5=2,264,475,141,637,632$ at $B=1764$; [selected small
controls](interval_full_fx_five_support.py) with $B=8,10,12$ have exactly the nominal 896, 4,032 and
12,672 distinct x supports. Early reduction modulo the first-grid
polynomial does not retain values on the translated second grid. An
explicit four-sum table gives a better but still excessive
$\widetilde O(B^4)$ complete-grid route. These are costs of standard
norm/product-tree or explicit split methods, not universal bounds.

Finally, a base $P_i=[2^i]S$ gives $B-1$ independent rows
$2P_i-P_{i+1}=O$ in $B-1$ doublings. The [Rust selected control](m61_orbit_rows.rs)
builds 2,447 distinct M61 x columns and checks 2,446 rows. Its toy
six-sum table recovers five coordinate-input targets at $B=12$ but
costs 354,816 group-law calls versus 16–316 for the same-target toy
Floyd-rho control. Floyd rho is not the optimized negation-map M61
comparator. Normalizing each signed triple by its minimum doubling index
reduces its seed table to $8\binom{B-1}{2}=O(B^2)$; the [coordinate
toy](m61_orbit_gap_locator.py) checks all 3,541 prime-subgroup targets,
and a [quartic halving control](m61_orbit_quartic_half.py) recovers 40
point halves from coordinates. On M61, even maximal three-sum support
would cover at most $5.92\times10^{-8}$ of subgroup targets, while
the normalized six-sum table still needs
$64\binom{2446}{5}=46,505,505,807,336,576$ entries. The cheap rows
do not furnish cheap target descent.

The small-integer-height alternative also has an empty selected base.
For $0\le x<3500$, $38\le f(x)\le42,838,250,042<p$. If a rational
point had a signed representative $|y|<\sqrt p$, then
$0\le y^2<p$ and $y^2\equiv f(x)\pmod p$ would force the integer
equality $y^2=f(x)$. An [exact integer-square census](mersenne_carry_free_ordinate_gate.py)
finds zero such points among the 1,764 liftable x values; a toy curve
with $b=36$ has the positive-control points $(0,\pm6)$ and
$(28,\pm148)$. This rejects only the tested carry-free small-x,
small-y chord specialization. It says nothing about modular carry
methods with large ordinates.

## Complete relation-cost comparison

The counts below include the $K=\Theta(B)$ target schedule. They are
operation growth rates for specified methods, not lower bounds on all
algorithms. The target stage must still include exact witness checks,
independent rank, both descents, and sparse linear algebra.

| Route | Shared setup or state | All $K$ target queries | Exact gap |
| :--- | :--- | :--- | :--- |
| Static $1+5$ counts | desired $\widetilde O(B^2)$ | desired $\widetilde O(B^2)$ | No coordinate-specific $e_3/e_4/e_5$ extractor. |
| Explicit $3+3$ | $\Theta(B^3)$ triple list | $\Theta(B^4)$ probes | 7,306,266,912 signed triples at $B=1764$. |
| Explicit $2+4$ | $\Theta(B^4)$ four-sum table | $\Theta(B^3)$ pair probes | Setup exceeds $B^2$. |
| Direct five-sum norm | $\Theta(B^5)$ ordered states | no cheap extraction shown | Nominal rational distinct factor degree $2.264\times10^{15}$. |
| Doubling-orbit triple gaps | $\Theta(B^2)$ seeds | $\Theta(B)$ halvings per target | At most $5.92\times10^{-8}$ M61 target coverage. |
| Doubling-orbit six gaps | $\Theta(B^5)$ seeds | $\Theta(B)$ halvings per target | $4.65\times10^{16}$ selected seeds. |

The direct $3+3$ route can share its triple list across targets, but
each new target still probes the list. The $2+4$ table has a cheaper
per-target scan and a larger setup. The small-difference quartic route
has $\Theta(B)$ pair-query cost and does not replace either six-sum
intersection. The static-count route would leave a sparse $B$-column
linear solve, which has a plausible $\widetilde O(B^2)$ target only
after row rank and iteration counts are actually established.

## Reproduction

From the repository root, run
`research/m61_five_sum_grid_20261129/replay.sh`. It compiles both
standalone Rust controls and diffs their output plus ten Python controls
against the committed frozen text. The factorization and coordinate
halving Python controls require SymPy; the rest use the Python standard
library. The local replay used Python 3.12.14, SymPy 1.14.0 and Rust
1.100.0 and passed with empty diffs. The scripts record exact toy
identities, selected small censuses, and explicit-operation counts;
none implements the missing selected-field five-sum coefficient oracle.

## Remaining test

The next useful candidate is a coordinate-specific circuit that
returns exact $e_3,e_4,e_5$ values on the fixed shifted residual grid,
with a derived or measured $\widetilde O(B^2)$ total cost and actual
six-point witnesses. Its cost must stay below the explicit
translated-grid and four-sum costs while respecting the interval certificate's nonzero
target condition. Then selected M61 row rank, coordinate-input $G/Q$
descent, and matched optimized rho must be measured. No result here
passes those gates.
