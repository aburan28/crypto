# Proposed seven-summand coverage for Dickson coordinate bases

P-61 / `icv1-fp61-tm813574577-a3b71255` · 27 November 2026

**Standing:** This note includes a December 15 follow-up in [PR #8355](https://github.com/isogeny-labs/crypto/pull/8355) and the original proposed adaptation of
[Kaarelson v2 §5](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf).
It is not a Lean proof or a verified PCC theorem. The November arithmetic is
replayed by `p61_audit.rs` and `p61_bounds.cpp`; those programs do not prove
the general argument. No decomposition oracle or ECDLP speedup follows.
[pcc:unverified]

## Curve and selector

Let p=2^61−1 and E/F_p be y²=x³−3x+b, b=0x54aa66b458b77ec.
Its prime group order is r=2305843010027268529. Let T be the 1,024
distinct roots of D_1024(x)=0 in F_p. They are nonzero. For u∈F_p*, write
E_u:y²=x³−3u⁴x+u⁶b. Let F_u be all signed rational points on E_u
whose x coordinate belongs to the SAME fixed T, and let f(u)=|F_u|.
[pcc:unverified]

## December follow-up · signed collisions and model selection

The November argument below is retained for comparison. Here we replace
its Semaev degree estimate, count chord decompositions on the original
model, and derive an expected query bound for a collector that can see
only the base size before it accepts a model. These are proposed mathematical
bounds. The separate cost of solving a single query remains open.
[pcc:unverified]

### Count the signs together

Work on a nonsingular short Weierstrass curve over a prime field of
characteristic $p>3$. Write $\ell(x)=x^3+Ax+B$. Take a public set
$T$ of $h$ distinct coordinates and $m\ge2$. In either experiment let
$F$ contain all affine rational lifts, $f=|F|$, and $E_m$ count ordered
equalities between two sums of $m$ leaves, with repetition. Negate the
second list to make each equality a zero sum of $n=2m$ points.
[pcc:unverified]

- **Scaling.** Require $AB\ne0$ and $0\notin T$. Pull the model $E_u$
  back to $E$ as in November. The coordinates are $x_t(s)=st$ with
  $s=u^{-2}$ and uniform $u\in\mathbb F_p^*$. Put $(d,N)=(2,p-1)$.
- **Translation.** Keep $E$ fixed and take $x_t(s)=s+t$ with uniform
  $s\in\mathbb F_p$. Put $(d,N)=(1,p)$. Here either curve coefficient
  may vanish and $0$ may belong to $T$. The query must accept the
  public shift, for example via $D_h(x-s)=0$ for a Dickson fibre.

In either experiment $d$ bounds the number of parameters mapping to a
given $s$. We propose the following joint count, with the first term
covering zero sums partitionable into opposite pairs.
[pcc:unverified]

$\mathbb E E_m\le\mu=(2m-1)!!(2h)^m+
              \frac{d\,m4^m h^{2m}}{N}.$

**Degree proof.** Fix an ordered label tuple $(t_1,\dots,t_n)$. Over
$\overline{\mathbb F}_p$ take the disjoint union $C$ of the smooth
projective normalizations of the components of
$y_i^2=\ell(x_{t_i}(s))$. The generic algebra is separable of rank $2^n$
even for repeated labels. Its finite affine model is free over the
parameter line with basis the squarefree monomials in the $y_i$, so there
are no isolated vertical components. Every geometric solution in a finite
fibre has a preimage on $C$, including at a branch point. Counting
normalization points can only overcount distinct actual tuples.
[pcc:unverified]

Each $P_i=(x_{t_i},y_i)$ extends to a morphism $C\to E$. Write
$D(P)$ for the sum over components of the degrees of $P^*\mathcal O_E(O)$.
It vanishes for constant maps and counts zeros with multiplicity on
nonconstant components. Since $x:E\to\mathbb P^1$ has degree two and
$x_{t_i}$ has degree one in $s$, $D(P_i)=2^{n-1}$. The identity

$D(U+V)+D(U-V)=2D(U)+2D(V)$

follows from the divisor of $x(U)-x(V)$ on $E\times E$. Its zeros are
the diagonal and the graph of negation, each simple at the generic point.
Its poles are twice each axis through $O$. Pull back the resulting
**line bundle** identity along $(U,V)$, which also works for images on a
diagonal and for inseparable maps. Changing just $y_i$ to $-y_i$ permutes
the full normalized cover and preserves any partial sum omitting $i$.
Consequently the two degrees on the left are equal when adding that leaf.
Induction gives $D(\sum_iP_i)=n2^{n-1}=m4^m$. This degree already sums
over the signs. No additional sign multiplier enters. [pcc:unverified]

**Constant components.** On one component the function field is the
multiquadratic compositum over $\overline{\mathbb F}_p(s)$.
The radicals for distinct labels have distinct nontrivial sign characters.
Indeed the cubics are squarefree, and a square quotient would force the
same three roots. In the scaling case compare the monic coefficients
$A/t^2,B/t^3$ to recover $t$. For shifts the quadratic coefficient is
$3t$. Pairwise distinct characters suffice even if they are dependent.
Group equal labels, fixing one representative $P_t$ and writing the
sum as $\sum_t c_t P_t$ with signed integer multiplicities. If the sum is
constant, apply all deck transformations weighted by the character of
$t$. Orthogonality gives $[|\Gamma|c_t]P_t=O$, where $\Gamma$ is the deck
group. A nonzero multiplication map is finite even when its degree is
divisible by $p$, whereas $x(P_t)$ varies. Hence $c_t=0$ for every $t$.
Every specialization of such a component consists of opposite pairs.
[pcc:unverified]

For each parameter, pairable tuples contribute at most
$(2m-1)!!(2h)^m$ by choosing a matching and one point for each pair.
For each label tuple all other solutions lie on nonconstant components,
whose zero count is bounded by the degree just computed. Summing over
$h^{2m}$ tuples, allowing $d$ preimages of $s$, and dividing by $N$
proves the proposed estimate. No rational lift is inferred from a
geometric zero. [pcc:unverified]

### From collisions to coverage

Put $V=\mathbb E[(f-h)^2]$ or any upper bound on it. Valid upper bounds
are $h+h(h-1)(11\lceil\sqrt p\rceil+5)/(p-1)$ for scaling and
$h+5h(h-1)\lceil\sqrt p\rceil/p$ for shifts. Expand the square of the
sum of quadratic characters. Diagonal terms cost at most one. Off the
diagonal the polynomials are products of two distinct squarefree cubics
for shifts, or of $t^3+Atu^4+Bu^6$ for scaling. The latter are squarefree
since inversion and squaring are unramified away from zero and infinity,
and the cubic roots are simple and nonzero. Distinct labels have unequal
root sets as above. The quadratic character Weil bound on the remaining
squarefree product of degree $D-2k$, after removing $k$ shared roots,
is $(D-2k-1)\sqrt p$ plus at most $k$ restored terms. Here $D=6$ or
$12$, and excluding $u=0$ costs at most one more term.
[pcc:unverified]

There are at least $L(f)=f\max(f-2,0)^{m-1}$ ordered generic tuples.
At every chord step at most two leaves have the current abscissa, and
each allowed choice gives another affine partial sum. If $H$ targets
have such a decomposition, Cauchy–Schwarz gives $H E_m\ge L(f)^2$.
On P-61 the odd order makes $f$ even. With $h=1024,m=7$, failure of
$f\ge960$ implies $f\le958$. Thus a uniform parameter has both $f\ge960$
and $E_m\le4\mu$ with probability at least $3/4-V/66^2$. On this event
$H\ge\lceil L(960)^2/(4\mu)\rceil$. The support counts and the optional
round cap $\lceil 2(h+1)/\delta\rceil$ with $\delta=L(960)^2/(4r\mu)$
are in [the exact ledger](coverage_degree.json). [pcc:unverified]

### An observable acceptance rule for one target

On P-61 let $W(x)=L(x)^2/(x/2+1)$ for real $x\ge0$ and $X=\min(f,h)$.
Draw a fresh parameter, test the $h$ coordinates, and accept with
probability $W(X)/W(h)$. Repeat until accepted. No energy or coverage
test is needed. This rational coin can be drawn by integer rejection
using $O_m(\log h)$ expected random bits. Build any expensive index
only on the accepted model. [pcc:unverified]

For $x\ge2$, $W$ is the product of the nonnegative increasing convex
functions $2x^2/(x+2)=2x-4+8/(x+2)$ and $(x-2)^{2m-2}$. Extension by
zero to $[0,2]$ preserves convexity. For shifts $\mathbb E f=h(r-1)/p$.
For scaling, $T=-T$ since $D_{1024}$ is even. As $-1$ is nonsquare,
the two coordinates in each pair $\{t,-t\}$ together sample all nonzero
abscissae uniformly. Thus $\mathbb E f=h(r-1-n_0)/(p-1)$ where $n_0\le2$
counts points at $x=0$. Both means are at least $h$ on P-61. Therefore

$\mathbb E X=h-\frac{\mathbb E|h-f|+h-\mathbb E f}{2}
  \ge h-\sqrt V/2>1007,\qquad
  \mathbb E W(X)\ge W(1007).$

The last inequality uses Jensen on the clipped random variable $X$.
The expected number of draws is at most $W(h)/W(1007)<1.244$.
The selector construction and at most 1,274 expected lift tests are
separate setup charges. [pcc:unverified]

For each accepted parameter $f>2$. Draw independent whole-group uniform
targets, treating infinity as a miss, and keep one witness per successful
query. Stop at $f/2+1$ rows. For fixed parameter the expected number
of queries is $(f/2+1)r/H\le r E_m/W(f)$. The accepted distribution
weights parameters by $W(X)$, so the mean is at most

$\frac{r\,\mathbb E[E_m W(X)/W(f)]}{\mathbb E W(X)}
  \le\frac{r\mu}{W(1007)}.$

Define the integrand as zero when $W(f)=0$. This argument handles
rare high-energy models without estimating their individual hit rates.
For a generator $P$ and public $Q=[d]P$, draw independent uniform
$a_i,b_i$ modulo $r$ and present only $a_iP+b_iQ$ to the query.
Choose witnesses and a nonzero left dependency $\lambda$ using the
public points and rows, independently of the hidden mixing coefficients.
Conditional on that transcript, the $b_i$ are still independent uniform.
Thus $\lambda\cdot b$ vanishes with probability $1/r$. Otherwise
$d=-(\lambda\cdot a)/(\lambda\cdot b)$ and the answer must be replayed.
Repeat a fresh block on the same model on zero denominator. The factor
$r/(r-1)$ gives upper ceilings on **expected calls** of 171,881,188 for
scaling and 96,973,420 for shifts. These bounds presuppose a complete
query. They exclude the per-call cost, selector generation, index,
matrix and final check. [pcc:unverified]

For fixed $m$ and $h\asymp p^{1/m}$ on odd prime-order curves,
$V=O(h)$ and $\mathbb E X\ge h-\sqrt V$ suffice, so acceptance is
bounded below by a positive constant. Since $\mu=O_m(h^m)$,
$r=O_m(h^m)$ and $W(h/2)=\Theta_m(h^{2m-1})$, the expected number of
queries is $O_m(h)$. For seven leaves the remaining per-call allowance
is $O(h^{4/3})$ in the conditional reduction below. This selection
rule supplies no algorithm for that operation. [pcc:unverified]

### Fixed P-61 model · chord ordering and distinct rows

Use $A$ here for the 972 signed leaves on the fixed curve, $S=A+A$,
and $r$ for the prime group order. The original census gives
$|S|=472393$. Cauchy–Davenport twice gives
$|6A|\ge 3|S|-2=1417177$. We can convert almost the entire earlier
unrestricted lower bound to a generic one. [pcc:unverified]

**Ordering lemma.** In a prime-order group of order $r>14$, take a
symmetric set of at least eight nonzero points. Any nonzero target $R$
with a seven-term representation using at least two distinct points
has a generic seven-term representation, possibly with different leaves.
Choose a shortest odd representation of $R$, preferring a nonconstant
one in a tie. No submultiset can be shortened preserving its length
parity. In particular there is no opposite pair.
[pcc:unverified]

For a nonconstant choice, remove the last leaf backwards from a
nonzero current sum $U$, retaining two distinct points until two
leaves remain. A last leaf $X$ is forbidden exactly when $U=X$ or
$U=2X$. With three or more labels some choice is legal. With two labels
both repeated, simultaneous blocking would give
$U=iU+jU/2$ with $i,j\ge2$ and $i+j\le7$, impossible since
$0<2i+j-2<r$. With $jX+Y$ and $j\ge2$, remove $X$. If $U=X$, replace
the submultiset by $-Y-(j-2)X$. If $U=2X$, then $j\ne2$ as $Y\ne O$,
and replace it by $-Y+(4-j)X$. Each replacement would be strictly
shorter with matching parity, a contradiction. The terminal two
distinct points are not opposites, so their chord is legal.
[pcc:unverified]

A pure shortest choice has $k=1,3,5$ copies of $X$ by the tie-break.
Start with $X,Y$, append $k-1$ copies of $X$, then $-Y$. A direct
partial-sum check forbids at most $X,-X,-2X,\ldots,-kX,-kX/2$
as choices for $Y$. The word has length $k+2$ and the desired sum.
Pad any shorter legal word by $Z,-Z$ with $Z$ outside
$\{R,-R,-R/2\}$ until its length is seven. [pcc:unverified]

**Restricted grid.** Identify the group additively with $\mathbb F_r$
for the proof only. Choose $B_6\subset6A$ of size $b=1417177$ and put
$a=|A|$. Each restricted sum $x+y$, $x\in A,y\in B_6,y\ne6x$, admits
a nonconstant seven-term representation. If there were at most $a+b-3$
restricted sums, pad their set to $C$ of that size. The polynomial

$(Y-6X)\prod_{c\in C}(X+Y-c)$

vanishes on $A\times B_6$. Its coefficient at $X^{a-1}Y^{b-1}$ is
$\binom{a+b-3}{a-2}(b-1-6(a-1))/(a-1)\ne0$ since $a+b-3<r$
and $b-1-6(a-1)=1411350$. But grid interpolation forces zero.
Indeed apply the leading-coefficient Lagrange functionals on each set.
At this total degree every other monomial has at least one exponent
below the corresponding threshold. This contradiction gives at least
$a+b-2$ restricted targets. Dropping at most the identity leaves
**1,418,146 generic targets** by the ordering lemma. [pcc:unverified]

**Row count.** With one oriented generator per lifted abscissa, reduce
opposite signs to an integer coefficient vector of norm
$w\in\{1,3,5,7\}$. Choosing its support, signs and positive magnitudes
gives the upper count

$M=\sum_w\sum_{j=1}^w 2^j\binom{486}{j}\binom{w-1}{j-1}
  =162661510119211200.$

Within a draw, permutations and cancelled pairs do not change the row
or its right-hand side. Every vector maps to just one group element.
For independent uniform **nonidentity** draws the mean number of distinct
rows offered per call is at most $y=M/(r-1)$. A collector that runs until
at least 487 such rows therefore has $\mathbb E N\ge487/y>6903.57$.
This follows by summing the conditional expected contribution of each
draw times the probability of reaching it, and holds with overshoot.
The miss probability per draw is at least $1-y$, so mean misses are
at least $(1-y)\mathbb E N>6416.57$. This also applies if only one
row can be returned. Rows across separate draws may be credited again.
An earlier dependency can end a different collector before 487 rows.
The fixed-base lower bounds and the randomized upper bounds apply to
different experiments. [pcc:unverified]

### What the controls check

[The C++ control](coverage_control.cpp) enumerates four labels with
multiplicity for $m=2,3,7$, all parameters and all rational sign choices.
For each family and arity the [CSV](coverage_control.csv) reports the
maximum nonpairable count across label multisets and the ordered total. Permutation weights reconstruct ordered
energy, checked against summing the squares of the partial-sum histogram.
Both use the same affine addition law. A second histogram excludes
nongeneric chords. The checks include opposite pairs, repeated labels,
single lifts at branch points and empty support. The signed-row formula
is compared to direct multiset enumeration for four formal signed pairs.
The tiny fields test the component inequalities, outside the large-base
regime of the P-61 probability statement. [pcc:unverified]

The [ordering control](ordering_control.csv) separately counts all ordered
seven-term words and all legal chord words for every symmetric
eight-element set of nonzero points in the cyclic group of order 61.
It also checks the signed sets generated by {1,2,3,4} and {1,4,16,64}
at order 257 and {1,7,49,343} at order 1009. Among represented nonzero
base-target pairs, 120, 2 and 0 respectively lacked a chord word. In
every such case only pure words existed. Both recurrences count
individual words, independently of the proof's replacement steps.
[pcc:unverified]

[The GMP calculation](coverage_degree.cpp) evaluates the two P-61 families
and the fixed ledger separately. Exact fractions and integer ceilings in
[coverage_degree.json](coverage_degree.json) govern rounding. The original
November sources and JSON below remain available for reproduction.
[pcc:unverified]

## November baseline · averaged seven-sum coverage

For any prime p>3, integer m≥2, nonsingular E:y²=x³+Ax+B with AB≠0,
any set T⊂F_p* of h distinct coordinates satisfying 12m≤h≤√p,
and any κ≥1,
define the following quantities. Here B is the curve's constant
coefficient; B=486 below is the separate factor-base abscissa count.

  Θ_m=(2m−1)!! 4^m,   D'=(2m−1)2^(2m−2),
  μ=Θ_m h^m + 2·4^m D' h^(2m)/(p−1),
  V=h+h(h−1)(11 ceil(√p)+5)/(p−1).

Subject to the proof sketch below, at least 1−1/κ−4V/h² of the isomorphic models E_u have f(u)≥h/2
and m-fold additive energy E_m(F_u)≤κμ. On each such model, the
fraction of all E_u(F_p) targets admitting a generic m-term signed
decomposition is at least

  δ = h^(2m) / (2^(2m+2) κ μ #E(F_p)).

This is a proposed bound, subject to the proof obligations below.
[pcc:unverified]

Here *generic* is Kaarelson v2 Definition 3.1: every previous partial sum
is affine and has x-coordinate distinct from the next summand. Thus every
addition is a chord; doubling, cancellation, infinity partial sums, and a
final target at infinity are excluded. [pcc:unverified]

## Proof sketch with scope of each input

1. Since AB≠0, for distinct t,t'∈T the ratio t'/t is never an
   exceptional square-equivalence ratio of ℓ(x)=x³+Ax+B. Thus the
   two character sums in the second-moment expansion of f(u)−h
   obey the Weil bounds used in Kaarelson v2, Lemma F. The interval
   shape of T is not used. This gives E_u[(f(u)−h)²]≤V, and
   Chebyshev gives Pr[f(u)<h/2]≤4V/h². [pcc:unverified]

2. For a nontrivial tuple t∈T^(2m), the dilation polynomial
   g_t(s)=S_(2m)(s t_1,...,s t_(2m);A,B) is nonzero. If it vanished
   identically, adjoin Y_i with Y_i²=ℓ(s t_i) to F_p(s) for each
   distinct t_i. The geometric Semaev statement gives signs of these
   Y_i with sum O. Distinct nontrivial Kummer characters follow from
   AB≠0 and the preceding square-equivalence fact. Character
   projection isolates a point P_i with x(P_i)=s t_i and forces it
   to be torsion. A torsion point of a constant elliptic curve over a
   function field has algebraic, hence nontranscendental, coordinates;
   this contradicts x(P_i)=s t_i. No interval assumption enters.
   Its degree is at most D'. [pcc:unverified]

3. Every actual 2m-point sum equality implies S_(2m)=0. Trivial
   coordinate tuples contribute at most Θ_m h^m to the averaged
   energy. Each nontrivial tuple has at most 2D' values of u, giving
   the second term of μ. Markov gives Pr[E_m(F_u)>κμ]≤1/κ.
   [pcc:unverified]

4. On a good model, at most (3m−2)f(u)^(m−1) tuples are nongeneric.
   Since f(u)≥h/2≥6m, at least f(u)^m/2 generic tuples remain.
   Cauchy–Schwarz with E_m(F_u) bounds their target support below
   by f(u)^(2m)/(4E_m(F_u)), giving δ after division by #E.
   [pcc:unverified]

**Correction, December 15.** The overbars on both coordinate fields in
[Theorem S, printed page 25](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf)
were lost in text extraction. The printed converse is geometric, over
$\overline{K}$. On $y^2=x^3+x+1$ over $\mathbb F_7$, the example
$S_3(1,1,4)=0$ without rational lifts illustrates why that distinction
matters. It is consistent with the printed theorem. Step 2 uses the
geometric converse and step 3 uses the forward implication for rational
points. See the [source audit](../prime_cube_threshold_20261207/PDF_OVERBAR_AUDIT.md).
[pcc:unverified]

## Exact P-61 arithmetic conditional on the proposed lemma

With h=1024,m=7,κ=4, exact rational arithmetic gives
Θ_m=2,214,051,840, D'=53,248, μ≈1.05729919044·10^33,
V≈1024.00758846. Thus at least 0.746093721 of scalings are good.
Every good scaling covers at least 5,029 group targets, a fraction
δ≥2.18088033·10^−15. This is an extremely weak *conditional* proof bound,
not a measured yield. [pcc:unverified]
It says nothing about seven-sum coverage for the frozen u=1 model.

At u=1, exact enumeration finds B=486 lifted abscissae. The signed
base A={±P_i} has 972 points, and its pair sumset has exactly
|2A|=2·486²+1=472,393 elements. Cauchy–Davenport in the prime-order
group gives |7A|≥3(|2A|−1)+|A|=1,418,148, or a fixed-model target
hit fraction at least 6.15023657·10^−13. Counting signed seven-leaf
multisets gives the complementary upper bound 0.07207185 for a
uniform nonidentity target. The fixed-model lower bound counts
unrestricted sums; it does not guarantee the generic partial-sum
conditions of the candidate decomposition oracle. Neither bound
measures actual yield. [pcc:unverified]
The 236,196 nonzero pair abscissae are disjoint from T, so this base
has no signed three-leaf zero sum. Every fold D_(2^j), j=0,...,10,
is injective on the pair abscissae, so none of the selector's ten
direct folds compresses them on this fixed model. This does not
exclude implicit joint elimination.
For B=486, B^(4/3)≈3,821; the selector size q=1024 gives
q^(4/3)≈10,321. Merely scanning the D=236,196 pair abscissae on
each target takes about 62 times the B-based reference or 23 times
the q-based reference, before solving the remaining five-summand
condition. [pcc:unverified]

## Proposed explicit growing-field consequence

Let p_k be the least prime congruent to −1 modulo 2^(k+2).
Xylouris's published Linnik exponent 5.18<7 gives p_k≪2^(5.18k).
Set q_k=2^floor(log_2(p_k)/7). For all sufficiently large k,
q_k≤2^k and q_k=Θ(p_k^(1/7)), so 4q_k divides p_k+1.
The norm-one torus then gives q_k distinct rational roots of D_qk.
The curve y²=x³−3x+1 is nonsingular for p_k>3 and has AB≠0.
Conditional on the proposed lemma, the random-model coverage bound is a positive constant
independent of k for this explicit family. It does not require the
group orders to be prime. An ECDLP algorithm still needs a charged
exact seven-term decomposition oracle for these Dickson selectors.
[pcc:unverified]

## Conditional cube-root algorithm gate

Suppose such an oracle, including failed targets and signed witness
recovery, costs O(q_k^(4/3)) field operations per query, with at most
O(q_k² polylog p_k) setup and sparse linear algebra. A good model
has constant uniform-target success probability, so O(q_k) replayed
relations suffice for a left dependency. Draw u uniformly, cap each
round at a fixed multiple of q_k/δ queries, and redraw u if too few
relations appear; the good-model probability and a binomial tail bound
give an expected constant number of rounds. For a prime-order subgroup,
mixed queries aP+bQ recover d from that dependency without full
factor-base rank. For arbitrary E group order n=rc with a large prime
r>p^(2/3) dividing the public point's order, first project P,Q
to their order-r components. Mix aP+bQ with H=[r]U for uniform U∈E,
then project relations by [c] before taking the left dependency.
Here E decomposes
as its r-Sylow and complementary c-order subgroups, so H is uniform
in the c-order subgroup and the mixed target is uniform in the full
group. Uniform U can be sampled
by rejection from x/sign tokens plus one infinity token, accepting
each actual point with equal probability. Smaller prime
factors can be handled within cube-root group-operation cost by
Pohlig–Hellman and baby-step/giant-step. Indeed, at most one prime
factor can exceed √(2p); if it is at most p^(2/3), its deterministic
square-root cost is at most p^(1/3). All other prime factors have
square-root cost at most (2p)^(1/4) each, and
their total multiplicity is O(log p), which stays below the budget.
Point counting and integer factorization are charged separately. This
conditional reduction assumes that their combined cost fits the same
O(p^(1/3)) field-operation budget; no finite P-61 setup time is claimed.
Under that assumption, the stated seven-sum oracle assumption, and the
proposed coverage lemma, the total field-operation count is O(p_k^(1/3)). A complete
failed-query-inclusive oracle at this rate has not been established.
Bit operations incur polylog factors unless the oracle saves a power.
The field p_k is an input to the attack; searching for the least prime
in its definition is not charged as part of solving that input's ECDLP.
[pcc:unverified]

## End-to-end speed ledger at P-61

The native producer-side curve, generator, Dickson root set, and pair census fix
the input and setup sizes. They do not provide a target-decomposition
algorithm. The exact relation-query, matrix, and final-replay costs of a
complete attack have not been measured. This audit has not solved a
target Q. [pcc:unverified]

On the frozen u=1 base, B=486 canonical x columns. The November collector uses independently uniform nonidentity targets and
waits for B+1=487 relation outputs to guarantee a left dependency. The expected
number of signed seven-multiset representations per target is at most
binom(978,7)/(r−1)=0.0720718453, so even an all-witness collector
needs more than 6,757.14 target calls in expectation before matrix work.
A method that scans the full D=236,196 pair table on each
call would inspect at least 1.596·10^9 pair entries in expectation,
before checking the remaining five-term condition. This is a bound
for uniform targets and that scan architecture, not for every oracle.
Pair entries are not directly comparable to elliptic group operations.
[pcc:unverified]

The end-to-end accounting identity is

  C_E2E = C_point_count/factor + C_setup + N_query(C_7+ C_replay)
          + C_relation_handling + C_linear_algebra + C_final_recovery,

where N_query counts failed as well as successful exact seven-sum calls.
The conditional asymptotic result needs N_query=O(q), C_7=O(q^(4/3))
per call, and all other listed costs O(q² polylog p) or lower.
At P-61, p^(1/3)≈1,321,123 and ideal negation-quotient rho takes
about 1,345,735,808 group steps in expectation under a random-walk
model. This historical query bound would leave at most about 195
notional operation units per call for a total budget of exactly
p^(1/3) such units, or about 199,157 rho-step equivalents per call
merely to beat that ideal
rho count. Both budgets must also pay setup, relation handling, matrix
work and final recovery. They are dimensional benchmarks, not measured
time comparisons; field operations, pair inspections and group steps
have different costs. In particular, the q^(4/3)≈10,321 reference is
only an asymptotic target for the missing oracle, not its observed cost.
[pcc:unverified]

For a random good scaling, the written coverage lower bound δ≈2.18·10^−15
allows a capped round of up to 2(q+1)/δ≈9.40·10^17 oracle calls when
rows use at most q canonical x columns. This is a very loose proof cap,
not an observed number. A complete exact O(q^(4/3)) seven-sum oracle
including misses has not been implemented or proved for this selector.
PR #5275 supplies a subquadratic target-specialized pair-query
primitive through depth six, but reports it 245–298 times slower than
the direct batched scan at depth six and stops before m=7.
[pcc:unverified]

Kaarelson v2 separately claims p^(2/7+o(1)) end-to-end for a SHORT
INTERVAL x predicate and a Boolean counting engine. It does not prove
that engine's rate for the Dickson selector. Its current formalization
leaves the complete ECDLP assembly and coverage as paper arguments;
no finite P-61 oracle time or matched complete attack is reported.
Therefore neither that claim nor the present Dickson reduction
establishes a measured M61-1 end-to-end speed or a practical gain.
[pcc:unverified]

The short-interval Theorem 1, if accepted, already gives an asymptotic
O(p^(1/3)) route for m=7 by taking its exponent slack 1/21; P-61 meets
its floor(p^(1/7))>=300 hypothesis with floor(p^(1/7))=420. The route
does not use Dickson roots and has no explicit finite running-time
constant at L=61. A literal attempt to add the Dickson predicate to
the paper's §3.1 Boolean network needs k=log2(q) modular squares per
leaf. Equations (1)-(2) and Lemma 3.2(S3) give at least 16mk(L+2)
extra unclustered shared bits and 8mk(L+2) extra held bits for its
same multiplication gadgets. Under the paper's product-setting
clustering, gP is at least the latter, or Ω(mL²) when q≈p^(1/7),
outside the proved O(mL) condition. For m=7,q=1024,L=61, the 70
extra gadget terms contribute 151,900 shared and 77,280 held bits.
This only rejects that literal transfer, not every possible Dickson
network or a cheap direct test of D_q at a known x. Any alternate
network must certify its count for empty targets and every prefix,
then bound U,gP,B and local evaluation cost before an oracle rate can
be inferred. [pcc:unverified]

## Sources and reproducibility

Kaarelson v2, Sections 3–6 and 10–11:
https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf
Xylouris, Acta Arithmetica 150 (2011), Theorem 1.1:
https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions
Canonical P-61 curve identity:
https://github.com/isogeny-labs/crypto/blob/main/docs/curves/testbed/testbed.json
Related native pair-query prior art:
https://github.com/isogeny-labs/crypto/pull/5275
Native finite replay in this PR: `p61_audit.rs`, `p61_bounds.cpp`,
`pair_spectrum.json`, and `coverage_bound.json`. The original Python
scratch exploration is not a repository research implementation.

Every new mathematical and finite conclusion in this note is
[pcc:unverified]. No `PCC-*` identifier is minted.
