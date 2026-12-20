# How often does a large surviving Selmer bound come from rank zero?

Use the [mixed-depth family](../mixed-depth/README.md) with k≥1
and the same local conditions, including even parity. Take signed
squarefree twists with H < |d| ≤ 2H, for sufficiently large integer H.
For even r≥2 and n≥1 put

    b = r(r−1)/2,    Q = 2^(−nb),    δ = exp(−c √(log log log H)).

The constant c>0 depends on the fixed family as in
[Smith II, Theorem 2.14](https://arxiv.org/pdf/2207.05143#page=10).
Require 100δ ≤ Q. Call a twist a survivor if its 2^n-Selmer rank
bound is at least r, so that the preceding bounds are too.

**Arithmetic claim for review.** Among survivors at least 95/98
have rank zero, finite 2-primary Sha and dim Sha[3] ≥ k. More precisely,
the fraction of the entire interval pool that survives and eventually
has Selmer bound zero lies between 19Q/20 and 41Q/20. For fixed n,r
the proportion of survivors reaching zero tends to one. This includes
all later drops. The [earlier estimate](../growing-depth/README.md)
also specifies the first n entries and the exact next drop. The larger
event here gives a stronger lower bound. [pcc:unverified]

## A concrete transition law in Lean

The [previous proof](../growing-depth/Growing.lean) left the tuple
moment as a hypothesis on the kernel and assumed convergence of the
tails. [Border.lean](Border.lean) constructs the kernel and proves both
properties. The final twoSided theorem only takes a positive half
threshold m and a natural index D, where r=2m and n=D+1. [pcc:unverified]

Border an alternating binary matrix of nullity j by a random column,
its transpose and a zero corner. The column annihilates the radical
with probability 2^(−j). In that case it lies in the image and a
basis change clears the border, increasing nullity by one. Otherwise
it pairs with a radical vector and raises rank by two, so nullity
decreases by one. To see this directly, a kernel vector with last
coordinate one would put the column in the image. With last coordinate
zero it must lie in the old radical and annihilate the column.
Successive independent borders give a uniform alternating matrix.
This identification is on paper. The recurrence itself is the Lean
definition step, including zero probability of moving down at j=0.

Set fₖ(j)=∏_{i<k}(2ʲ−2ⁱ). In this subsection k is a moment index.
Write L for the one-border expectation operator. Polynomial algebra gives

    L fₖ₊₁ = 2^(−k−1) fₖ₊₁ + (2^(k+1)−1) fₖ.

Indeed, for Pₖ(X)=∏_{i<k}(X−2ⁱ) one has
Pₖ₊₁(2X)=(2X−1)2ᵏ Pₖ(X). The downward term uses
(X−1)Pₖ₊₁(X/2)=2^(−k−1)Pₖ₊₂(X). At X=1 the term vanishes.
Induction from the empty matrix now yields

    E fₖ(nullity at size s) = 2^(k(k+1)/2) Pₖ(2ˢ) / 2^(sk).

Taking k=r−1 and normalizing supplies the exact input Kernel.moment.
This derivation is independent of the tuple double count.

## A two-sided estimate without an initial-law assumption

Applying the earlier contraction to this kernel gives survival probability
at most 2Q from any finite even starting dimension. Survival means
remaining at least r after n full random-matrix transitions.

A function nondecreasing along each parity stays so after a border.
The largest state reachable from j is the smallest reachable from
j+2. Consequently adding two borders cannot decrease the expected
value of such a function, starting at the empty matrix. Induction on
the number of full transitions gives monotonicity in the initial even
dimension. At dimension r the all-zero alternating matrix preserves
the dimension with probability 2^(−b). Repeating n times gives Q.
The increasing finite-start probabilities therefore have a limit
between Q and 2Q. The proof uses no asymptotic estimate for individual
matrix probabilities. [pcc:unverified]

## Applying the limit to twists

[Smith II, Case 2.13](https://arxiv.org/pdf/2207.05143#page=9)
defines the even initial law by entrywise limits of the alternating
nullity rows from even sizes. These probability rows converge in total
variation to the probability law, by truncation at a finite state.
Equivalently, tightness follows from the uniform bound at one step
as r increases. The remaining n−1 transitions are the same in both
models. Thus the limiting tail p constructed in Lean is the theoretical
survival probability. The identification holds separately for every
n,r, with no need to interchange variable depths and a matrix-size limit.

A nonincreasing even sequence that never vanishes survives threshold
two at every level. Its theoretical event has mass at most 2·2^(−n)
for every n, hence zero. Therefore survival followed by eventual zero
also has probability p. The total error in Smith's theorem applies to
this event and to the event of never vanishing. The hypotheses on the
curve, twist height and local vector are checked on paper in the
[original specialization](../mixed-depth/README.md#distribution-within-the-same-local-family).

Write A and B for pool sizes up to H and 2H. Eventually 3A≤2B.
Let G count survivors in the interval reaching zero at some later level.
Subtracting the two endpoint counts for this event yields

    |G−(B−A)p| ≤ δ(B+A) ≤ 5δ(B−A).

Since Q ≤ p ≤ 2Q this gives the two constants above. For the remaining
survivors J a single cumulative estimate suffices,

    J ≤ Bδ ≤ 3(B−A)δ ≤ 3(B−A)Q/100.

Thus 95(G+J) ≤ 98G. In fact J/(G+J) ≤ 3δ/(Q−5δ), which tends to
zero whenever δ/Q tends to zero. Kummer and the
[Selmer tower argument](../selmer-tower/README.md) give rank zero
and finite 2-primary Sha on G. The 3-isogeny estimate holds throughout
the same rank-zero family. None of this excludes high rational rank
in the exceptional set, so the uniform rank question remains open.
[pcc:unverified]

## Verification record

The namespace is EllipticRank.Border in [Border.lean](Border.lean).
The [audit](verification.log) checks 28 theorems and 10 definitions.

| Declarations | Scope |
|---|---|
| step, avg, poly, tuples, next, shift, stepTuple | Recurrence and polynomial identity. |
| linear, ones, tri, triNext, moment | Exact expectations from the empty matrix. |
| positive, agree, weighted, hit, P, spectrum | Positivity, parity support and finite transition rows. |
| weightPoly, normalized, fullMoment, kernel, bound | Concrete construction of Growing.Kernel and finite upper bound. |
| stepOrder, avgOrder, tails, monotone, probability, convergence, limitingBound | Limit through even starting dimensions. |
| top, diagonal, tailPos, survive, twoSided | Exact diagonal and matching lower bound. |
| permanent, shellRank, share | Zero mass criterion, interval arithmetic and conditional share under the displayed count hypotheses. |

The link to alternating matrices, the arithmetic inputs and the
interpretation of the real inequalities as empirical counts are
outside Lean. [Independent controls](controls.py) compare the recurrence
at sizes 0 to 32 with the orbit count. For nullity j at size s, the
stabilizer has size |GL(j,2)|·|Sp(s−j,2)|·2^(j(s−j)) when s−j is
even. The test also checks 1,122 moments and 2,176 finite tail bounds.
Halving the probability of moving up at positive nullity changes
every row from size two onward. [pcc:unverified]

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
