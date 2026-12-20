# How long can two-power descent overestimate rank?

Fix k≥1 and the curve and local conditions of the
[mixed-depth family](../mixed-depth/README.md). Count its signed
squarefree twists in H < |d| ≤ 2H with equal weight. Let Rᵢ be the
Selmer rank bound at 2^(i+1), starting at i=0. For an even r≥2 set

    b = r(r−1)/2,     q = 2^(−b),     L(H) = √(log log log H).

**Claim for independent review.** There is a constant c>0 for this
fixed family. For all sufficiently large integer H and all n≥1 and
even r≥2 satisfying

    n b log 2 + log 100 ≤ c L(H),

the following probabilities in that interval satisfy

    q^n / 18 ≤ Pr(rank zero, dim Sha[3] ≥ k,
                   R₀=…=R_{n−1}=r, Rₙ=0)
             ≤ Pr(R_{n−1} ≥ r) ≤ 3 q^n.

The left event forces the 2-primary part of Sha to be (Z/2^n)^r.
This is a lower bound for an exact rank-zero profile and an upper
bound even allowing positive rank. The ratio between the two bounds
is at most 54, independently of r and n. The allowed range depends
on the family. The proof uses [Smith II, Case 2.13 and Theorem 2.14](https://arxiv.org/pdf/2207.05143#page=10).
The Lean statements are conditional on precise inputs below.
[pcc:unverified]

## Consequence for rank bounds

Given any proposed integer cap B≥0 take k>B and an even r>B.
Consider a rule choosing how many initial 2-power bounds to inspect
on each individual twist, possibly using previous answers or other
information. Suppose this number is o(L(|d|)) along this fixed family.
For H large choose n as the largest integer allowed above for that r.
Then every twist in the interval is inspected through at most n levels,
since L(2H)/L(H) tends to one. On at least the stated fraction the
ordinary 3-Selmer bound and every inspected 2-power bound exceed B,
although rank is zero. The assertion concerns the minimum of those
numerical upper bounds. Other information used to prove a sharper
bound is outside this obstruction. [pcc:unverified]

The lower count grows without bound since the pool has size comparable
to H and H exp(−c L(H)) tends to infinity. For fixed k one can also
let both r and n grow, for example at order L(H)^(1/3) with small
enough constants and rounding r down to an even number. The lower
bound at three stays k. Nothing here supplies unbounded rational
ranks or a universal upper bound.

## The upper bound in the alternating chain

Start at any finite even dimension s. At each step replace the
current dimension by the nullity of a uniformly random alternating
binary matrix of that size. All states are even. To bound the chance
of surviving n steps at dimension at least r, set h=r−1 and let

    W(u,s) = 2^(−uh) ∏_{i=0}^{h−1} max(0,2^s−2^i).

The product counts ordered independent h-tuples before normalization.
For s≥h each such tuple lies in the radical with probability
2^(−hs+h(h+1)/2). Indeed extend it to a basis. All free matrix
entries meeting the first h indices must vanish. There are
h(s−h)+h(h−1)/2 of them. Counting surviving tuples gives, for
one transition s→J,

    E W(r,J) = q W(s,s).

For s<h both sides vanish. This finite double count is the input
Kernel.moment. Using h=r−1 makes the exponent exact and gives the
following two estimates.

* W(s,s) ≤ 1. Also W(s,s) ≤ W(r,s) for s≥r. For even s<r both
  weights vanish because s≤r−2. This is the parity step.
* For s≥r, W(r,s) ≥ ∏_{i=0}^{r−2}(1−2^(i−r)) ≥ 1/2, by subtracting
  the sum of the discarded fractions from one.

Thus after the first step the expected weight is at most q and each
further step contracts by at least the factor q in the sense of an
upper bound. The tail is at most 2 q^n. To pass to Smith's initial
law, take the starting dimension to infinity through even values.
The first-step probabilities converge pointwise to that law by
Case 2.13. Since the limiting probabilities sum to one, convergence
holds in total variation by cutting off the tail at a finite state.
Each fixed subsequent transition preserves this convergence. This
identifies the limit input of limitTail. The same numerical upper
bound applies to every r,n in the limiting chain, so no interchange
of a moving depth with this limit is needed. [pcc:unverified]

## The lower bound and the error at both endpoints

Put m=r/2 and D=n−1. In the limiting chain the probability of the
specified sequence is 2·mass(constant,m,D) in
[Depth.lean](../finite-depth/Depth.lean). Its lower bound is q^n/9.
The factor two comes from fixed even parity. The same local
conditions give the 3-isogeny estimate on every rank-zero member
of the pool, as detailed in [the arithmetic argument](../mixed-depth/README.md).

Smith's error bounds the **sum** of absolute discrepancies over all
entire sequences, and hence bounds both event errors by
δ=exp(−c L(H)) at either endpoint H or 2H. Write A,B for the
cumulative pool sizes there. The squarefree sieve gives A/B→1/2.
Eventually 3A≤2B. If x,y are the respective cumulative counts of
an event of theoretical probability p, then

    |(y−x) − (B−A)p| ≤ δ(B+A) ≤ 5δ(B−A).

Apply this separately to the lower profile and the upper tail,
using the same r,n at both endpoints. Since 100δ≤q^n, the loss
is at most q^n/20 in probability. This gives the displayed constants.
Convergence for each fixed profile alone would not justify this step.

## A capped moment

Let T be the number of initial levels with bound at least r, allowing
infinity. Set T=0 outside rank-zero twists with dim Sha[3]≥k.
For any N in the same range, the conditional family above satisfies

    1 + N(1−q)/18 ≤ E q^(−min(T,N)) ≤ 1 + 3N(1−q).

Indeed each level i+1 contributes (1−q)Pr(T≥i+1)/q^(i+1)
for 0≤i<N. At r=2 the left event at level n forces a group of
order 2^(2n). For the whole moment, on the selected rank-zero twists
with finite 2-primary Sha, 2^T equals its exponent, using alternating
duality to pair the largest cyclic factors. The capped estimate does
not require assuming finiteness on all twists.

## Verification record

[Growing.lean](Growing.lean) uses EllipticRank.Growing.
The [log](verification.log) audits fourteen theorems and four
definitions, compiling both imported files from source.

| Declarations | Scope |
|---|---|
| weight, nonneg, small, unitBound, compare, lowerAux, lower | Normalized tuple counts and deterministic estimates. |
| tail, decay, uniform | Finite chain bound under nonnegativity and Kernel.moment. |
| limitTail | Same bound under convergence to the specified limiting tail. |
| Accurate, shellError, shell | Real count inequalities under the endpoint estimates, size ratio and error budget. |
| adaptive | Each qualifying sample defeats any individual cutoff through its last high level, under MixedDepth.Inputs. |
| capped, indicatorCap, critical | Telescoping identity and bounds on the weighted sum under the level inequalities. |

The tuple interpretation and double count, convergence to the initial
law, the arithmetic inputs, the estimate for δ and the translation
between empirical probabilities and finite averages are on paper.
The theorem shell bounds two differences of real counts. Their set
inclusion and rank interpretation use the specified events.
[pcc:unverified]

[Independent tests](controls.py) compare binary elimination through
size six with a second recursion. Bordering an alternating matrix
of nullity j by a random row and column increases nullity by one
with probability 2^(−j) and decreases it otherwise. Exact rational
checks cover 528 tuple moments, 1,632 tail bounds and 1,768 capped
identities. All sixteen odd controls at s=r−1 violate the proposed
weight contraction there. The test also realizes the factor five
with opposite endpoint errors. These controls are finite.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
