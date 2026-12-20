# How accurate can a distribution of complete Selmer profiles be?

Take N equally weighted observations of complete, nonincreasing even
Selmer rank profiles. Let D be the sum over all profiles of the absolute
differences between empirical and model probabilities, with the even
alternating law of [Smith II, Case 2.13 and Theorem 2.14](https://arxiv.org/pdf/2207.05143#page=10).
For every fixed nonnegative integer d there is a positive constant c(d)
such that, for all sufficiently large N,

    D ≥ c(d) (log₂ N)^d / N.

This is a lower bound on the error of **every** empirical sample.
It already comes from profiles ending at zero. It applies even if all
observations were chosen to approximate the model as closely as possible.
The finite inequality is in Lean. The passage to this asymptotic
form and the identification with Smith's profiles are given below.
[pcc:unverified]

## Why this matters for rank over Q

In the even model, the probability of staying positive forever is
zero by [Border.permanent](../border-moment/Border.lean). A positive
Mordell–Weil rank would keep all the Selmer upper bounds positive.
A single such observation contributes at least 1/N to this event.
For probability distributions the error on any one event is at most
D/2. To exclude even one occurrence using just this estimate would
require an upper bound strictly below 2/N for D. The lower bound
above with d = 1 eventually precludes this. The same issue arises
for the event of staying above any fixed positive cap. [pcc:unverified]

This obstruction concerns a particular proof strategy. A one-sided
estimate specific to the event, an arithmetic argument on individual
curves, or additional restrictions on where exceptions can occur
could give information that the global estimate loses. No exceptional
curve is constructed. Uniform boundedness of rank over Q remains open.
The [previous arithmetic application](../mixed-depth/README.md)
still depends on external results for its local conditions and the
interpretation of the ranks. The discrepancy argument uses no
arithmetic equidistribution theorem.

## Finite inequality

Use half-ranks. Write P(i,j) for the probability of nullity 2j in
size 2i and law(m) for the [limiting initial probability](../initial-law/README.md).
Choose a fixed m ≥ d+1 of positive probability. Such m exist for every
d by the positive limiting tail and its decomposition into atoms.
Let

    b = law(m) ∏_{j=1}^m P(j,j−1),
    w(j) = (2j)(2j−1)/2,    S = ∑_{j=2}^{d+1} w(j).

Every downward factor is positive, so 0 < b ≤ 1. Start at m and
visit every lower state in succession down to zero, allowing waits.
A wait at j contributes P(j,j) = 2^(−w(j)). At zero the profile
continues with zeros forever with probability one.

Choose n and L so that 2^n ≤ 2N, N ≤ 2^n and SL ≤ n. At each
state j from 2 through d+1 insert xⱼ waits, independently chosen
from 0 through L. At state 1 insert

    n + 1 − ∑_{j=2}^{d+1} w(j) xⱼ

waits. There are no other positive-state waits. The last expression
is positive and w(1) = 1. Every profile therefore has probability
p = b / 2^(n+1). Its expected count Np lies between b/4 and 1/2.
Every nonnegative integer count differs from Np by at least b/4.
The wait counts distinguish all (L+1)^d profiles. Summing their
absolute errors gives

    N D ≥ (L+1)^d b / 4.

[Discrepancy.obstruction](Discrepancy.lean) proves the count inequality
for this box with any integer count function on the wait vectors.
To apply it, assign each vector the observed count of its corresponding
complete profile. The length of the block at j is one plus its wait
count, so the profile recovers the vector at fixed m. The sum defining
D includes all these distinct profiles and the other terms are
nonnegative. This last comparison is on paper. [pcc:unverified]

Take n = ⌈log₂ N⌉. For d ≥ 1 use L = ⌊n/S⌋, so L+1 ≥ (log₂ N)/S
and c(d) = b/(4 S^d) works. For d = 0 take L = 0 and c(0) = b/4.
The constants depend on d. This gives no estimate uniform in d.
Taking d one larger than any proposed fixed logarithmic exponent also
rules out a global error of that order divided by N. [pcc:unverified]

## Proof record

All declarations are in `EllipticRank.Discrepancy` in
[Discrepancy.lean](Discrepancy.lean). See the [axiom report](verification.log).

| Declarations | Hypotheses and result |
| --- | --- |
| largeStart, upper, down | Any d admits a start above d. All transition probabilities are at most one and each unit drop has positive probability. |
| base, start | For any d choose m ≥ d+1 with base in (0,1]. |
| weight, Box, scale, cost, fits | SL ≤ n bounds every weighted wait sum by n. |
| path, delay, equalMass | Exact product and diagonal probabilities give common mass under SL ≤ n. The profile interpretation uses m ≥ d+1. |
| repeats, distinct | At fixed n the wait vector determines the box point. |
| rounding, obstruction | Integral counts and the three inequalities on n,L,N give the displayed finite lower bound on the selected sum. |

[Independent tests](controls.py) expand the profiles into lists of
actual dimensions and multiply transition probabilities from binary
matrix orbit counts. They condition on the chosen starting state and
test the rounding step separately over 64 weights. Shortening the last
plateau doubles the corresponding mass. Allowing fractional counts
invalidates the bound. The tests use exact fractions.

Run with a built checkout of the pinned Mathlib revision.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
