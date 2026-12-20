# Does the limiting nullity distribution lose mass?

No. Take a uniformly random binary alternating matrix of size 2i. Write
J for half its nullity and Mᵢ(f) for the mean of f(J). For any function
from the natural numbers to [0,1] and i ≤ k, the following bounds hold.

    Rᵢ = (2/3) 4^(−i)
    |Mᵢ(f) − Mₖ(f)| ≤ Rᵢ − Rₖ
    |Mᵢ(f) − ∑ⱼ law(j) f(j)| ≤ Rᵢ

Here law(j) is the entrywise limit of the probabilities of J = j.
Taking f to be any event indicator bounds total variation. Taking f
constant one gives total mass one. Sizes zero and two attain the first
bound for the event J = 0. This establishes sharpness of the coefficient
for the finite comparison. [pcc:unverified]

## Proof

[Forms](../alternating-forms/Forms.lean) identifies the probabilities
with the finite kernel in [Border](../border-moment/Border.lean).
For nullity s the number of nonzero radical vectors is 2^s − 1. Its
mean at size 2i is 2 − 3Rᵢ by the first tuple moment. Increasing s by
two increases that count by at least three. Hence both functions

    2^s − 1 ± 3 f(⌊s/2⌋)

are nondecreasing within each parity class. Border.avgOrder transfers
these inequalities to expectations as the size grows by two. Subtract
the known first moments to get the finite comparison. Completeness of
the reals gives the limit and the error estimate. [pcc:unverified]

For the truncation of f to j < N the limiting mean is a finite sum
of limiting probabilities times f(j). At N = i+1 truncation leaves
the size 2i mean unchanged. The two limiting means thus differ by at
most 2Rᵢ, which tends to zero. This justifies the infinite sum even
for functions with infinite support. [pcc:unverified]

## What this gives for rank

[Smith II, Case 2.13 and Theorem 2.14](https://arxiv.org/pdf/2207.05143#page=10)
use an initial distribution and subsequent transitions. In the even
case, start at half-nullity j and let Tₙ(j) be the probability of
remaining at or above m after n further transitions. For m positive,
the [previous tail limit](../border-moment/README.md) is exactly
∑ⱼ law(j) Tₙ(j). Replacing the initial law by size 2i costs at most Rᵢ
for every m and n. The bound is independent of the number of later
transitions. [pcc:unverified]

Suppose two cumulative pools of sizes A ≤ B with 3A ≤ 2B have event
counts x and y. Assume each count differs from its size times the
limiting probability by at most δ times its size, with δ nonnegative.
Then the interval count y−x differs from (B−A) Tₙ₊₁(i) by at most
(5δ + Rᵢ)(B−A). The Lean theorem takes both endpoint estimates as
hypotheses. Applying Smith's arithmetic theorem and checking the
[fixed local conditions](../mixed-depth/README.md) remain external.
This controls proportions. Exceptional twists can still have arbitrarily
large upper bounds, and a large Selmer bound alone supplies no lower
bound on Mordell–Weil rank. Uniform boundedness over Q stays open.
[pcc:unverified]

## Declaration record

All names below are in `EllipticRank.Initial` in [Initial.lean](Initial.lean).
The [audit](verification.log) covers the definitions and theorems.

| Declarations | Inputs and conclusion |
| --- | --- |
| Test, mean, rate, rows | Define unit interval tests, means and errors. Expand any mean as a finite sum. |
| first, tilted | First moment at every size 2i. Monotonicity for tests with coefficient in [−3,3]. |
| budget, vanishes, limit, converges, error | Finite comparison for ordered indices, vanishing rate and convergence with error for tests. |
| atom, law, atomLimit, lawPos | Every fixed half-nullity has a nonnegative limiting probability. |
| cut, cutTest, partialSum, integrate, mass | Truncations of tests, finite and infinite expectations, total mass one. |
| tailTest, later | Tail probabilities are tests and their means add a transition. |
| identify, mixture | Positive m and any n give the limiting probability as a mixture. |
| shell | Same m and n, any i, with the two size and accuracy hypotheses above. |

## Independent checks

[controls.py](controls.py) counts each orbit by dividing the order of
GL(2i,2) by the stabilizer order GL(2j,2) times Sp(2i−2j,2) times
2^((2j)(2i−2j)). It uses exact fractions through size 64. A smaller
coefficient of 1/2 fails at the first pair. Dropping the size-two
atom at J = 1 leaves mass 1/2. These are finite controls. [pcc:unverified]

Run from this directory with the pinned Mathlib checkout and its existing
build cache.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
