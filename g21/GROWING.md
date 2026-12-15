# Uniformity when the number of positions grows

Use facts 1–4 of [the theorem](THEOREM.md). This proof works for arbitrary row coefficients in a field, provided each row has exactly m nonzero coordinates and the four probabilistic hypotheses hold. It does not use independence of the rows of a given draw. We prove the large-arity part of (1) for m≥64. The cutoff is for the numerical inequalities below.

Write δ=B/n, with 1≤B, δ sufficiently small, and m²≤n. Set J=δ^(−1/2) in this proof only. Pay the dictionary cap separately. By Markov and (3) of the theorem, outside an event of probability at most C₀/J+64 C₁δ we have

    Σ_i K_i² ≤ JB,              Σ_i H_i < m²/64.                (5)

All uses of (5) are deterministic implications. In probability estimates on disjoint sets of tags, impose only the local tests specified below. In particular, never condition the independent blocks jointly on (5).

Suppose a dependence exists. Retain exactly the rows whose multipliers are nonzero and call the k tags they use active. In one active tag with h retained rows, let b_i be the sum of the overlap sizes of row i with the other retained rows of that tag. The minimum b_i is at most the average. Cauchy–Schwarz bounds this average by √(h(h−1) H_tag)/h<m/8, also for h=1 by taking b₁=0. Choose such a representative in each active tag. It has more than 7m/8 **private points**, which here means points in no other retained row of its own tag. Each private point must occur in another active tag because its coefficient times its row multiplier is nonzero. In particular k≥2.

## A cut observation

In a set of tags, suppose h representatives each have at least a points also covered by other tags of this set. Use the full blocks to define the covering sets. Then there are disjoint sets of test and covering tags with at least h/4 test tags, each having a row with at least a/2 points in the covering union. To prove this, designate one other owner for each such point and give tags independent fair colors. A representative is on the test side with probability 1/2. Given this, by color symmetry at least half its designated points have owners on the opposite side with probability at least 1/2. This uses no independence between owners. Take a coloring reaching the expectation and discard unsuccessful tests. There are at most 3^k choices for test, covering and unused roles on k tags.

Below, thresholds on integer counts are rounded up. We use binom(m,a)≤2^m. For a fraction z≤1 of the columns, the cost of a row hitting at least θm of them in a fresh block is at most D 2^m z^(θm) by (2) of the theorem. Each test tag only has to contain some such row, so no enumeration of the other rows or their multipliers is required. Take D≥1 by enlarging the bound if necessary.

## Few active tags

Suppose 2≤k≤B/m². Apply the cut observation to all active tags with a=m/2. At least k/4 tests must hit the covering union in m/4 points each. Under (5) that union contains at most m√(kJB) points by Cauchy–Schwarz. For a fixed assignment of roles expose the covering tags and discard the event if the union is larger. The test blocks are still independent conditional on the seed and the exposed blocks. Set y=B/k≥m². Union over all choices of k tags and roles to bound the probability for this k by

    (3e y)^k [D 2^m (m δ^(3/4)/√y)^(m/4)]^(k/4).              (6)

The individual probability bound is below one for sufficiently small δ uniformly in m. The k-th root is maximized at y=m² since the power of y is 1−m/32≤0. Thus it is at most

    3e m² D^(1/4) 2^(m/4) δ^(3m/64).

For m≥64 and sufficiently small δ this is O(δ³) uniformly, for example by absorbing m² into a fixed exponential in m. Sum geometrically from k=2. This step covers even a handful of active tags in a very large pool of draws, where a union bound using the span of all other tags would be too expensive.

## Many active tags

Suppose k>B/m². Take

    s=max(1,floor(B/(2m²))).

Then 2s≤k and B/s≤4m². Let T be s active tags with smallest **full** block sizes K_i, breaking ties arbitrarily. Put j=max_{i∈T} K_i. At least k−s+1 active tags have size at least j. Thus

    1≤j≤√(JB/(k−s+1))≤√(2J) m,       j≤√(JB).
    m s j/n ≤ 2δ^(1/4).                                      (7)

For the second line, when B≥m² use s≤B/m² and the first upper bound on j, giving √2 δ^(3/4). Otherwise s=1 and use m≤√n with the second upper bound.

For every **fixed** candidate T and j, expose only the tags outside T. Let U be the span of all their rows in blocks of size at least j. Every active row outside T is included for the chosen T,j. By (5),

    d=dim U ≤ Σ_{i outside T, K_i≥j} K_i ≤ JB/j.

Discard candidates violating this dimension limit. For a dependence the partial sum v of the retained rows of T with their nonzero multipliers belongs to U by cancellation. Moreover |supp v|≤smj. Both the unknown active tags and the multipliers disappear from the subsequent union bound. We use two cases.

### Many intersections inside T

If at least s/2 representatives have at least m/4 points also present in other full blocks of T, apply the cut observation within T. There are at least s/8 test tags each hitting the covering union in at least m/8 points. If s=1 this case is impossible. Otherwise s≤B/m² and the covering union has size at most m√(sJB)≤n δ^(3/4). As in (6), test against the exposed covering tags, charging

    (12e m²)^s [D 2^m δ^(3m/32)]^(s/8).                       (8)

This includes binom(B,s) and the choice of roles. No union over j is needed. The s-th root is bounded by a fixed exponential in m times δ^(3m/256). Since m≥64 the exponent is at least 3/4. This contribution is O(√δ) for sufficiently small δ uniformly in m,s.

### Many surviving coordinates

Otherwise at least h=ceil(s/2) representatives each have at least a=ceil(m/2) points in supp v. Indeed they lose fewer than m/8 points to their own tag and fewer than m/4 to other tags of T. At every remaining point there is just one nonzero term in v. This implication works in the actual field and does not require generic coefficients. In particular v≠0 in this case.

For a fixed ordinary subspace U of dimension d, let R be a sample of coordinates, each included independently with probability p=1/(2j). Define

    W_R = {i : the coordinate functional i on U is outside the span
                 of the coordinate functionals indexed by R}.

Every vector in U vanishing on R is supported in W_R. For any integer l≥1,

    (E |W_R|^l)^(1/l) ≤ (2/p)(d+l).                             (9)

To see this, process the columns of a basis matrix of U in fixed order. At a column outside the span of the already sampled columns, run a fresh Bernoulli(p) trial. Every success increases rank by one. Inside the span the coin can be ignored. Every element of W_R was outside at its turn. If |W_R|≥u for integer u, the first u trials have at most d successes, extending the independent coin sequence beyond the scan if necessary. For X binomial with parameters u,p, applying Markov to exp(−X) gives

    Pr[|W_R|≥u] ≤ Pr[X≤d] ≤ exp(d−pu/2).

This also bounds the strict upper tail at real u by rounding up. Consequently |W_R| is stochastically bounded by (2/p)(d+Z) with Z exponential of mean one. The triangle inequality in L^l and (l!)^(1/l)≤l prove (9). [Finite checks](sample.py) compare the column scan's bound with exact closure and the supports of all vectors vanishing on the sample.

The sample is a proof device. If qualifying rows and v exist, fix one such witness before taking R. With probability at least

    (1−1/(2j))^(smj) ≥ 2^(−sm)

the sample avoids its entire support, by Bernoulli's inequality. In this event the h tags each have a row with at least a points in W_R. In the opposite order of exposure, given U and the sample, the tags in T remain independent. For any h specified test tags apply (2) and then (9) with l=ah≤ms. For a fixed T,j, the probability of this case is at most

    2^(sm) 2^s (D 2^m)^h [4j(d+l)/n]^l.                        (10)

The factor 2^s allows any h of the s tags. The argument first charges the sample avoidance and then drops the condition that a qualifying v exists. It would be invalid to declare W_R independent of a sample selected for avoiding v.

We have 4j(d+l)/n ≤ 4(Jδ+2δ^(1/4))≤12δ^(1/4) by (7). Use l≥ms/4, h≤s, at most (4e m²)^s choices for T and at most √2 m δ^(−1/4) choices for j. For sufficiently small δ the total is bounded by

    √2 m δ^(−1/4) [4e m² 2^(2m+1) D 12^(m/4) δ^(m/16)]^s.     (11)

This is O(√δ) uniformly since m≥64 and s≥1. For example, separate the first 64 positions in the exponential and choose δ small enough that every further position costs a fixed ratio below one, absorbing the polynomial factors. There is no sum over k in (8) or (11). All large k imply one of the same tests on s tags.

## Conclusion

Combining (5), (6), (8) and (11) yields O(√δ) in addition to the size cap failure probability. Together with the bounded-arity walk this proves [the assertion](THEOREM.md) for all lengths and all allowed arities. The cut and coordinate sample are used for existence bounds only. There is no algorithmic requirement to guess a circuit, enumerate test sets or collect independent samples of the dictionary.

### Explicit uniformity check

At the construction threshold take D≤10 for all sufficiently large A. For example, take δ≤2^(−2048). This choice only illustrates the asymptotic estimates. In (6) after maximizing over y, the k-th root is at most 2^(8m) δ^(3m/64). In (8) the s-th root is at most 2^(8m) δ^(3m/256). In (11) absorb √2 m inside the s-th power to obtain at most δ^(−1/4) [2^(8m) δ^(m/16)]^s. The elementary bounds m³≤2^m for m≥64, e<3 and D≤10 suffice for all three prefactors. Use 2^8≤δ^(−1/256). The resulting exponents are at least 2 per k in (6), 1/2 per s in (8), and 1/2 after the outside factor in (11). The very small sufficient δ has no claimed numerical significance. [Exact checks](budget.py) cover these prefactors through m=1024. [Separate checks](cuts.py) cover the rounding at the split.
