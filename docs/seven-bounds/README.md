# Seven-letter gaps have two different extremal families

Let G be finite abelian of order n. On a seven-element subset, group all
unordered triples with repetition by their sum. The profile of a fiber
counts all-distinct, doubled and constant triples. Rank is the rational
rank of the letter-count rows in common letter order. A gap is an
unordered pair of targets with equal profiles and different ranks.

Let Aⱼ count alphabets with exactly j gaps. Write A = ∑ Aⱼ over j ≥ 1
and W = ∑ j Aⱼ. We study the growth rates D = A/n⁵ and P = W/n⁵.

**Theorem.** The sharp bounds are **D < 1/162** and **P < 1/64**.
Neither supremum is attained. For a sequence of finite abelian groups,

* D tends to 1/162 exactly when the groups eventually have the form
  C₉ × C₃^r with r tending to infinity.
* P tends to 1/64 exactly when they eventually have the form
  C₄ × C₂^r with r tending to infinity.

In the first family asymptotically all positive alphabets have one gap.
In the second every positive alphabet has three. These conclusions use
the exact counting theorem of [#8186](https://github.com/isogeny-labs/crypto/pull/8186).

## Stability and finite exceptions

In these statements r ≥ 0 unless indicated.

| Quantity | Families removed | Sharp upper endpoint | Attainment |
| --- | --- | --- | --- |
| D | C₉ × C₃^r | 3/512 | Approached along C₂² × C₃^r |
| D | Also C₂² × C₃^r | 1/192 | Approached along C₄ × C₂^r |
| P | C₄ × C₂^r | 130/19683 | Only C₃ × C₉ |

The first two endpoints are strict. Outside C₄ × C₂^r the only groups
with P ≥ 1/162 are listed below, in decreasing order. The first two
are close enough that rounding can obscure the difference.

| G | A | W | P |
| --- | ---: | ---: | ---: |
| C₃ × C₉ | 39852 | 94770 | 130/19683 |
| C₄² | 3840 | 6912 | 27/4096 |
| C₁₃ | 1170 | 2340 | 180/28561 |

Within the two extremal families the exact deficits are

    C₉ × C₃^r, x = 3^r
    1/162 − D = (1296x² − 3501x + 2448)/(6 · 9⁴ x³)

    C₄ × C₂^r, x = 2^r
    1/64 − P = (7x² − 14x + 8)/(64 x³).

Thus n times the respective deficit tends to 8/27 and 7/16.
The uniform gaps outside the families and the positive deficits at
each fixed r prove both directions of the sequence statements.

## Complete joint limit spectrum

As n tends to infinity the possible limits of (D,P) are the origin
and the following two sets.

1. For each positive integer k, the point (u,3u) with
   u = (k−1)/(12k⁴).
2. For each positive integer h, the point (v,v) with
   v = (2 + B(h−3))/(4h⁴). For odd h take B = 1. For even h take
   B = 2^j for any 1 ≤ j ≤ v₂(h), the exponent of two in h.

These formulas specify the positive multiplicity bins as well.
At a nonzero first-type limit only A₃/n⁵ survives and tends to u.
At a nonzero second-type limit only A₁/n⁵ survives and tends to v.
All positive bins tend to zero at the origin.

### Extracting the leading terms

Let H(d) = |G[d]| be the number of elements killed by d, with H(0) = n.
Write B = H(2), T = H(3), k = n/B and h = n/T. We have H(6) = BT
and BT divides n, so kh ≥ n. For cyclic factors of orders dᵢ,
H(d) = ∏ gcd(d,dᵢ).

The [coefficient table](coeff.txt) from #8186 gives Aⱼ/n⁵ by summing
the products in column j with weights cⱼ/(5040 j n⁴). Each cyclic
factor Cd contributes H(d), each Z contributes n and the trivial
group contributes one. Only five products have four factors.

| Product | Bin | Weight before division by n⁴ |
| --- | ---: | ---: |
| T⁴ | 1 | 1/2 |
| T³ H(6) | 1 | −3/4 |
| T² H(6) n | 1 | 1/4 |
| B⁴ | 3 | −1/12 |
| B³ n | 3 | 1/12 |

Hence the four-factor terms contribute exactly v to D and P from
bin one and u to D and 3u to P from bin three. Since H(d) ≤ n, the
sum of the absolute residuals weighted by multiplicity is at most

    83/n + 985/n² + 3246/n³ + 236/n⁴.

This follows by summing absolute coefficients divided by 5040 by
factor count and rounding each sum up. For sharper one-sided estimates
combine columns within each row before retaining only positive terms.
The ceilings from [bounds.txt](bounds.txt) give

    D ≤ u + v + 24/n + 174/n² + 381/n³ + 4/n⁴,
    P ≤ 3u + v + 28/n + 251/n² + 381/n³ + 27/n⁴.

### Why every limit occurs

Since B divides h, v tends to zero if h diverges. Similarly u tends to
zero if k diverges. For a positive limit one of h,k must stay bounded
on a subsequence. Pass to a constant value there, also fixing B when h
is fixed. The other index diverges by kh ≥ n. This gives exactly the
listed alternatives. The two rays meet only at zero, so the bin limits
hold along the entire convergent sequence.

For fixed k = 2^a q with q odd, take C_{2^(a+1)} × C_q × C₂^r.
For fixed h = 2^a 3^b q with gcd(q,6) = 1, take C_{3^(b+1)} × C_q × C₃^r
and, when a > 0, include C_{2^(a−j+1)} × C₂^(j−1). Let r grow in
each construction. These give the specified indices and B in the
second construction. Cyclic groups of increasing prime order give zero.

## Proof of the global bounds

### The four special families

The cases k = 2, h = 3, (h,B) = (4,4), and k = 3 force, respectively,
the four families in this table by primary decomposition. For instance
n/T = 3 means that the group is a 3-group with exactly one factor of
order nine and all other nontrivial factors of order three. The table
lists polynomial coefficients in **ascending** powers of x for 6A/n
and 6W/n. Here x is the order of the indicated elementary factor.

| G | x | 6A/n | 6W/n |
| --- | --- | --- | --- |
| C₄ × C₂^r | 2^r | 0, −64, 112, −56, 8 | 0, −192, 336, −168, 24 |
| C₉ × C₃^r | 3^r | 0, −2448, 3501, −1296, 243 | 0, −3024, 3591, −810, 243 |
| C₂² × C₃^r | 3^r | 522, −831, 381, −81, 9 | 378, −531, 189, −45, 9 |
| C₃ × C₂^r | 2^r | −128, 216, −98, 9, 1 | −48, 60, 0, −15, 3 |

These are symbolic substitutions in the finite table. For a base group
K times C_p^r, replace H(d) by |K[d]| times x if p divides d and by
|K[d]| otherwise. This includes d = 0. In the first family substitution
in the individual columns leaves only bin three, with
A₃/n = 4x(x−1)(x−2)(x−4)/3.

The first two rows give the displayed deficit formulas. Both quadratics
there are positive by their negative discriminants. For P in the second
row the correction to the leading coefficient has sign that of
−3024 + 3591x − 810x². This is positive at x = 3, negative at x = 1
and negative for x ≥ 9. In the third row both lower-degree remainders
are negative at 1 and 3 and negative for x ≥ 9 by pairing the cubic
with the quadratic and the linear term with the constant. Thus both
rates are strictly below 3/512. In the last row P is below 1/162
since −48 + 60x − 15x³ is negative at one and for x ≥ 2.
For D the polynomial is less than (486/192)x⁴ by checking 1,2,4
and using 9x³ ≤ (9/8)x⁴ for x ≥ 8 with the remaining quadratic
negative. These inequalities cover all four families.

### Remaining large orders

Outside these families k is one or at least four, hence 3u ≤ 3/1024.
For h = 1,2 the value v is zero. For h = 4 the remaining case has
B = 2, giving v = 1/256. For h = 5 use B = 1. For h ≥ 6,
v ≤ (h−1)(h−2)/(4h⁴), decreasing from 5/1296. Thus v ≤ 1/256.

At n ≥ 32768 at least one index is ≥ 182. Its contribution to either
rate is at most 1/(4 · 182²), since B ≤ h. The other contribution
is at most 1/256. Even the larger one-sided remainder gives

    1/256 + 1/(4 · 182²) + 28/n + 251/n² + 381/n³ + 27/n⁴ < 1/192.

### Finite range and reproduction

Run `sh replay.sh` here with GCC supporting C++17, signed 128-bit
integers and undefined-behavior sanitization. It compares against all
three stored reports. No external math library is needed.

* [bounds.cpp](bounds.cpp) lists all 73,579 invariant-factor chains of
  product below 32768, including the empty chain. Every extension
  appends a multiple of the last order. It checks the remaining groups
  against D ≥ 1/192 and P ≥ 1/162 using integer comparisons after
  clearing denominators. [bounds.txt](bounds.txt) shows no D hits and
  exactly C₄² and C₁₃ for P. The family counts are in table order.
* [audit.cpp](audit.cpp) independently partitions each prime exponent
  into nonincreasing parts, computes kernel sizes by divisibility at
  successive prime powers, then evaluates each multiplicity separately.
  It checks the sharp bounds on all groups in the finite range and
  prints the three exceptions outside k = 2 in [audit.txt](audit.txt).
  Both range checks depend on the coefficient theorem from #8186.
* [direct.cpp](direct.cpp) uses no coefficient table. It enumerates
  alphabets containing zero, groups all 84 triples by sum, packs profiles
  in base 128 and computes ranks by fraction-free elimination. Fewer
  than three distinct equal-mass rows cannot have a rank ambiguity.
  Marking one letter gives the multiplier n/7. [direct.txt](direct.txt)
  gives A₀ through A₈ and W for all three exceptions and representatives
  of the special families.

The finite checks certify the stated ranges. The infinite conclusions
use the polynomial identities and uniform bounds above.
