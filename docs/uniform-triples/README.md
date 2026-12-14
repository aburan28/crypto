# Uniform finite-order triple-gap bounds

Let G be finite abelian of order N, with 8 ≤ k ≤ N. For each k-subset,
group unordered triples with repetition by sum. Two fibers form a gap
when they have equal counts of all-distinct, doubled and constant triples
but different rational ranks of the multiplicity rows. Let A count
subsets with at least one gap and W count subsets with a distinguished
unordered gap. For either count use the normalization

    F_X = 1152 (k−8)! X / N^(k−2),    X = A or W.

Let M_X(p,H) be the corresponding starred limit from
[#8190](https://github.com/isogeny-labs/crypto/pull/8190) and
[#8191](https://github.com/isogeny-labs/crypto/pull/8191) for a growing
elementary p-factor and fixed remaining group K with pK=H.
The dependence on k is implicit. Define

    h_p = |pG|,    S_X = M_X(2,2G) + M_X(3,3G),
    L = (k)_8 / 1152,    E = (284 k^11/N + 9 k^14/N²) / (6L).

**Finite theorem.** Simultaneously for every such group,

    S_W − 16000 k³/N                 ≤ F_W ≤ S_W + E,
    S_A − 16000 (k³+k⁴)/N − 8000/N  ≤ F_A ≤ S_A + E.

The lower constants are deliberately loose. In particular the uniform
absolute errors are O(k³/N + k⁶/N²) for W and O(k⁴/N + k⁶/N²) for A.
The comparison uses the sum of two computable limits even if G has
no large elementary direct factor. No uniformity in k of an earlier
fixed-k remainder is assumed.

## Sharp envelope and stability

Let B_X=M_X(2,C₂) be the exact winning value given by the binary walk
formula in #8191. Put c_A=4/5 and c_W=40/81. Then

* F_X ≤ B_X + 8000/N + E everywhere.
* Unless G is C₄ × F₂^r, F_X ≤ c_X B_X + 8000/N + E.
* On C₄ × F₂^r the lower bound holds with B_X in place of S_X.

Indeed h₂h₃ ≥ N because G[2] and G[3] intersect trivially. By the
bound M_X(p,H) ≤ 8000/|H|² proved below the larger index contributes
at most 8000/N. Apply #8191 to the other term. The structure theorem
identifies |2G|=2 precisely with the indicated family.

Thus the upper envelope is attained up to o(1) for **k=o(N^(1/4))
for A and k=o(N^(1/3)) for W**, including k ≤ N^δ for any strictly
smaller exponent. This is also relative to B_X since B_A ≥ 3/8
and B_W ≥ 3. In particular any uniform excess over the stated
runner-up fraction forces the winning group eventually. The fractions
are sharp over the full ranges by taking fixed k=8 for A and k=9
for W and the second-place groups in #8191. For growing k the
winning values tend to 3/8 and 3, respectively.

This is an envelope over varying orders. At a given order only the
available group types can compete. For instance at primes N>3 both
indices equal N, and the normalized counts tend to zero in the
respective ranges. For A a universal obstruction is

    F_A ≤ N²/L,

by counting all subsets. This goes to zero above the fourth-root
scale and is already below 3/8 asymptotically at k ~ c N^(1/4)
when c^8 > 3072. So the exponent for matching A cannot increase.
Similarly W has at most binom(N,2) marks per subset and F_W tends
to zero for k much larger than √N. We do not settle the sharp W
transition or the critical-window law for A.

## Plane comparison without a kernel-size assumption

Work with labeled assignments y in G^k. Each contributes 1/(L N^(k−2))
per counted object. For p=2,3 and a plane R in the mass-zero space
of F_p^k, give letter i the pair

    (y_i, e_i mod R) in G × (F_p^k/R).

Reject coincident pairs. Call this the refined assignment. By the
plane formula of [#8188](https://github.com/isogeny-labs/crypto/pull/8188)
with K **equal to G**, the sum over R,y of refined objects with this
same weight is exactly M_X(p,pG). This is an identity for the model,
not an assertion that the finite count already equals the limit.

For a gap take the joint matrix of within-fiber differences, subtracting
one anchor per fiber. We use two facts from #8188. Its rank modulo
each prime is at least two and its third determinantal divisor is
1, 2 or 3. Consequently a refined gap spans its plane modulo p,
and an actual gap of joint rank two modulo p survives in its unique
such refinement. Indeed no row in either fiber splits off. It cannot
have rank two at both primes. This proves the upper comparison for
plane gaps, even for A since an actual subset with a plane gap is
counted at least once. The other marked gaps cost at most E by the
next section.

For the reverse comparison fix a refined assignment and shift its y
coordinates by a uniformly random linear map

    T : F_p^k/R → G[p],    y_i ↦ y_i + T(e_i mod R).

This permutes assignments while preserving every refined equality
and inequality, since pairs with different second coordinates never
coincide. For W carry along the two marked row lists. For A choose one
gap deterministically from the refined partition. A letter collision
or an outside triple joining either selected fiber after projection to
G requires a specified value of T on a nonzero vector. Events with
zero vector are already excluded by the refinement. The union costs
at most

    (binom(k,2)+2 binom(k+2,3)) / |G[p]| ≤ k³ h_p/N.

Every surviving mark projects injectively by uniqueness of its plane.
For A, different planes may still project to one subset. We bound
that extra loss before forgetting the labels.

By [#8189](https://github.com/isogeny-labs/crypto/pull/8189) every
contributing binary plane is generated by indicators of weight two
or four, and every contributing ternary plane by indicators of weight
three. If a second plane for the same p contributes on the shifted
assignment, at least one of its generators lies outside R. Its letter
sum must vanish in G/pG because the plane is spanned by differences
of equal-sum rows. For each of at most k⁴ indicators the shift in
G/pG is uniform on the image of G[p], of size at least N/h_p².
Thus the loss costs at most k⁴ h_p²/N times the refined mass. This
argument may discard every copy at a collision, which suffices for
a lower bound. Between primes discard the smaller projected count,
at most 8000/N. Multiplying by the mass bounds below proves both
lower inequalities. Averaging over shifts is legitimate separately
for each R, including when the displayed probability bounds exceed one.

## Sparse certificates for the residual marks

A remaining gap has joint rank at least three modulo **every** prime
by the determinantal-divisor fact above. A system whose difference
matrix has rank at least j modulo every prime has its first j Smith
factors equal to one. At most N^(k−j) assignments satisfy it.

Order the two lists by increasing rational rank. A rational dependence
in the first uses an all-distinct row ABC with nonzero coefficient
because repeated rows have distinct centers and are independent by
diagonal dominance. For each of A,B,C choose another active row
containing it. These three neighbors are different since distinct
equal-sum triples share at most one occurrence. Order the anchor
letters by index. Call these four rows a star. Set

* s equal to its support size,
* c equal to the smallest support size of a neighbor,
* g equal to the gcd of the 3-minors of the three differences from ABC.

For g positive let d be the sum over primes dividing g of three
minus the modular rank of these differences. Choose a second-list
anchor of support at most c by profile equality. We may specify
its support type in advance using the star, choosing exactly c
unless taking a cheaper anchor below. Append at most d differences
of rows from either list to their respective anchors. For each
deficient prime extend the starting rows to rank three from the
full joint matrix. Taking the union of these choices gives rank
at least three at every prime.

The short enumeration [stars.cpp](stars.cpp) verifies on 272 patterns
that s+c+3d ≤ 12 for g positive. It starts with ABC, inserts the
prescribed touched letter into each neighbor, then fills two sorted
positions. Existing letters may be reused and new ones are named
consecutively in order of appearance. Permuting names within a fresh
pair cannot remove a pattern because subsequent positions try all
old names. The test excludes shared pairs, computes the minors by
expansion and checks all exceptional shapes. The full histogram is
in [stars.txt](stars.txt).

Here is how to save one power in each boundary case.

1. For g=0 the only star is ABC with its three constants. The second
   list has three constants on disjoint labels. Choose two of them.
   The constant differences have rank three away from three. At
   three the ABC difference gives rank one, so add two differences
   as above. The budget is 3+2+6=11. The histogram uses c=2,d=2
   as the costs in this exceptional row.
2. At g=4,s=4,c=2,d=2 the neighbors are AAz, BBz, CCz. All three
   doubles agree and z=A+B+C−2A in G, so 2z=2A. Completeness gives
   zzz. Choose a constant on the second side, reducing c to one.
3. The other equality cases have c=3. If the profile has a repeated
   row, choose a second anchor of form iiz (allow i=z), costing at
   most k² choices. Otherwise all rows are all-distinct. The four
   star rows are independent over the rationals since g is positive.
   Some other active row touches their support, or restriction of the
   dependence to that support would contradict independence.
   * At g=2,s=6,d=1 the checker verifies that no additional
     all-distinct row fits inside the support. A touching row adds
     a fresh unit column, raising the binary rank to three. Use this
     row as the extension. It costs at most 6k² choices.
   * At g=1,s=9,d=0 each neighbor has two private letters. The
     touching row misses at least one private letter of each neighbor
     by cancellation, and contains at least one letter outside ABC.
     Choose a missed private column per neighbor and a non-ABC
     column of the new row. The four differences have a unit
     4-minor, using the first three columns as pivots. This costs
     at most 9k² choices but gains the fourth Smith factor.

For clarity about counting, there are at most k³/6 choices of ABC
and k^(s−3) labelings of the fresh positions. A specified anchor type
costs at most k^c choices. An unrestricted extension, including the
choice of side, costs at most 2 binom(k+2,3) ≤ k³. One may use
exactly d slots by repeating a chosen row if needed. Each certificate
determines both target sums on a given assignment, hence at most one
marked gap. In the g=2,s=6 boundary case the two alternatives cost
at most (1+6)k^11/6 each pattern after including the anchors and
extensions. There are two such patterns. In the g=1,s=9 case the
repeated-anchor alternative costs k^11/6 and the fourth-factor
alternative 9k^14/6. Thus the rank-three budget has at most
272 + 2·6 = 284 units of k^11/6.
Dividing the resulting bound by L N^(k−2) proves the residual estimate E.

## Uniform control of the two model masses

Write h=|H|. It suffices to bound W, since A ≤ W. At h=1 both
vanish. The ternary tail estimates of #8190 bound each per-plane
mass by min(1,(k/h)²), using three specified hits for overlaps
zero and one and two for overlap two. After multiplication by h²
and the three multipliers their sum is at most 5632, by evaluation
of the decreasing bounds at k=8.

In binary, after multiplication by h² but before the plane multipliers,
the following bounds suffice.

| type | bound | reason |
|---|---:|---|
| 448,446 | 8l | Each of l positions has h possible colors fixing S, then h^(l−2) completions. Count at most four marks per match. |
| 444 | 24 | Mass 3(|H[2]|−1)/h³ and eight marks. |
| 246 | 2k² | Mass ≤1/h, a required exterior hit of probability ≤k/h and at most 2k marks. |
| 244 | (4k+6)k | Masses ≤2/h and ≤6/h, each needing an exterior hit, with at most 2k and one marks respectively. |

The hits in 246 and the first 244 case are of the edge sum or
difference color absent from the core. In the second 244 case the
matched color 2t occurs only once on the core and needs more copies.
The marked bounds use that matched disjoint counts cannot exceed
k/2. Multiplying by the table in the first section gives decreasing
bounds with total at most 7104 at k=8. Hence 8000 works throughout.

## Independent finite checks

Run `sh replay.sh` with C++17. It verifies both saved outputs under
undefined-behavior sanitization. [finite.cpp](finite.cpp) groups all
120 triples directly on eight letters, without using plane formulas.
It compares rational ranks modulo 10007, exact since all minors have
absolute value ≤3^8 by Hadamard. It computes both modular ranks
of the joint differences for every gap and checks the rank restrictions.
The first part of [finite.txt](finite.txt) is exhaustive for the listed
groups. By translation, counting subsets containing zero and multiplying
by N/8 counts every subset with its marks correctly. The last four
rows are deterministic samples of 10000 assignments per group, with
no statistical inference. W2 and W3 count marks of joint rank two
at that prime. Wother counts the remaining marks. These small groups
illustrate why discarding the residual outright would be invalid.
