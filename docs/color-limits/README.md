# Leading triple gaps from four group invariants

For each k-subset of an abelian group G, group unordered triples with
repetition by their sum. Compare fibers with the same counts of distinct,
doubled and constant triples. An unordered pair with different rational
ranks of the multiplicity rows is a gap. Let A_j count alphabets with
exactly j gaps. Write A for the sum over positive j and W for the sum
weighted by j. Below all counts denote limits after dividing by
|G|^(k−2), for fixed k ≥ 6.

**Theorem.** For G = K × F_p^r with K fixed and r growing, put H=pK.
All positive-index bins are determined for p=2 by

    h = |H|,   B = |H[2]|,   C = |H[3]|,   D = |(2H)[2]| = |H[4]|/B.

Here H[d] is the kernel of multiplication by d. For p=3 omit D.
Within each list no entry can be dropped uniformly in k. Every bin can
be computed in polynomial time in k and log h. This concerns the
leading limits only. It does not assert that the bins recover the group.

**Sharp maxima.** For every 8 ≤ k ≤ 32 both A and W are globally
maximized by p=2 and H cyclic of order two, uniquely at the level of
(p,H). Equivalently the growing family is C₄ times elementary binary
factors. At eight the only surviving bins there are

    A_3 = 1/192,   A_8 = 1/768,   A = 5/768,   W = 5/192.

See [maxima.txt](maxima.txt) for exact values at each k. Within the
ternary family A=W and the unique maximizing H changes as follows.

| k in the certified range | H |
|---|---|
| even through 20 | C₂ |
| odd through 17 | C₂ × C₂ |
| 19, 21, 22, 23 | C₆ |
| 24 through 32 | C₂ × C₂ × C₂ |

The global comparison uses [#8188](https://github.com/isogeny-labs/crypto/pull/8188).
Every positive limit arises along one of the two families after taking
a subsequence. The same reduction applies to W since there are boundedly
many gaps for fixed k. We use the classification and local gap rules in
[#8189](https://github.com/isogeny-labs/crypto/pull/8189). This note
eliminates its remaining sum over bounded-group assignments.

## Calculator and checks

With a C++17 compiler and GMP development headers run

    g++ -O3 -std=c++17 limits.cpp -lgmpxx -lgmp -o limits
    ./limits 8 2 2 2 1 1
    sh replay.sh

Arguments are k, p, h, B, C, D in decimal. Give a feasible D even for
p=3. The calculator prints nonzero bins and both totals as exact
fractions. Use k small enough for the loop indices and 4k to fit int.
The replay uses undefined-behavior sanitization.

* [examples.txt](examples.txt) includes the six- and seven-letter
  checks against [#8183](https://github.com/isogeny-labs/crypto/pull/8183)
  and [#8187](https://github.com/isogeny-labs/crypto/pull/8187).
* [direct.cpp](direct.cpp) takes canonical planes and enumerates K
  coordinates up to translation. It minimizes each triple residue over
  the entire plane, groups by both sums and compares ranks modulo
  1000003. Hadamard gives 3^10 as an upper bound on absolute minors,
  so these ranks are exact. The tests cover K cyclic of orders 2,3,4
  through k=10,8,8 respectively for both primes. A fixed ternary plane
  has two orientations. A fixed first coordinate removes |K| choices,
  so multiply each numerator below by |K[p]|^(k−3) and the orientation
  factor to compare to the direct count. A separate enumeration checks
  every relevant block pattern for H=C_n × C_m of order at most 16.
* [maxima.cpp](maxima.cpp) compares exact rationals, including ties.
  The cutoff in each row is the first h excluded by the tail proof
  below. The listed tuples are h,B,C,D.

## Common normalization

For each plane type accumulate integer weights by positive gap count.
Multiply by the labeled multiplicity below, sum and divide by

    k! h^(k−3).

This follows by counting K assignments in #8189 with q=|K[p]|.
One translation and q^(k−3) lifts contribute |K| q^(k−3) against
the original denominator k! |K|^(k−2). In particular a list of l
prescribed colors (values p y_i) with prescribed sum of the y_i has
q^(l−1) lifts if the colors sum to p times the target. The last
letter is forced. Exterior letters each contribute q choices per color.

For binary weights a ≤ b ≤ c use m=(a+b+c)/2 and multiplicity

    binom(k,m) binom(m,a) binom(a,m−b) / ∏_d mult(d)!,

where mult counts repetitions among the weights. The three column
classes have sizes m−a,m−b,m−c. For ternary triples intersecting in t
use ordered multiplicity binom(k,3) binom(3,t) binom(k−3,3−t).

For e exterior letters and f named distinct colors, sum over counts
x_1,...,x_f with remainder x_0=e−Σ x_i ≥ 0. Multiply by

    multinomial(e;x_0,...,x_f) (h−f)^x_0.

This is the operation called draws in [limits.hpp](limits.hpp), with
0^0=1. N_v includes both core and exterior letters. Skip impossible
types and terms of zero weight. Split nonzero elements of H into orders
two, three and other, with sizes B−1, C−1 and h−B−C+1.

## Ternary weights

Only bin one occurs. For overlap t put s=3−t. Sum over nonzero β
in the three classes, restricting to order two for t=2. Take three
zeros followed by s colors summing to 3β, excluding three copies of β.
Complete by exterior letters with N_0=N_β. The weight is one per
choice. In the lift count, fixing the lower target gives h choices
before translation, and solving one private letter per side gives
q^(k−2) lifts, the same common factor as above.

To compute this, choose positions of the zeros and β in the s colors.
Exclude these colors on the other positions by inclusion-exclusion.
With b copies of β fixed after these additional restrictions and u
free entries, the signed term uses h^(u−1) for u positive and
[(3−b)β=0] otherwise. Thus the three order classes suffice.
At six and seven this gives respectively (B−1)/(4h³) and
(2+B(h−3))/(4h⁴).

## Binary weights before exterior completion

Use the names of the plane types from #8189. Each list below specifies
colors. Weights include the choices of core orientation. Cases not
listed give zero.

* **244.** For each nonzero t in H translate the first edge endpoint
  to zero. The second has value t. In the first case the colors are
  (0,2t,0,0,0), weight two. Add to bin

      N_t (3[N_t=N_0] + [3t≠0][N_t=N_0+N_{−t}]).

  For order two the second equality cannot contribute. In the second
  case colors are (0,2t,0,t,t), weight six, and bin one requires
  N_{2t}=N_0+N_t. Order two is impossible here. The private triple
  sums to zero or t respectively, with q² lifts. The weights choose
  the edge orientation and, in the second case, the zero position.
  Membership t ∈ H follows from a required match or a private color.
* **246.** Translate a good vertex to zero. Four colors are zero.
  For nonzero edge sum s in H choose endpoint colors u,2s−u with
  u ≠ s. The first endpoint has q lifts and the second is forced.
  The good private triple has q² lifts. Neither endpoint matches s.
  If 2s=0 there is one choice giving two zeros and h−2 giving none.
  Otherwise two choices give one zero and h−3 give none.
  For each choice add one to bin 4N_s when N_s=N_0.
* **444.** The pairs have a common sum L and colors v,v,w at the
  pair level with w distinct from v. Choose v in H, then L in
  v+K[2], then w in v+H[2] different from v. Each pair has q lifts.
  Including three minority positions gives 3h(B−1)q⁴ choices,
  hence weight 3(B−1) after common normalization. Add to bin eight
  when the two exterior counts satisfy x_w−x_v=2.
* **446 and 448.** Put l=3 and 4 respectively. Choose the good
  block in two ways. Translate its shared vertex (or a designated
  vertex for disjoint blocks) to zero. Its four colors are zero,
  with q² lifts for the other three letters. The l private colors
  of the second block sum to 2S where S is its letter sum. They have
  q^(l−1) lifts. A match requires S in 2H. Discard a second good
  block, meaning all its colors coincide at v with 2v=S, including
  the shared zero if present. Count private positions of colors v
  satisfying both 2v=S and N_v=N_0. Multiply this count by three
  for l=3 and S=0, otherwise four, to obtain the bin. Each tuple
  with its S has weight two. The next section evaluates this sum.

## Eliminating the second block

Separate S=0 from the h/B−1 nonzero S in 2H. Let T be the nonzero
solutions of 2v=S. Its size M is B−1 or B respectively. Classify the
l positions by zero, outside {0} ∪ T, or a partition of the remaining
positions into d classes of distinct colors in T. Order classes by
first appearance. This retains the multiplicities used for matching
after the exterior draw. Skip patterns with no eligible position.

Enforce the outside condition by inclusion-exclusion. Select i outside
positions, sign (−1)^i, and assign them to zero, existing classes or
new classes, again in order of first appearance. Use d for the updated
number of classes and discard d>M. If u positions remain unrestricted,
u>0, the number is

    (# choices of S) (M)_d h^(u−1),

with falling factorial. The last free position solves the sum constraint.

With no free positions put a equal to the number of entries in T,
counted with repetitions. For S nonzero, a≥1 because the original
pattern required a match. Doubling the sum gives (4−a)S=0.

* At a=1 the entry is 2S, so there are C−1 choices, since all
  elements of order three belong to 2H.
* At a=2 we need a nonzero involution S in 2H. The entries are
  v,−v and must be distinct since 2v=S. This gives (D−1)B choices
  when d=2 and zero otherwise.
* At a=3 there is no solution. At a=4 subtract a fixed preimage of
  S under doubling from all four entries. The residual sum is zero
  in H[2] and the choices are from the full binary space.

For S=0 the entries already lie in H[2] with zero excluded from T.
In either binary space only classes of odd multiplicity affect the sum.
With no odd classes use (M)_d per S. One or two odd classes are
impossible (one can arise only in the nonzero-color pool at S=0).
Three require two distinct nonzero choices, then their sum, giving
(B−1)(B−2) choices. Four require three distinct choices then their
sum. In the full space this gives (B)_3. With zero excluded the
third must also avoid the sum of the first two, giving
(B−1)(B−2)(B−4). These rules exhaust l ≤ 4.

All partitions here have bounded size. At most five named colors
enter a draw, so O((k+1)^5) histogram terms suffice up to an absolute
factor. The integers have O(k log(kh)) bits, and all operations including
powering, binomial coefficients and final reduction cost polynomial
time in k and log h.

## Why none of the stated inputs can be removed

Each row gives two H with all other inputs fixed and different A,
verified by the exact formulas in [examples.txt](examples.txt).

| input | H pair | binary k | ternary k |
|---|---|---:|---:|
| h | C₅ and C₇ | 8 | 8 |
| B | C₈ × C₂ and C₄ × C₂ × C₂ | 8 | 8 |
| C | C₉ and C₃ × C₃ | 10 | 8 |
| D | C₈ × C₂ and C₄ × C₄ | 13 | unused |

For example, going from the first to the second group in the last
row increases bin four by 640/18999560927969280 and decreases bin
eight by 320/18999560927969280. Thus A increases while W stays fixed.
No necessity claim for W alone follows from this comparison.

## Certifying the maxima

Every H occurs as pK by increasing the exponent of each cyclic
p-primary factor by one. At order h, B and C run over powers of
two and three dividing h, each greater than one precisely when its
prime divides h. D runs over powers of two dividing h/B with D ≤ B,
greater than one precisely when h/B is even. Indeed log₂ B counts
binary cyclic factors and log₂ D counts those with exponent at least
two in their prime-power order. Distribute any remaining exponent
among these latter factors. This proves feasibility and completeness.

For the tail, multiply each bound below by its labeled multiplicity
and divide by k!. These bounds already include the normalization by
h^(k−3). For W also multiply each term by the indicated gap bound.
All bounds decrease with h. Write L(n,i)=binom(n,i).

| type | A bound per labeled term | gap bound |
|---|---|---|
| ternary t=0,1 | L(k−3,3)/h³ | 1 |
| ternary t=2 | L(k−4,2)/h² | 1 |
| 244 first | 2 L(k−5,4)/h⁵ | 4k |
| 244 second | 6 L(k−5,3)/h⁴ | 1 |
| 246 | L(k−6,4)/h⁵ | 4k |
| 444 | 3 L(k−6,2)/h⁴ | 8 |
| 446,448 | 2/h² + 2l L(k−5,3)/h⁴ | 4l |

For ternary the unrestricted mass is at most one. At t=0,1 at least
three β entries are needed among the k−3 positions. A selection
using every private position is impossible by the exclusions or sum.
Every smaller selection of private positions is uniform before
exclusions, giving the bound by a union over triples. At t=2 the
private tip supplies one β, requiring two more outside.

For the first four binary rows the core weights divided by h^(m−3)
are bounded respectively by 2/h, 6/h, 1/h, 3/h². The required
numbers of exterior hits in a specified color are at least 4,3,4,2.
Union bounds give the table.

For the last row S=0 alone costs at most 2/h². All nonzero S together
cost at most 2/h. Fix one private position and require its color v to
match. It needs three other occurrences among k−5 positions. Any
proper subset of the private tuple is jointly uniform given S, before
exclusions. A selection using the entire private tuple would give
lv=2S=4v, impossible for l=3 since v is nonzero, and a discarded
good block for l=4. Thus the three additional matches cost at most
1/h³ per selection. Sum over positions. This proves the stopping
rule in the exact search. No extrapolation beyond 32 is used.
