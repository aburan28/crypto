# Leading triple gaps from two relations

Fix k ≥ 6 distinct letters in a finite abelian group G of order n.
Group unordered triples with repetition by their sum. Record the profile
(D,r,P) of each fiber, counting all-distinct triples, repeated triples
(including constants), and constants respectively. Its defect is D+r
minus the rational rank of the multiplicity rows in common letter order.
A gap is an unordered pair of fibers with equal profiles and different
defects. Let A_j count k-subsets with exactly j gaps.

**Result.** For j > 0 consider the limits of A_j / n^(k−2).
Across all k and growing groups the possible indices of positive limits
are exactly 1 and every integer ≥ 3. In characteristic three only 1
occurs. In characteristic two just five plane types contribute, supported
on at most eight letters. The rules below compute every bin for fixed
k and bounded factor K without searching planes or computing ranks.

| Large elementary factor | Plane type | First k | Possible positive j (upper restrictions) |
|---|---|---:|---|
| ternary | two triples meeting in t = 2,1,0 | 6,7,8 respectively | 1 |
| binary | 244 | 8 | 1, 3d or 4d (d ≥ 4), or d ≥ 5 |
| binary | 246 | 10 | 4d (d ≥ 4) |
| binary | 444 | 8 | 8 |
| binary | 446 | 7 | 3,6,9 or 4,8,12 |
| binary | 448 | 8 | 4,8,12,16 |

The table gives necessary restrictions. The tests below are necessary
and sufficient, including a finite test for any fixed k with K unspecified.

## Reduction used from [#8188](https://github.com/isogeny-labs/crypto/pull/8188)

Every positive limit is realized along G = K × F_p^l with K fixed,
p = 2 or 3 and l growing. For such a family count labeled pairs (R,y)
where R is a plane in the coordinate-sum-zero space of F_p^k and
y ∈ K^k. Letters have coordinates (y_i, e_i mod R). Reject collisions.
The number with j gaps divided by k! |K|^(k−2) gives the limit, with
error O_{k,K}(p^(−l)) in the normalized finite count. Indeed the kernel
of the elementary assignment must contain two independent differences
from the lower-rank fiber, and larger kernels cost another power.
Every retained pair is realizable by embedding the quotient for l ≥ k−2.

We use three more facts proved there. Distinct triples in one fiber
share at most one occurrence by cancellation. Repeated rows 2i+z
(using letters for unit vectors) have distinct centers i and are
independent by diagonal dominance. Thus both fibers contain an
all-distinct triple. A dependent fiber has at least four rows, and at
four it consists of ABC and the three corresponding constants.

Write H=pK, h=|H|, C_i=p y_i and N_v for the number of letters of
color v (zero for v outside H). Sums of named letters below mean sums
of their y coordinates unless discussing rows. Common translation
preserves all tests.

## Ternary classification

A lower fiber without constants would have distinct reduced rows
(its doubles reduce to directed edges e_z−e_i), at least five in an
affine plane. Five points in the ternary plane contain a line. Otherwise
each of four directions accounts for at most two of ten pairs.
The three rows on a line sum to zero modulo three. An ABC row is
impossible since the other two cannot touch all three letters.
With three edges the sources are distinct and each must also be a
destination, giving a directed triangle. Its line direction is the
indicator of that triangle, up to sign.

Now any all-distinct X in the fiber meets the triangle at most once
by cancellation. On its parallel line the two other points X ± triangle
have support at least four. On the third parallel line every point is
−X minus a triangle edge, with at least two negative entries outside
the triangle. Neither line supplies a fifth row. This contradiction
forces constants in both fibers.

Consequently R contains indicators X,Y of triples on the lower and
higher sides, distinct since the same row cannot occur twice. They
span R. Directly taking their sums and differences shows the only
nonconstant triple residues in R are these indicators and, when
t = |X ∩ Y| = 2, the two directed edges between the private tips.
Thus there is at most one gap. Indeed any gap must again use both
indicators. The plane determines the unordered pair.

Translate the lower target to zero using a constant row. The other
target is β ∈ H, β ≠ 0. The exact tests are

* X sums to zero and all its colors are zero.
* Y sums to β and its colors are not all β.
* N_0 = N_β. For t = 2 also require 2β = 0.

For t ≤ 1 the only possible defect comes from all three constants.
For t = 2 both shared letters must have constants in the dependent
fiber, since the edges miss them. The sum then forces the third
constant. Writing x,y for the private tips gives y−x = β.
The doubles 2x+y and x+2y have sums β and 2β, so matching repeated
counts after matching constants requires 2β = 0. Each double then has
a center outside its side's constants and the opposite tip is covered
by a constant. The lower defect is one and the shared letters give
independence on the higher side. This also proves sufficiency.

### A formula using only h, |H[2]| and |H[3]|

For t = 0,1,2 put s=3−t. For each allowed β as above, sum over ordered
s-tuples in H of sum 3β. Write a,b for their counts of 0,β and omit
b=3. For each tuple add

    [z^0] z^(3+a−b) (z + z^(−1) + h−2)^(k−3−s).

Call this sum over β and tuples F_t. The limit in bin one is

    h / (k! h^(k−2)) · binom(k,3) · Σ_t binom(3,t) binom(k−3,3−t) F_t.

The coefficient balances the two color counts. The original lower
target has h choices. For each color assignment solve the two exact
sum constraints on one private letter each, giving |K[3]|^(k−2)
lifts. The rank order fixes the orientation without overcounting.

To avoid enumerating H, choose positions of a zeros and b copies of β.
Exclude 0,β on remaining positions by inclusion-exclusion. For a term
fixing additional positions to these values with b' total copies of β
and u free positions, the count is h^(u−1) if u>0 and [(3−b')β=0]
otherwise (brackets denote indicators). Thus nonzero β split by order
two, order three and the remainder.

## Binary geometry

Some repeated row must occur. Otherwise at most four distinct indicators
fit in the affine plane and the four-row lemma excludes dependence.
Subtract a singleton residue e_z of a repeated row from every residue.
The resulting generators have weights two or four when nonzero.
Sorting the weights of the three nonzero vectors leaves exactly
222, 224, 244, 246, 444, 446, 448 by parity and symmetric difference.
Call weight-two sets edges and weight-four sets blocks.

Singletons equivalent modulo R form a class Z (joined by edges).
For elementary target Z and K-target U, repeated rows have odds z ∈ Z
and centers of color U−y_z. Thus r = Σ_{z∈Z} N_{U−y_z} and
P counts z with 3y_z=U. All-distinct rows are precisely

* a block minus a vertex z ∈ Z, or
* an edge together with z ∈ Z outside that edge,

filtered by sum U and counted once. Edge endpoints must have distinct
y values. Outside the support every eligible triple contains its
singleton z. Cancellation leaves disjoint pairs, hence independence
(a dependence has coefficient sum zero). For an edge sum s these
targets have r=N_s and P=[C_z=s], with D the number of edges of sum s.

For singleton Z={z} and D=1 an edge through the target (edge plus z)
is independent of the repeats by the same argument. A complement
of z in block B is dependent exactly when B is **good**, meaning
all four colors equal v and the block sum is 2v. Indeed each of the
three required centers must occur, and their odd contributions then
require zzz. Equivalently the target has P=1 and all three other
colors equal C_z. In general the complement target has P=1 exactly
when the block sum is 2C_z. Here and below independent extra centers
outside the indicated rows cannot help a dependence, by their private
coordinates.

### 222 and 224 give zero

For 222 only ABC in the three-letter class can be dependent, requiring
all three constants. No other target can match P=3.

For 224 write the edges ab,cd. In class ab the two candidates acd,bcd
have different sums. If acd is dependent, c,d must be centers via b
(by cancellation). Subtracting half of each row leaves e_a−e_b,
requiring two internal repeats on ab. Translate b to zero. Then
2c=2d=U and a=c−d is a nonzero involution t. The two internal rows
force U=0 or t, with one constant (the two mixed rows share a pair).
Conversely these data suffice. The same calculation applies to the
other three complements. Indeed both pairs have difference t and their
double colors differ by 0 or t, unchanged on swapping pairs or endpoints.
All four have defect one and r=N_0+N_t. Exterior edge sums are t,U+t.
If U=0 they give D=2, otherwise each repeated count is strictly smaller.

### 244

Write the edge ab and blocks aC,bC for C={c,d,e}. Translate a to zero,
put b=t ≠ 0 and U=sum(C). Class ab has just C. At a singleton z in C
there are two complements of different sums and the edge plus z.
When two collide they are independent modulo repeats. The edge endpoint
missing from the complement cannot be a center because of the edge row,
and after eliminating that row the other endpoint is likewise blocked.

If a singleton is dependent its block is good. If C in class ab is
dependent, its three centers must occur via a or b. With i via b,
summing colors gives 2U=3U−it. Interchanging a,b if necessary reduces
to i=0 or 1. A good block also gives the first case after orientation.
The following two rules exhaust the possibilities.

1. U=0 and C has colors 0,0,0. The three singleton complements from
   aC are dependent with P=1 and r=N_0. The other complements coincide
   with edge rows in their targets (D=2). Class ab is dependent via
   the three centers and aaa, with r=N_0+N_{−t}, P=1+[3t=0].
   Only exterior odd letters of color t can match. No core letter
   has that color. The gap count is

       N_t (3[N_t=N_0] + [3t≠0][N_t=N_0+N_{−t}]).

2. U=t and C has colors 0,t,t in order. Class ab has r=N_0+N_t
   and P=[2t=0]. The rows ccb,dda,eea sum to twice C plus aab,
   giving defect one. At each singleton the edge row collides with
   one complement. The remaining D=1 targets at d,e have r=N_0,
   and at c have r=N_{2t}, P=[2t=0]. Exterior r=N_t is smaller.
   The count is [N_{2t}=N_0+N_t].

### 246

An edge ab is disjoint from a block B. At a block vertex an edge
row cannot participate in a dependence even in a collision, since
its endpoints are private and blocked as centers. Thus B must be
good of color v. If s=a+b equals v, all four dependent targets have
D=2 and equal defect with no other D=2. Otherwise only exterior pure
targets can match them. Neither endpoint has color s. The count is
4N_s [N_s=N_v] for s ≠ v.

### 444

There are three disjoint pairs L,M,T with blocks their pairwise unions.
At z in L with mate w, D=2 occurs exactly when M,T have equal sum V.
A dependent D=1 needs a good LM, forcing equal pair sums there
(doubling either pair sum gives twice the common color). If T has
different sum, its vertices have D=2 and the other complements at
L,M cannot be pure. Thus D=1 gives no gaps.

At D=2 the repeat color is v=w+V−z. Dependence requires both endpoints
of at least one of M,T to be centers of color v, by their private
columns. Hence 2V=2v and 2w=2z. The two vertices of L now have the
same repeat color and exchanging them preserves the row configuration.
If only L has D=2 there is no gap.

When all pair sums agree, v=2w. A target with a dependence is pure,
and purity is equivalent to L being monochromatic. In that case w
is also a center, and zzz is present, so the defect is exactly the
number of other pairs monochromatic in L's color (eliminate w and
each covered endpoint using repeats and zzz). Comparing gives eight
gaps precisely when all pairs are monochromatic, two of the same
color and one of another, and the two global color counts agree.

### 446 and 448

Two blocks meet in one vertex or are disjoint. Only the shared
vertex can give D=2, so that target has no partner. Exactly one block
must be good, since otherwise all D=1 defects agree. Let its color be
v, the other block sum S. Let b count **private** vertices w of the
other block with 2C_w=S and N_{C_w}=N_v. The answer is

    (4 − [type 446 and S=2v]) b.

Indeed at the shared vertex the complements collide exactly for S=2v.
Otherwise the second complement cannot be pure there. All remaining
comparisons follow from the singleton test.

## Counting binary assignments

For weights a ≤ b ≤ c put m=(a+b+c)/2. Use supports of sizes a,b
overlapping in (a+b−c)/2 letters. This fixes the plane up to permutation.
For k ≥ m its labeled multiplicity is

    (k)_m / ((m−a)! (m−b)! (m−c)! ∏_d mult(d)!),

where (k)_m is falling factorial and mult counts equal weights.
Indeed the three nonzero column types in a two-row basis have those
three sizes, and basis changes permute them arbitrarily.

For each type sum over y on its m letters with first value zero
and distinct endpoints on each edge. Discard cases failing the local
requirements. List the distinct colors in H whose counts the applicable
rule reads, say v_1,...,v_f. Put e=k−m. For nonnegative x_0,...,x_f
of sum e add x_i to each corresponding core count for i ≥ 1.
If the rule then returns j>0, add to bin j

    labeled multiplicity · |K| · |K[2]|^e
    · multinomial(e;x_0,...,x_f) (h−f)^x_0 / (k! |K|^(k−2)).

Use 0^0=1. Translation restores the first coordinate. Each outside
letter has |K[2]| lifts per color and x_0 counts unrestricted other
colors. This is an exact finite sum with at most |K|^7 core trials
per type and polynomially many histograms in k (f ≤ 5). No claim
of an optimal running time or a minimal list of binary invariants
is needed.

For a **fixed k with K free**, the rules also give a decision
procedure. Branch on equalities of the finitely many integral linear
forms in the y variables used by each test, including all individual
color comparisons and letter inequalities. Impose equalities as
relations in a free abelian group on the letters. Reject iff any
required difference vanishes in this quotient, decidable by Smith
normal form. Otherwise retain its torsion and reduce the free part
modulo an integer larger than every absolute coordinate of the
required nonzero differences. This finite K realizes the branch.
Together with the quotient embedding this tests each bin exactly.

## Sharp examples and small k

In the table entries are y values in a cyclic group of the indicated
order, including any extra letters. Use consecutive supports with the
specified overlap, so 446 shares position four and 444 pairs adjacent
letters. Ternary t=0,1,2 uses triples starting at positions 1 and 4−t.

| type | order | y | j |
|---|---:|---|---:|
| t=2 | 2 | 0 0 0 1 1 1 | 1 |
| t=1 | 4 | 0 0 0 3 2 3 3 | 1 |
| t=0 | 5 | 0 0 0 2 1 3 2 2 | 1 |
| 244 | 5 | 0 1 0 3 3 1 1 1 | 1 |
| 246 | 5 | 0 1 2 2 2 2 3 3 3 3 | 16 |
| 444 | 4 | 0 0 0 0 1 3 1 1 | 8 |
| 446 | 4 | 0 0 0 0 0 1 3 | 3 |
| 448 | 5 | 0 0 0 0 0 1 1 3 | 4 |

For each d ≥ 5 take 244 over C_5 with core 0 1 0 0 0 and append
d copies of 3 and d−4 copies of 2. Then N_t=d=N_0+N_{−t}>N_0,
giving d gaps. Any example persists at larger k by adding a C_5
factor, setting old entries there to zero and new ones to one.
The new colors miss all tested core values. This proves the asserted
global spectrum, since in 244 case one N_0 ≥ 4 and the isolated
second summand requires N_t>N_0.

For minimality, 244 needs at least four exterior letters in case one
or three in case two (if 2t=0 equality fails, otherwise only b has
color 2t on the core). Type 246 needs four exterior letters and 444
needs two. For ternary t=0 at least two β colors on Y force all
three, so two additional letters are necessary. For t=1 both private
colors cannot be β since they sum to 3β. These observations and
support sizes prove the first-k column.

At k=6,7 put B=|H[2]| in the ternary formula. At six only t=2
survives with F_2=B−1. At seven, t=2 needs two extra β and one
color outside {0,β}, giving F_2=3(B−1)(h−2). At t=1 the two
private colors are β,2β in either order, with 2β nonzero and both
extras β, so F_1=2(h−B). The respective bin-one limits are

    (B−1)/(4h³),       (2+B(h−3))/(4h⁴).

At seven in binary only 446 remains. Translate the shared vertex
to zero. A matching color must be zero since N_0 ≥ 4, forcing S=0.
The three other private colors are 0,u,−u with u nonzero. Only the
zero matches. There are 70 labeled planes, two good-side choices,
|K| translations, three zero positions and h−1 ordered choices for
u. Each private triple has |K[2]|² lifts of sum zero. Thus bin three
has limit (h−1)/(12h⁴). These recover
[#8183](https://github.com/isogeny-labs/crypto/pull/8183) and
[#8187](https://github.com/isogeny-labs/crypto/pull/8187).
Here h always means |pK| for the respective prime.

## Verification and scope

Run `sh replay.sh` for the C++17 sanitizer replay against
[results.txt](results.txt). In [check.cpp](check.cpp) one calculation
uses only the rules. The oracle instead eliminates two private pivot
columns modulo p, groups all unordered triples by both coordinates,
and compares ranks by elimination modulo 2147483647. This gives exact
rational ranks since each nonzero minor has magnitude at most
3^16 by Hadamard. The largest tested k is 15.

For each listed type the replay exhausts y up to translation for
max(6,m) ≤ k ≤ max(7,m) over C_2,C_3,C_4 and C_2 × C_2, checking
also the per-plane totals at six and seven. It adds 250 seeded samples
per type and group over those groups and C_5,C_6 × C_2,C_4 × C_4,
plus targeted examples. Output keys −1 and 0 indicate collisions and
gap-free assignments. The tests check the local formulas on canonical
planes. Completeness for arbitrary planes and k uses the proof above.
These are leading limits only. Other multiplicities in smaller-order
terms are outside the result.
