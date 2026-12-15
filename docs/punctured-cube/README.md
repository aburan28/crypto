# A face imbalance forced on the punctured cube

Label the vertices by integers 0 through 6 using three bits. Delete
111. For a positive mass vector m put

    F_ij = m_0 m_{i+j} / (m_i m_j),     i,j distinct in {1,2,4}.

**Every passing table has some F_ij outside [1/H,H], where
H=10003/10000.** This excludes the full three-parameter family of
product weights conditioned on the puncture, with a neighborhood
that persists even at arbitrarily large odds. There is no symmetry
assumption on the table beyond symmetry of the joint law.

We also exclude a neighborhood of every two-factor binary family
on **each** of orbits 145, 147 and 148 of
[#8257](https://github.com/isogeny-labs/crypto/pull/8257). These are
all seven-value patterns with seven distinct binary codes. The
certificate works at budget two. It leaves general unequal masses
open, so the strict minimum remains seven or eight.

## Common test for distorted weights

For symmetric joint probabilities q with row masses m_x>0 let s_w
be the probability of directed difference w=v_y−v_x. Use

    z_xy = q_xy²/(m_x m_y s_w),    d_x = √z_xx,
    R_x = Σ_y z_xy,    E_x = Σ_y z_xy².

Absent differences cost zero. Require R_x≤2, total z on each
directed difference at most two, and Σ_x d_x²/(1−E_x/8)≤2.
These are relaxations of the strict tests in #8257.

For positive reference weights n let S=Σ n_i. We certify that the
following seven inequalities cannot hold together for the families
below. The sum ranges over all y,k,l with v_y−v_x=v_l−v_k,
including loops and the identical edge.

    .999 S ≤ Σ √(n_y n_k n_l / n_x) √(z_xy z_kl).                  (1)

Indeed with m in place of n and left side one this is an identity.
Sum √(m_k m_l z_kl) on a difference to obtain √s_w, multiply by
the corresponding xy summand and sum over y, then divide by m_x.
If m is proportional to n_i r_i with 1/H≤r_i≤H, the unnormalized
left side is at least S/H and each right coefficient increases by
at most H². Since .999 H³<1 this implies (1). The same proof works
whenever max(m_i/n_i)/min(m_i/n_i)≤H² by a common rescaling.

## Ordinary product weights on orbit 147

Take n_i proportional to a product of three positive factors, one
per coordinate, each depending only on that bit. Matching n_0=m_0
and n_i=m_i for i=1,2,4 fixes such a product. Its three remaining
ratios m_{i+j}/n_{i+j} are precisely F_ij. This proves the stated
face test once (1) is excluded.

The key simplification for real cube coordinates is y+k=x+l
coordinatewise on equal differences. Thus n_y n_k=n_x n_l and
the coefficient in (1) is **n_l**. This holds through all mass
imbalances. Choose a preferred vertex by taking the more heavily
weighted bit in each coordinate. Up to coordinate permutations
the choices are 0,1,3,7. For the first three, scale its weight to
one. Every n_i is the product of the odds for the bits differing
from that vertex, each odds in [0,1]. All coefficients are separately
affine, so a common nonnegative combination of left-minus-right
residuals positive at every box corner is positive throughout.

When the preferred vertex is missing, all raw weights may approach
zero simultaneously. Permute coordinates to put the largest odds
first and write the three odds as a,ab,ac for a,b,c in [0,1].
Divide every weight by a before taking limits. For the mask of
differing bits M the new weight is

    a^(|M|−1) b^[second bit differs] c^[third bit differs].

Only the weight of vertex 0 is quadratic in a. In a box of width
Δ in a, subtract bc Δ²/4 from the corner sum S in (1).
Independent endpoint interpolation at the prescribed means raises
a² by its variance, at most Δ²/4. Thus the corrected left side
interpolates to at most its true value, and the nonnegative right
side interpolates to at least its true value. This proves the same
corner criterion without discarding a neighborhood of the puncture.

## Two binary factors on all three patterns

Use the following codes as three-bit integers, in vertex order.
The scalar keys encode only equality of differences. They need
not realize the affine dimension of the original sites.

| Orbit | Codes | Scalar keys |
|---|---|---|
| 145 | 7,0,1,2,4,5,3 | 89,0,1,10,100,−79,11 |
| 147 | 0,1,2,3,4,5,6 | read the bits as base three |
| 148 | 7,0,1,2,4,5,3 | 109,0,1,10,100,−79,11 |

Choose any two different nonzero binary linear forms on the codes,
with values g_i,b_i. For arbitrary p,t in (0,1) take

    n_i = p^g_i (1−p)^(1−g_i) t^b_i (1−t)^(1−b_i).

The distortion conclusion after (1) holds for every such choice.
Complementing a form just exchanges a parameter with its complement.
The checker treats all 21 pairs per orbit. In a mixed coefficient
each bit h has exponent (h_y+h_k+h_l−h_x)/2 in {0,1} by collision
parity. The complementary factor has the opposite bit. The coefficient
therefore remains separately affine in p,t. These two parameters can
vary independently. This does not cover arbitrary weights on the
four fibers.

## Certificate and independent checks

Run `sh docs/punctured-cube/replay.sh` with GNU C++17. The verifier
adapts the common multiplier search of
[#8256](https://github.com/isogeny-labs/crypto/pull/8256).
For fixed costs use variables for d_i d_j, off-diagonal z_ij and
the mixed geometric means from distinct edges of a common nonzero
difference. Each is in [0,2]. The static inequalities include the
local bounds, 2√(AB)≤uA+B/u for positive u, and two circle cuts.

* For any subset J add Σ_{i in J} [.076 d_i²−.07(2−R_i)] to
  Σ d_i² and bound the result by two. Indeed E_i≥R_i²/7. The
  tangent of 1/(1−R²/56) at two has value 14/13 and slope 14/169.
  For d_i²≤.84 multiply the tangent by d_i² and use
  .84·14/169<.07. Above .84 use E_i≥d_i⁴ and the reciprocal
  already exceeds 1.076.
* For any b,A use (Σ b_i d_i)² + Σ b_i²(2A_ij z_ij−A_ij²)/4
  ≤2 Σ b_i², summing the second term over i,j. Weighted Cauchy
  in the circle inequality gives this with z_ij² in the parentheses,
  then apply the square tangent. The checker tries weights concentrated
  on faces and weights with small positive entries off a face.

For each box the search proposes seven nonnegative multipliers,
identical across corners. For the negative combined residual
c₀+c·X and static rows AX≤b, acceptance at each corner requires
nonnegative prices y with

    −c₀ > y·b + 2 Σ_j max(0,c_j−(yᵀA)_j).

This follows directly from the variable bounds. Search failures
cause subdivision, with both children required and a hard failure
at depth 42. No simplex status alone can accept a box.

As in #8256, treat clamped binary64 multipliers and test directions
as exact, including the computed positive AM-GM parameters and
computed powers used as face weights. Prices are rounded to multiples
of 10⁻⁹. Round c,b up and A down by padding nearest rounding by two
units, then use signed 128-bit integer sums. On binary64 with nearest
rounding and contraction disabled, dyadic endpoints through depth
42 are exact. Each corner coefficient combines at most seven rows
of products of at most three unit factors, sums of at most seven
weights and the variance correction. Static entries use at most 49
square terms or a reciprocal below 100. Even 1000 rounding errors
of 100·2⁻⁵³ amplified tenfold are below one padding unit. Skipped
static zeros are structural. Prices are capped at 100 and fewer
than 950 rows enter the integer check.

The checker independently groups unordered pair sums, matches the
closures of 145 and 148 and checks cube collisions bitwise. For each
of 67 charts it builds eight symmetric probability tables, calculates
costs from directed labels, and compares the polynomial rows to
the full four-index expression (1). These 536 numerical checks
are separate from the continuous proof. The unrestricted two-marker
search outlined in [initial.md](initial.md) remains unfinished.
