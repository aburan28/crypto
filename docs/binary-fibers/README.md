# Four arbitrary binary fiber weights

**Orbits 145 and 148 are excluded for all four fiber weights.**
On the punctured cube (147), a passing fiber-constant table must
put **at least 32/35 of its mass on a coordinate face**. Its lightest
fiber must consist entirely of vertices of Hamming weight two.
Only five boxes remain in the reduced search. We give them below.
We do not decide feasibility inside them or settle the seven versus
eight question of [#8257](https://github.com/isogeny-labs/crypto/pull/8257).

The results allow independent variation within all three pairs. The
following bounds are on the ratio of larger to smaller mass in each
pair, with arbitrary totals and arbitrary mass at the singleton.

| Orbit | Allowed ratio H | Conclusion at budget two |
|---|---:|---|
| 145 | 1.0006 | Impossible |
| 147 | 1.0006 | A coordinate face has more than 91% of the mass |
| 148 | 1.006 | Impossible |

## Which fibers and which tests

Use the three exceptional patterns of #8257. The codes below are
binary triples written as integers. Scalar keys implement the
directed difference equalities. Only their equalities matter.

| Orbit | Codes in site order | Keys |
|---|---|---|
| 145 | 7,0,1,2,4,5,3 | 89,0,1,10,100,−79,11 |
| 147 | 0,1,2,3,4,5,6 | read the three bits in base three |
| 148 | 7,0,1,2,4,5,3 | 109,0,1,10,100,−79,11 |

Choose **any** nonzero binary direction h. Group codes differing
by h, using bitwise XOR. This gives three pairs and one singleton
and exhausts the kernels of plane projections. The results apply
if even one projection satisfies the ratio condition. In contrast
to the two-factor family of [#8258](https://github.com/isogeny-labs/crypto/pull/8258),
there is no independence condition on the four per-site weights.

Let q be symmetric joint probabilities with positive row masses m_i.
Write s_w for the total probability of directed difference w=v_j−v_i.
For absent labels set the cost to zero. Otherwise use

    z_ij = q_ij²/(m_i m_j s_w),   d_i = √z_ii,
    R_i = Σ_j z_ij,                E_i = Σ_j z_ij².

Require R_i≤2, total cost on each difference at most two, and
Σ d_i²/(1−E_i/8)≤2. These inequalities relax the strict tests.

Take reference weights n_i equal to the maximum mass of the fiber
containing i, up to a common scale. Put S=Σ n_i. For each x we need

    F S ≤ Σ √(n_y n_k n_l / n_x) √(z_xy z_kl),                     (1)

summing over y,k,l with v_y−v_x=v_l−v_k, including identical
edges and loops. Here F=.999 for 145 and 147 and .99 for 148.
Indeed with m replacing n and F=1 there is equality by expanding
√s_w as the sum of √(m_k m_l z_kl) on that label. This identity
is homogeneous. Before rescaling, n_i/H≤m_i≤n_i, so the left
side for m is at least S/H and the right is at most √H times
the displayed sum. In each case F² H³<1.

## Two parameterizations

Label the four fibers in descending order of reference weight by
0,1,2,3, with ties arbitrary, and scale to 1,b,c,d. Every labeling
is affine on the binary plane since the affine group has order 24.
Thus the two bits and their XOR each occur evenly in every
difference collision, counting multiplicities.

* **High, d≥bc.** The weights are 1,pt,qt,pq where
  p=√(bd/c), q=√(cd/b), t=√(bc/d), all at most one. Use the
  two bits and their XOR as exponents on p,q,t respectively.
  Every mixed coefficient in (1) uses each parameter to power
  (a_y+a_k+a_l−a_x)/2 for its bit a, hence zero or one.
* **Low, d≤bc.** Use 1,b,c,bc w² with w=√(d/(bc))≤1. Write
  w_i=w on fiber 3 and one elsewhere. Multiply row x by w_x.
  The mixed coefficient now has the two bit powers on b,c
  and the additional factor w_y w_k w_l. There are no singular
  denominators even in the limit. The checker allows b and c
  in either order throughout.

Both parameter cubes cover the respective positive weights.
In a low box of width Δ in w and upper endpoint W, put
G=|fiber 3| bc Δ²/4. Subtract F G from the left at each corner
for x outside fiber 3 and 3W F G for x inside. With independent
endpoint draws having the prescribed means, the quadratic increase
in expectation is at most the variance bound Δ²/4. For a cubic,
E[U³]−w³=E[(U−w)²(U+2w)]≤3W Var(U). Hence the corrected
left interpolates to at most the true left. Every right side
interpolates to at least its true value by separate convexity.
In the high cube interpolation is exact. A common nonnegative
combination of left-minus-right rows positive at all eight corners
therefore certifies an entire box.

## Exact limits of the punctured-cube proof

The verifier enumerates all seven directions and all 24 labelings
per mode. It identifies site permutations preserving the full
collision set. In the cube it checks that these permute the three
coordinates. In high mode the three nonzero fiber labels can be
permuted by permuting p,q,t. In low mode labels 1 and 2 can be
exchanged with b and c. The resulting counts are 18+50, 9+22,
and 10+28 charts respectively.

The only omissions are low boxes for 147. The strings below list
the fiber labels at sites 0 through 6 after these reductions.
In each row w ranges over [0,1]. The other two parameters are
s (small) and r (large).

| Labels | s | r | Range of s | Range of r |
|---|---|---|---|---|
| 0011223 | b | c | [0,1/16] | [1/2,1] |
| 0011223 | c | b | [0,1/16] | [1/2,1] |
| 0110233 | c | b | [0,1/8] | [1/2,1] |
| 1001233 | c | b | [0,1/8] | [1/2,1] |
| 1010232 | c | b | [0,1/16] | [1/2,1] |

The code first splits off these closed boxes by testing whether
the fibers with weights 1,r form a coordinate face and whether
fiber 3 lies in the weight-two layer. Shared boundaries can also
be covered by adjacent certificates. Outside the listed boxes all
leaves must pass. No inference of feasibility is made from omission.

The face has reference mass 2(1+r). The other three sites have
total at most s(2+r) for a singleton last fiber and s(1+2r)
for a paired last fiber. Dividing by the face mass bounds the
outside-to-inside ratio by 5/96 or 3/32 respectively. Actual
masses increase the ratio by at most H. Thus the face fraction is
at least 1/(1+3H/32), giving 32/35 at H=1. For varying masses the
lightest fiber statement refers to the reference maxima.

## Native proof and checks

Run `sh docs/binary-fibers/replay.sh` with GNU C++17. This builds
with signed-overflow sanitization and compares the three reports
with [check.txt](check.txt). The checker reconstructs pair sums,
tests binary parity and checks the cube keys against the bits.
For each of the 137 charts it makes eight symmetric tables and
compares the generated residuals with the direct four-index sum
in (1). These 1,096 checks are independent of box certification.

The static relaxation and integer verifier follow #8258. Variables
are d_i d_j, off-diagonal z_ij and geometric means on pairs of
distinct edges of the same nonzero difference, all in [0,2].
Besides local bounds and 2√(AB)≤uA+B/u for u>0 it uses

    Σ d_i² + Σ_{i in J} [.076 d_i²−.07(2−R_i)] ≤ 2,
    (Σ b_i d_i)² + Σ_ij b_i²(2A_ij z_ij−A_ij²)/4 ≤ 2 Σ b_i².

The first follows from the tangent of 1/(1−R²/56) at two for
d_i²≤.84 and E_i≥d_i⁴ otherwise, as in #8258. The second follows
by weighted Cauchy in the circle bound and a square tangent.
For 147 the checker adds directions tailored to a face and the
three remaining vertices, and expands (d_j+d_k−t d_i)²≥0.

Search only proposes multipliers and prices. For negative combined
residual c₀+c·X and static inequalities AX≤b, every corner must
pass the signed 128-bit test with nonnegative prices y

    −c₀ > y·b + 2 Σ_j max(0,c_j−(yᵀA)_j).

This suffices by the variable bounds. Multipliers are shared across
corners. Prices may vary. Failed boxes split in two with a hard
failure at depth 36 outside the stated omissions. The dyadic bounds
are exact. As in #8258, take clamped binary64 multipliers, directions
and test parameters as exact, round prices to multiples of 10⁻⁹,
and pad nearest rounding of c,b upward and A downward by two units.
On binary64 with nearest rounding and contraction disabled the
coefficients combine at most seven rows of unit products, a sum
of seven weights and a cubic correction, or at most 49 tangent
terms or one reciprocal below 100. Even 1000 rounding errors of
100·2⁻⁵³ amplified tenfold are below a padding unit. Static zeros
are structural. Prices are capped at 100 with fewer than 1400 rows.
