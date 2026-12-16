# Only coordinate squares survive below two

**No reduced diagonal rectangle passes at budget two.** Combined
with [#8264](https://github.com/isogeny-labs/crypto/pull/8264),
this classifies all proper limiting supports on the cube punctured
at 111 when the limiting budget is strictly below two. The survivors
are exactly the four vertices of one intact coordinate face. The
three other masses vanish at comparable rates. All three choices
occur by [#8263](https://github.com/isogeny-labs/crypto/pull/8263)
and coordinate permutations.

Consequently the boundary infimum equals the attained reduced
coordinate-square minimum, between 1.92 and 1.99805597 strictly.
This does not decide its exact value, whether an interior law
improves it, or the full classification at equality two. The
diagonal exclusion itself is computer-assisted and includes two.

## Compressing the light layer

Use the diagonal case of #8264. The heavy vertices are 1,2,5,6
in binary. The light vertices are 0,4,3. Use symmetric heavy and
light blocks X,Z and a heavy-to-light block Y, all nonnegative.
X has total one, Y and Z together have total one. Heavy masses h
are the row sums of X. Light masses l are the column sums of Y
plus row sums of Z. All masses are positive.

Let D_w sum X on directed difference w. For a cross difference
let F_w sum Y on both signs of w, counting each cell once.
The respective costs z on X,Y,Z are

    X_ij²/(h_i h_j D_w),    Y_ij²/(h_i l_j F_w),    Z_ij²/(l_i l_j D_w).

Zero cells cost zero and positive cells require positive denominators.
Use transpose costs on reverse edges. Require each row sum R_i
and directed label sum of costs at most two, and

    Σ_i z_ii/(1−E_i/8) ≤ 2,             E_i = Σ_j z_ij².           (1)

These are necessary at any smaller budget. Put d_i=√z_ii.

Only 0 and 4 may pair off the diagonal in Z. Let b be the
larger of the internal fractions on this pair and on singleton 3.
Each fraction is the total of its Z submatrix divided by the
sum of its light masses. Write C_i for the cross cost in heavy row i.
Then

    1 ≤ Σ_i h_i C_i + b.                                         (2)

Indeed the weighted cross cost on a sign pair is Σ Y_ij²/(l_j F_w)
and is at least F_w by Cauchy. The light endpoints are distinct,
since a repeated endpoint would be a proper binary midpoint or
would repeat the edge. Summing gives at least the total of Y.
The total of Z is a convex combination of the two fractions.

Retain only the component giving b. In the singleton case pad it
with a dummy zero row and set its pair cost to zero. Drop the
other light terms from (1). Keep the full C_i in the heavy rows.
This relaxation removes every individual cross variable.

## Five necessary inequalities

From here on **reindex** the heavy vertices as 0,1,2,3, taking
vertical pairs (0,1),(2,3) and horizontal pairs (0,2),(1,3).
The retained light pair is indexed 4,5 with larger mass first.
Its normalized shares are 1/(1+r²), r²/(1+r²), with r=0 for a
singleton. Its nontrivial difference if present is vertical.

Order the heavy pairs so the first has larger or equal ratio of
smaller to larger mass. Orient both so site 0 is heavier in the
first pair. The unnormalized heavy masses n then take the form

    p, p t², 1−p, (1−p)t²w²

with the last two interchanged for the second orientation.
Here 0≤p,t,w,r≤1 and h_i=n_i/S with S=Σ n_i. Let j be the
smaller site of the second pair. Put y_j=w, other y_i=1.
Let m_i=p on the first pair and 1−p on the second. Let B_i=1
on the smaller site of each pair and zero elsewhere. Thus
n_i=m_i t^(2B_i) y_i². Ties may be broken either way.

Use the four products

    V=√(z_01 z_23),   W=√(z_02 z_13),
    A=√(z_01 z_45),   B=√(z_23 z_45).

For each heavy i with opposite pair mass parameter m' = 1−m_i,

    y_i S = y_i Σ_k n_k d_i d_k + y_i Σ_{k≠i} n_k z_ik
            + m' t^(2−2B_i) (Π_{k≠i} y_k) (V+W).                 (3)

Sums and products here range over heavy sites. For a heavy label,
√D_w is the sum of √(h_i h_k z_ik) over its cells in X. Multiply
by the summand for ik to recover X_ik. Sum over k and divide by
h_i, then multiply by y_i S. Repeated nonzero labels give the
two products with the same coefficient because either uses all
four sites. Heavy diagonals across the rectangle have unique labels.

Similarly the zero and vertical label square roots give (2) as

    (1+r²)S ≤ (1+r²)Σ_i n_i C_i + Σ_i n_i(d_i d_4+r²d_i d_5)
               + 2rt[p A+(1−p)w B].                             (4)

Indeed the last term accounts for both orientations of the
retained light edge. Equations (3) need only hold with ≤.
All five residuals below mean left minus right.

## Static linear constraints

Use variables for d_i d_k, heavy edge costs, C_i, z_45 and the
four products. They lie in [0,2]. Impose the heavy row bounds,
d_i²+z_45≤2 for the two retained light rows and

    z_01+z_23+z_45 ≤ 2,    z_02+z_13 ≤ 2.

For products use 2√(ab)≤u a+b/u at the positive values in
`setup`. Two families of linear inequalities use (1).

* By Cauchy, for weights a_i equal to one on heavy sites and
  q on retained sites,

      (Σ a_i d_i)² + Σ a_i² E_i/4 ≤ 2 Σ a_i².

  Lower-bound each squared cost in E by 2xz−x². In heavy rows
  take x=.36 on the loop, v on vertical, f on horizontal, .13
  on each of three cross cells and zero elsewhere. In retained
  rows use .22 on the loop and .95 on the pair, zero elsewhere.
  The checker takes q in {.5,.65,.8,.95}, v in {.4,.55,.7}
  and f in {.65,.85}. These cuts also hold with a dummy row.

* For any subset J of heavy rows,

      Σ d_i² + Σ_{i in J} [.075 d_i²−.07(2−R_i)] ≤ 2.

  Indeed E_i≥R_i²/7. The tangent to 1/(1−R²/56) at two gives
  a lower bound of 1.075−.083(2−R) on [0,2]. Multiply by d_i²
  if d_i²≤.8. Otherwise E_i≥d_i⁴>.64 already gives a reciprocal
  above 1.075. Use the trivial bound one off J.

## Continuous cover

The checker adapts the common multiplier and integer verification
method of [#8256](https://github.com/isogeny-labs/crypto/pull/8256).
For each box in p,t,w,r independently draw its endpoints with
means equal to the specified point. Every right side in (3),(4)
increases weakly in expectation by separate convexity. To bound
growth on the left, let e_x be a quarter of the squared interval
width for x and use upper endpoints T for t and U for w. At each
corner put

    G=e_t[p+(1−p)U²]+e_w(1−p)t².

Subtract G from S for i≠j in (3). For j subtract
U[G+2e_w(1−p)t²] from wS. In (4) subtract
(1+r²)G+e_r(1+T²) from the left.

To check the corrections, the increase of S is bounded by
the expectation of G by independence and the variance bounds
Var(x)≤e_x. For wS use additionally
E[w³]−E[w]³≤3U Var(w), by expanding about the mean. The last
correction uses independence of r and S, with S≤1+T².
Thus each corrected residual in expectation is at most its true
value at the given point. One nonnegative combination strictly
positive on all sixteen corrected corners excludes the entire box.

## Verification and numerical conventions

Run `sh docs/diagonal-limit/replay.sh` with GNU C++17 on IEEE
binary64, nearest rounding, no contraction or fast math. The
signed-overflow sanitizer replay certified 1,501 and 416 boxes
respectively here. Search paths and counts may vary. Both children
of every split must pass. The depth guard fails closed.

The simplex routine only searches for weights. The same five
nonnegative multipliers are used throughout each box. For each
corner write the negative combination as c₀+c·X and the static
constraints as AX≤b. Independently of the search dictionary, the
acceptance test with nonnegative prices y verifies

    −c₀ > y·b + 2 Σ_j max(0,c_j−(yᵀA)_j).

This suffices by the variable bounds. Unused slots are zero.
The code treats clamped binary64 multipliers and the positive
test values u as exact, quantizes prices to multiples of 10⁻⁹,
rounds c and b upward and A downward, and accumulates products
with signed 128-bit integers. Each rounding uses two units of
padding after nearest rounding at scale 10⁹. Zeros skipped in
the static constraints are structural.

For clarity on that allowance, the dyadic endpoints are exact
through depth 48. Each corner coefficient is a sum of at most
six weighted terms with weights in [0,1]. In the displayed
formulas the monomials use factors at most one apart from small
integer constants. Expanding the sums, each coefficient uses
fewer than 100 monomials with absolute values at most 10 and
fewer than 100 rounding steps on each path including summation
and scaling. Absolute error before integer rounding is thus below
10⁹·100·10·101·2⁻⁵³ < .012 scaled units, also covering the static
coefficients including reciprocals with .1<u<10. This estimate
uses absolute term sums and allows cancellation. Subnormal
roundoff is negligible at this scale.

The separate audit builds 1,024 asymmetric reduced laws from
three-bit labels. It checks (2), the four identities, both choices
in (4) and the interpolation direction. Those sample checks do
not enter the continuous proof.
