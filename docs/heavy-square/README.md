# Closing the five heavy-square cases

**No punctured-cube table passes the local and circle tests at
budget two if its masses are constant on the fibers of any binary
plane projection.** More generally, the same exclusion holds if
the larger-to-smaller ratio in each of the three pairs of one
projection is at most **1.00032**. The four fiber totals can have
arbitrary positive ratios.

This completes the five boxes left in
[#8259](https://github.com/isogeny-labs/crypto/pull/8259). Together
with that result, the ratio exclusion applies to all three exceptional
seven-code patterns of [#8257](https://github.com/isogeny-labs/crypto/pull/8257).
Equivalently, a passing table needs a pair with ratio above 1.00032
in **each** nonzero binary direction. These give at least seven
different unordered pairs because each pair has only one direction.
General unequal masses remain open. The minimum for the strict tests
is still seven or eight.

## Tests and the reduction from #8259

Use vertices v_i given by the three bits of i=0 through 6, viewed as
real vectors for differences. For projection fibers use bits over
the binary field instead. Pair sites whose XOR equals the chosen
nonzero direction. The partner of the deleted vertex is a singleton.

Let q be a symmetric joint probability table with positive row masses
m_i. Write s_a for the mass on directed difference a=v_j−v_i and put

    z_ij = q_ij²/(m_i m_j s_a),    d_i = √z_ii,    E_i = Σ_j z_ij².

Absent labels have cost zero. Bound every row sum and every directed
difference sum of z by two. Require Σ_i d_i²/(1−E_i/8)≤2.

Use reference weights n_i given by the maximum mass on each fiber,
up to a common rescaling. Put S=Σ n_i. A necessary row inequality is

    F S ≤ Σ √(n_y n_k n_l/n_x) √(z_xy z_kl),    F=2047/2048,       (1)

where y,k,l range over v_y−v_x=v_l−v_k, including identical edges
and loops. With actual masses and F=1 this is equality. Indeed sum
√(m_k m_l z_kl) on the difference to obtain √s_a, multiply by
the xy summand, sum over y and divide by m_x. Before rescaling,
n_i/H≤m_i≤n_i with H=1.00032. The left side for m is at least
S/H and the right at most √H times the sum for n. Now F² H³<1.

The part of the proof outside the following table uses #8259,
which excludes even the weaker factor .999 there. That proof
assigns the four fiber labels 0,1,2,3 and uses two parameterizations.
Its remaining cases have weights **1,b,c,bc w²** in label order.
The strings give the labels at sites 0 through 6. In the table
s is the small parameter and r the other member of {b,c}.

| Labels | s | r | Upper endpoint of s |
|---|---|---|---:|
| 0011223 | b | c | 1/16 |
| 0011223 | c | b | 1/16 |
| 0110233 | c | b | 1/8 |
| 1001233 | c | b | 1/8 |
| 1010232 | c | b | 1/16 |

Throughout, 0≤s≤its upper endpoint, 1/2≤r≤1 and 0≤w≤1.
The new verifier covers **every point** of all five closed boxes
after clearing denominators. Zero endpoints describe polynomial
limits of the necessary inequalities. No positive row is deleted.

## Why the boundary suffices for the search

Let w_i=w on label 3 and one elsewhere. Multiply (1) by w_x.
Each of the two label bits h is affine binary on the vertices,
so a matching quadruple has even parity. In a mixed term the
exponent on its parameter b or c is

    (h_y+h_k+h_l−h_x)/2 ∈ {0,1}.

The remaining factor is w_y w_k w_l. The equations are separately
affine in s and r. The right sides are polynomials in w with
nonnegative coefficients. For an interval of width Δ and upper
endpoint W in w, set G equal to the size of fiber 3 times bc Δ²/4.
At each corner replace the left side by

    F (w_x S − G)          outside fiber 3,
    F (w_x S − 3W G)       on fiber 3.

Under independent endpoint interpolation, the increase in a square
is at most Δ²/4. For a random endpoint U of mean w the increase in
a cube is E[(U−w)²(U+2w)]≤3W Δ²/4. Thus each corrected left-minus-right
residual interpolates to at most its true value.

The search chooses a common nonnegative combination of the seven
rows at s=0 and the midpoint of the other two intervals. It checks
strict positivity at **all eight corners**, including the opposite
s endpoint, with those same multipliers. Interpolation then gives
a contradiction throughout the box. Failure subdivides r or w.
No subdivision of s is needed.

## Adaptive inequalities

Use variables X for the 28 entries of the symmetric matrix D=d dᵀ,
21 off-diagonal costs and 12 geometric means on distinct edges of
equal nonzero difference, identifying reversals. Every variable
lies in [0,2]. Start with the local constraints, Σ d_i²≤2 and
the elementary geometric mean bound. A linear program at the
boundary proposes multipliers and trial variables. The verifier
adds three kinds of inequalities to improve this relaxation.

* For any v, −vᵀDv≤0. Jacobi rotations on a proposed D suggest
  directions. Validity follows from a square for every direction.
* For arbitrary b_i and A_ij use the circle inequality in the form

      bᵀDb + Σ_ij b_i² (2A_ij z_ij − A_ij²)/4 ≤ 2 Σ_i b_i².

  Weighted Cauchy gives the inequality with z_ij² inside the
  parentheses. Apply the square tangent. The trial diagonal and
  costs suggest b_i near d_i/(1−E_i/8) and A_ij near z_ij.
* For each geometric mean use 2√(AB)≤uA+vB with u,v positive
  and uv≥1. Trial ratios suggest u.

Old optional rows with inactive prices can be dropped. These
choices affect search speed only. A failed search cannot certify
a leaf. Reaching the depth guard without proof fails the run.

## Integer acceptance and replay

Run `sh docs/heavy-square/replay.sh` with GNU C++17. The script
uses UBSan, enables assertions and checks [check.txt](check.txt).
It needs no external solver. The earlier exclusion of the rest of
the domain has its own replay in #8259.

At a corner write the combined residual as a₀+a·X. For static
constraints AX≤b the checker takes nonnegative prices y and requires

    a₀ > y·b + 2 Σ_j max(0,−a_j−(yᵀA)_j).

This suffices by the variable bounds. Prices can differ between
corners. Both the common row multipliers and the prices are rounded
to nonnegative multiples of 2⁻³² before the integer check.

All proof coefficients are dyadic. The circle directions, square
tangents and PSD directions use multiples of 2⁻¹⁰ bounded by two.
The circle right side is at most 252 with denominator dividing
2⁴². For geometric means use u=m/2²⁰ and v=ceil(2⁵²/m)/2³²,
so the product condition holds by integer construction. Corner
coordinates r,w are checked on the 2⁻⁸ grid and s on the original
endpoints. The highest denominator exponent in a corrected row
is 4+8+16+2+8+11=49 from s, r, Δ², division by four, W and F.
The residual coefficients have magnitude below eight. These
products and sums are exact in binary64 with contraction disabled.
The checker scales by 2⁴⁹ and verifies integrality. With fewer
than 380 static rows, coefficients below 1024 and prices at most
100, even the sum of all 61 deficit penalties fits signed 128 bits.

Two additional checks run independently of the LP. The first
enumerates all directions, singleton labels and pair assignments,
then reduces by coordinate permutations and the b,c exchange.
It reproduces the five omissions of #8259. The second expands
the row sums at every tested corner by scanning all quadruples
and matching each real bit difference directly. It checks exact
coefficient equality with the grouped scalar-key construction.
