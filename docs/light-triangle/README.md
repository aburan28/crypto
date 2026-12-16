# Seven values suffice for the strict local and circle tests

**The minimum in affine dimension three is seven.** On the binary
cube with 111 removed, an explicit rational probability table passes
at M=1999/1000. In fact there is a continuous family passing at this
same budget as three masses tend to zero. A separate rational variant
has every cell positive.

This settles the seven versus eight question of
[#8257](https://github.com/isogeny-labs/crypto/pull/8257) for the
abstract tests. It gives no geometric realization, complementary
difference label or lower bound for the complex ratio norm. The
budget here is a feasible value. Its optimality remains open.

## Tests

For distinct real vectors v_i and a symmetric joint probability
table q with positive marginals m_i, let s_w be the total probability
on the directed difference w=v_j−v_i. Use

    z_ij = q_ij²/(m_i m_j s_w),    R_i = Σ_j z_ij,    E_i = Σ_j z_ij².

Absent labels have cost zero. We require, for some M<2,

    R_i ≤ M,     Σ_{ij of difference w} z_ij ≤ M,
    Σ_i z_ii/(1−E_i/(2M²)) ≤ M.                                  (1)

The last test uses the actual budget as in
[#8252](https://github.com/isogeny-labs/crypto/pull/8252).
All displayed bounds hold strictly in our example.

## The table

Take v_i to be the three bits of i, in order from 0 through 6.
The vertices 0,1,2,4 are affinely independent. Divide this symmetric
integer array A by **100029956**, the sum of all 49 entries.

    9335657 7721576 8343305       0 2188    0    0
    7721576 7830963  185705 8250375    0 1979    0
    8343305  185705 8419248 8239354  785    0  980
          0 8250375 8239354 8933504    0 1118    0
       2188       0     785       0 2516 3245 2072
          0    1979       0    1118 3245 1995  157
          0       0     980       0 2072  157  395

The row sums before normalization are 25402726, 23990598,
25189377, 25424351, 10806, 8494 and 3604. The four large masses
are unequal. Every binary projection direction has a pair differing
by a factor above 1.00032, consistent with
[#8260](https://github.com/isogeny-labs/crypto/pull/8260).

For 0<t≤1 multiply each entry touching a vertex in {4,5,6} by t
**once**, even if both endpoints are in that set. Normalize by

    T(t) = 100000002 + 29954 t.

Thus the total mass of the last three vertices is 22904 t/T(t).
It can be arbitrarily small. The zero endpoint is excluded because
the seven marginals must be positive. For a fully positive example,
instead take t=1, replace every zero of A by 2⁻⁴⁰, then normalize
by the new sum. The exact rational check below includes this variant.

The search minimized a smooth approximation to the largest test
value over logarithms of symmetric cell weights. The useful region
had most of its mass on a square face. Increasing the tiny entries
before rounding made a small integer witness possible. The proof
uses only the displayed array and inequalities.

## A uniform integer certificate

The following are upper bounds rounded upward, including the rounding
of each individual cost before summation. The family row includes t=1.

| Range | Largest row sum | Largest difference sum | Circle sum |
|---|---:|---:|---:|
| t=1 | 1.99899319 | 1.99607085 | 1.99776930 |
| 0<t≤1 | 1.99899760 | 1.99607542 | 1.99777455 |

To verify the family without sampling, let B_i(t) be the unnormalized
row sum after removing a factor t from each light row (i≥4).
Let C_w(t) be the unnormalized label sum after removing a factor t
from labels crossing the two layers. A difference determines whether
its endpoints are in different layers by its high coordinate.
Both B and C are affine and nondecreasing. For C the terms that
retain a factor t are exactly those with both endpoints light.

For every positive cell the powers cancel, giving

    z_ij(t) = T(t) A_ij² / (B_i(t) B_j(t) C_w(t)).                  (2)

For a cross-layer cell one t comes from the light row and one from
the label. For a light-light cell both come from the rows. This
explains why the costs at the small vertices still matter in the
limit. Every denominator used in (2) stays positive down to zero,
as the integer checker verifies.

Split [0,1] into 128 equal intervals. In (2) take T at the right
endpoint and all three denominator factors at the left. The checker
stores these four endpoint quantities multiplied by 128. It rounds
each resulting upper bound up to a multiple of 1/Q, Q=10⁸. If the
rounded costs are U_ij/Q, put L=QM and form the integer

    P_i = ceil(2 L² U_ii / (2 L² − Σ_j U_ij²)).

The denominator is checked positive. Monotonicity bounds the circle
sum by Σ P_i/Q. The row and label bounds use the U directly.
Differences are grouped by reading bits in base three, which is
injective on signed digit differences in {−1,0,1}³. Signed 128-bit
products suffice. The largest numerator for U is below
10⁸ · (128 · 101000000) · (10⁷)² · 128² < 2¹²⁷.

## Minimality

Fewer than four sites cannot span affine dimension three. At four,
affine independence makes all nonzero directed differences unique.
Set d_i=√z_ii. Summing the marginal identities divided by m_i gives

    4 = Σ_j m_j (d_j Σ_i d_i + Σ_{i≠j} z_ij)
      ≤ M + max_j d_j Σ_{i≠j} d_i
      ≤ M (1 + √3/2) < 4.

Indeed q_ii/m_i=d_i Σ_j m_j d_j and for unique nonzero differences
q_ij/m_i=m_j z_ij. The last bound uses Σ d_i²≤M and Cauchy.
The five-site exclusion is from
[#8249](https://github.com/isogeny-labs/crypto/pull/8249) and the
six-site exclusion from [#8256](https://github.com/isogeny-labs/crypto/pull/8256).
The latter already excludes the weaker circle test at budget two
with strict local bounds. Those earlier proofs supply the lower
bound. The present replay verifies the upper bound independently.

## Replay

Run `sh docs/light-triangle/replay.sh` with GNU C++17 and the GMP
C++ development library. The script runs UBSan and compares the
report with [check.txt](check.txt). The second implementation uses
GMP fractions, the original normalized law and explicit three-vector
differences. It checks t=k/257 for 1≤k≤257 and t=2⁻¹⁰⁰, plus the
positive variant. The interval calculation proves coverage between
these independent checks.
