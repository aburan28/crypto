# A matrix test for circle fibers

We study the necessary probability inequalities from
[#8251](https://github.com/isogeny-labs/crypto/pull/8251).
There are two results for three-dimensional logarithmic images.

* **Triangular prism.** No table passes at budget M=2 if in
  each of the three parallel pairs both masses differ from
  their pair average by at most 1/2100 of that average. The
  three pair totals are arbitrary positive numbers. No symmetry
  of transition probabilities is assumed.
* **Binary cube.** With uniform masses, the least budget for
  which a table passes is the positive root of
  571 M² − 1028 M − 128 = 0, between 1.91727 and 1.91728.
  We give the minimizing symmetric table and prove optimality
  even among nonsymmetric transitions with a symmetric joint law.

The prism exclusion is computer-assisted. The cube result is
analytic. Both refer to the class tests below. A passing table
need not admit any geometric realization. Prisms with larger
within-pair imbalances and general rank reduction remain open.

## The matrix and averaging

Let q be the symmetric joint probability table of classes I,J
with positive masses m_i, and set W=v_J−v_I for distinct class
values v_i. Write s_w=P(W=w) and

    z_ij = q_ij²/(m_i m_j s_w),       w=v_j−v_i,
    d_i = √z_ii,    E_i = Σ_j z_ij².

Absent labels have cost zero. Require

    Σ_j z_ij ≤ M,      Σ_{ij of difference w} z_ij ≤ M,          (1)
    d dᵀ + diag(E_i/(2M)) ≼ M Id.                                (2)

Here ≼ means the difference of right and left is positive
semidefinite. In the complex ratio problem, classes are values
modulo torsion of x/x₀ or (1−x)/(1−x₀). For a finite maximizer
of norm C≥1/√2 these tests are necessary at M=1/C²≤2.

Indeed (1) is the pair of local bounds in
[#8249](https://github.com/isogeny-labs/crypto/pull/8249).
At fixed complementary label t, the map x ↦ tx+1−t sends each
source circle to a circle with nonzero center. At most two
points lie on a given target circle. As proved in #8251, this
forces the conditional squared mass sum in class i to be at
least E_i/(2M²). Removing self-pairs in the zero-difference
Cauchy bound then gives

    Σ_i d_i²/(1−E_i/(2M²)) ≤ M.                                  (3)

By (1), E_i≤M². Conjugating (2) by the inverse square root of
the positive diagonal M Id−diag(E_i/(2M)) proves equivalence
with (3). This works in any dimension. In particular for real b
and any array A the necessary test

    bᵀ(d dᵀ)b + Σ_ij b_i² (2 A_ij z_ij−A_ij²)/(2M) ≤ M ‖b‖²

is linear in the product and cost variables of #8249. Choosing
b=m in (2) yields s_0 + Σ m_i² E_i/(2M) ≤ M Σ m_i².

Consider a finite symmetry group permuting values and preserving
difference equalities in both directions. Average the transported
tables and let m' be the averaged masses. Suppose each transported
mass is at most L times the corresponding m', L≥1. The average
passes at budget L² M. To see this, prime the quantities of the
average and denote averaging by an overbar. Cauchy on q²/s gives
z' ≤ L² overline(z) entrywise. Since s_0 is unchanged, d' ≤ L
overline(d). Thus E' ≤ L⁴ overline(E). Test (2) on nonnegative
b, using convexity of the squared scalar product, and apply
the averaged inequalities. This suffices since replacing b by
its absolute value only increases the left side. In particular
averaging at fixed masses loses nothing. Passing is monotone
in the budget, so we can always increase it.

## Prism reduction

Use the values (base i, bit) with three affinely independent
bases and an independent bit direction. Reflect all bits at
once and average. Under the stated hypothesis, 2(1+1/2100)²
is below

    K = 1001/500.

It suffices to rule out reflected tables at K. Write p_i for
pair totals in decreasing order. Each endpoint has mass p_i/2.
At one endpoint in pair i denote the square roots of stay and
flip costs by a_i and b_i. For each j≠i denote the same-bit
and opposite-bit costs to pair j by c_ij and e_ij. These are
symmetric in i,j. Put h_ij=c_ij+e_ij. By (1) and (3),

    r_i = a_i²+b_i²+Σ_{j≠i} h_ij ≤ K,     Σ b_i² ≤ K,
    Σ a_i²/(1−E_i/(2K²)) ≤ K/2,          E_i ≥ r_i²/6.         (4)

Here E_i is the energy of one endpoint. The flip difference of
a fixed sign occurs once per pair, and stays occur twice.

The conditional probabilities out of one endpoint sum to

    1 = a_i(p·a) + b_i(p·b)/2 + Σ_{j≠i} p_j(c_ij+e_ij/2).       (5)

Indeed the square roots of stay mass and one signed flip mass
are p·a and (p·b)/2 respectively, by summing the defining
probabilities. A same-bit interpair difference occurs twice
with equal probabilities. A bit-changing interpair difference
occurs once. These facts give the last two coefficients.

### A three-dimensional certificate

Choose t=0 or 1 and put

    l = (1+t p₁/2, 1−t p₂/2, 1−t p₃/2),   H=(l pᵀ+p lᵀ)/2.

Then l_i p_j+l_j p_i ≤ p_i+p_j for i≠j. Multiply (5) by l_i,
sum and bound the interpair terms by Σ p_i(r_i−a_i²−b_i²).
With δ_i=K−r_i this yields

    Σ l_i ≤ K−p·δ + aᵀ(H−diag p)a + bᵀ(H/2−diag p)b.           (6)

It suffices to find positive u,v such that

    H ≼ diag(p_i+u+min(0.09u,p_i/2)),
    H ≼ diag(2p_i+v),
    Σ l_i > K(1+(u+v)/2).                                      (7)

For the first inequality's extra term let f(r)=1/(1−r²/(12K²)).
Convexity and the tangent at K give f(r_i)−1 ≥ 0.09−0.1δ_i
since f(K)=12/11 and f'(K)=24/(121K). Set
g_i=min(0.09u,p_i/2). Since f≥1 and g_i/0.09≤u,

    g_i a_i² ≤ u(f(r_i)−1)a_i² + (0.1/0.09)g_i δ_i a_i²
             ≤ u(f(r_i)−1)a_i² + p_i δ_i,

using a_i²≤K/2. By (4), Σ f(r_i)a_i² ≤ K/2. Thus the a term
in (6) costs at most uK/2+p·δ and the b term at most vK/2.
This contradicts the last inequality in (7).

### Integer verification of (7)

The checker covers 0≤p₂≤1/2, 0≤p₃≤1/3, p₁=1−p₂−p₃ with
outward integer endpoints at scale B=100000. It discards boxes
only when ordering is impossible. In each remaining box it
bounds p and l componentwise, taking upper endpoints in H and
lower endpoints on the diagonal right sides. Dominating H
entrywise suffices because the vectors tested are nonnegative.
It rounds the minimum bonus down. The resulting difference
matrices scaled by 4B² have integer entries, and all three
leading principal minors are checked positive using signed
128-bit arithmetic. The scalar comparison uses a lower bound
on Σ l_i. Binary search merely proposes u, and v uses the
remaining scalar allowance. Both matrices are rechecked before
acceptance. If neither t works, both halves of a coordinate split
must pass. This covers arbitrarily small positive pair totals.

## Sharp cube budget

Average over bit permutations and independent bit reflections.
Uniform masses remain uniform. Write the transition probabilities
**per destination** at distances 0,1,2,3 as x,y/2,z/4,w/8.
These variables are the costs because label multiplicities are
8,4,2,1. Thus the tests become nonnegativity and

    x + 3y/2 + 3z/4 + w/8 = 1,
    x + 3y + 3z + w ≤ M,     4y, 2z, w ≤ M,
    8x + (x²+3y²+3z²+w²)/(2M) ≤ M.                            (8)

It suffices by monotonicity to examine 1.9≤M≤2. Consider

    X=(16−7M)/12,    Y=M/4,    Z=(M/4−X)/3,    W=0.

This satisfies the first two lines, with the row sum and 4Y
tight. It minimizes the last left side there. Indeed subtract
the row bound from four times normalization to obtain

    Δ=x−X ≥ Y−y+w/6 ≥ 0.

Also z−Z=−4Δ/3+2(Y−y)−w/6 ≥ −7Δ/3. By the tangent bounds on
squares the energy can decrease by at most (6Y+14Z)Δ, strictly
less than 16MΔ for Δ>0. If Δ=0 all entries agree. Therefore
the final test is possible exactly when

    2M(8X−M)+X²+3Y²+3Z² = (128+1028M−571M²)/54 ≤ 0.

The sign changes once in the interval, proving the claimed
minimum. This is sharp for (1)–(2), not a sharp value of C.

## Replay

Run `sh replay.sh` here. The C++17 verifier covers the prism
triangle with integer certificates, then independently computes
cube labels, costs and residuals from 1,001 rational transition
tables and brackets the root. The interval argument for the
cube is analytic and does not rely on sampling.
