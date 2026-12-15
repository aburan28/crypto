# The six-value boundary for the two local inequalities

The local inequalities of [#8249](https://github.com/isogeny-labs/crypto/pull/8249)
alone **cannot eliminate rank three**. At six values there are 14
candidate collision patterns up to relabeling. None passes with
equal masses, but a triangular prism passes with rational unequal
masses. This is a sharp minimum for these strict tests, using the
five-value exclusion in #8249 and the four-value argument in
[#8248](https://github.com/isogeny-labs/crypto/pull/8248).

We also prove a necessary concentration inequality at every size.
It rules out even slightly nonuniform three-dimensional cubic grids
of side at least three. The binary cube passes with uniform masses.

These are statements about one difference label. They do not
construct a maximizing ratio matrix, impose a second complementary
label simultaneously, or improve the support cutoff in
[#8247](https://github.com/isogeny-labs/crypto/pull/8247).

## Setup

Take distinct values v_i in real affine three-space spanning it.
Let q be a symmetric probability table for I,J, with positive
row masses m_i. Put W=v_J−v_I, s_w=P(W=w), and

    z_ij = q_ij²/(m_i m_j s_w),   w=v_j−v_i,

with zero at absent labels. Require for some M<2

    Σ_j z_ij ≤ M,     Σ_{ij of difference w} z_ij ≤ M.          (1)

These are necessary in the complex ratio problem with M=1/C²
if the maximal norm C exceeds 1/√2. In that application the
values are additive logarithms of x/x₀ or (1−x)/(1−x₀).
The local bounds follow by grouping the tuple law by destination
or difference as in #8249. Conversely for this note only (1) and
the probability assumptions are imposed. The identity

    √s_w = Σ_{ij of difference w} √(m_i m_j z_ij)              (2)

also gives the stationarity expansion of #8249 after multiplying
by a summand and summing over destinations.

## Active collisions generate all affine relations

Use only directed edges of positive q. For equal differences
v_j−v_i=v_l−v_k span the vectors e_j−e_i−e_l+e_k in a space L.
For any number n of values,

    L = {a : Σ a_i=0 and Σ a_i v_i=0},     dim L=n−4.

Indeed L is contained in the right side. Centered functions in
its orthogonal complement have increments determined by W. Let
their dimension be d and take an orthonormal basis f_h under m.
The uncentered squared Hilbert–Schmidt norms of conditional
expectation for IJ and IW are respectively Σ z_ij s_w and
Σ z_ij m_j, both ≤ M by (1). Constants cost one in each.

Write τ=Σ_h E[f_h(I) f_h(J)]. Then |τ| ≤ √(d(M−1)) by Cauchy.
By symmetry the odd part under W ↦ −W of E[f_h(I)|W] equals
(f_h(I)−f_h(J))/2. Its squared norm summed over h is (d−τ)/2,
at most M−1. Thus d ≤ 4(M−1)<4, while affine functions give
d≥3. Since d=n−1−dim L this proves the claim. In particular
extra affine relations invisible to the active collisions are
impossible, even in the abstract model.

## Six values

Now L is a plane. Nontrivial collisions give precisely midpoint
or parallelogram relations up to sign. Enumerate pairs among the
60 midpoint and 45 parallelogram vectors. Distinct normalized
vectors are independent. Reject spans containing a point
difference e_i−e_j and collect all relations in each remaining
span. The quotient of the six coordinate vectors by that span
realizes exactly these collisions and has affine dimension three.
Canonicalize the sorted relation lists over all 720 permutations.

The result is **3,315 labelled patterns in 14 orbits**. Lines
1–14 of [check.txt](check.txt) give orbit index, orbit size,
the sum of the six largest directed difference multiplicities
(including zero), then every nontrivial relation. For example
25=34 means v₂+v₅=v₃+v₄. These are candidate patterns of the
values, not classifications of which individual edges are active.

The checker uses Gram determinants for membership, then solves
for pivot coordinates to realize the representatives independently.
It recovers the lists by comparing actual differences and checks
each orbit size by counting stabilizing permutations.

## A necessary concentration test

Let B_w=Σ_{ij of difference w} m_i m_j be the difference law of
two independent draws. Its n largest atoms must sum to **more
than half**. Indeed by (2) and Cauchy, s_w ≤ B_w Z_w where Z_w
is the sum of z at w. Each Z_w ≤ M and Σ Z_w ≤ nM by (1).
Filling the largest atoms first gives

    1 ≤ M Σ_{top n} B_w.

More generally for real u_i, the square of Σ m_i u_i is bounded
by M times the sum of the n largest values of

    Σ_{ij of difference w} m_i m_j ((u_i+u_j)/2)².

To see this write the mean as the q-expectation of the symmetrized
test, substitute q_ij=√(s_w m_i m_j z_ij), apply Cauchy first over
w using Σ s_w=1, then within each difference as above.

If m_i ≤ K/n, the unweighted test requires the n largest
multiplicities to sum to more than n²/(2K²). For six values
the census maximum is 18, excluding uniform masses in every case.

## A rational triangular prism

Take the three pairs (0,1), (2,4), (3,5) based at 0,e₂,e₃,
each with step e₁ in three dimensions. This is orbit 13.
Divide the following table by 1,082,012.

       5000   6000   3000   3000      1      1
       6000   5000      1      1   3000   3000
       3000      1  99000  90000  70000      1
       3000      1  90000  99000      1  70000
          1   3000  70000      1  99000  90000
          1   3000      1  70000  90000  99000

All entries are positive. The checker rounds each rational cost
up to a multiple of 10^−9 by integer division. Every sum in (1)
is at most 1.983441160.

Even the requirement that actual points differ can be met on
this axis. Replace each value by h=512 copies indexed by ℤ/h,
and record the copy difference as part of W. Distribute each
off-diagonal cell uniformly across h² pairs, each diagonal cell
across h(h−1) distinct pairs. Point masses divide by h. For
nonzero base difference the new z is z_ij/h, and for zero base
difference it is z_ii/(h−1). Row sums are unchanged and label
sums increase by at most h/(h−1), still giving M=1.99.
One can encode these points as 2·3^a·5^b·7^c times the h-th roots
of unity for coordinates (a,b,c). Unique factorization identifies
the quotient label exactly. The complementary quotients and the
extremal product law are not certified by this lift.

## Cubic grids of arbitrary side

On the binary cube use uniform masses. Conditional on I, give
probability 0.24 each to staying and to the three neighbors, and
0.01 each to the other four vertices. For Hamming distance r
the difference multiplicity is 2^(3−r). The label sum is eight
times the transition probability, and the row sum is 1.88.

For a grid of side l≥3, n=l³, even m_i ≤ 1.01/n is impossible.
For l=3 the top 27 multiplicities sum to 349, which suffices.
For l≥4 let F(x)=Π_i (1−|x_i|) on [−1,1]³. The multiplicity at
integer difference w is n F(w/l). The top n sum divided by n²
is at most

    t + l^(−3) Σ_w (F(w/l)−t)_+,      t=3/10.

The sum with its prefactor is the product trapezoidal rule since
boundary values vanish. Its excess over the integral is at most
3/(4l²). In one coordinate the section is (A(1−|x|)−t)_+.
The origin is a mesh point. Each of at most two remaining kinks
contributes an area at most A/(8l²) by the triangle formula.
Replace the three quadratures successively by integrals. In the
other coordinates A is a product of tents, each integrating and
summing to one.

Writing s=log(10/3), t plus the integral is

    −1.1 + 0.09(7+6s+2s²) < 0.443.

Indeed by symmetry substitute 1−|x_i|=exp(−y_i) and integrate
8(exp(−2u)−t exp(−u))u²/2 from 0 to s, with u=Σ y_i.
The degree-six exponential sum at 1.205 exceeds 10/3, so
s<1.205. Finally 1.01²(0.443+3/64)<1/2, contradicting the test.

Run `sh replay.sh` here for the C++17 census, rational bounds,
and direct checks at sides two and three.
