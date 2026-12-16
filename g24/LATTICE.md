# One prescribed ordering with projection at the S scale

This is an example for a particular injection. It gives both a positive result below the single-graph exponent and a counterexample to extending a uniform-sample support bound to every balanced code.

## Model and results

Fix m≥3. For an additive group of prime order r fix an element G of order r. Use the prescribed code c in [0,r) of the point (c−(r−1)/2)G. In the abstract additive field this is a shift. On an elliptic curve decoding a word uses a scalar multiplication, and computing the word from a point entails the unknown group index. The [cost calculation](COSTS.md) uses witnesses for the index and explicitly charges that multiplication. This injection has a short description and a polynomial-size checkable graph. It offers no fast forward encoding of an arbitrary curve point. Ordinary compressed point codes have no such assumed order.

Use hash prime r, K=m, bucket i=c mod m for 0≤i<m, and independent uniform nonzero slopes a_i and uniform offsets b_i. Retain if v=(a_i c+b_i) mod r lies in [0,L), so the expected total size is the integer L. Each bucket has either floor(r/m) or ceil(r/m) inputs. Use all choices of one retained point per bucket. Allow either

* three tags with weights all +1, or
* two tags with two multisets, all +1 and all −1.

Thus F=1/m! or 2/m!, respectively. Both choices obey the total conditions of [G23](../g23/THEOREM.md). The second choice has different totals even though the point rows of the two types are opposite for a common tuple. A tuple generally hits different target values under those signs.

Put X=r/m, Y=L, U=(r−m)/(2m), V=(L−1)/2 and D₀=mU. For T expressed as a field coordinate relative to G, let D(T) be the unique integer in [0,r) with

    m D(T) + C ≡ T mod r,              C=Σ_{i=0}^{m−1}(i−(r−1)/2)=−m D₀.

Call a tag central when |D(T)−D₀|≤δ r with δ=1/(1000m). This purely analytical condition has probability 2δ+O(1/r) under an independent uniform tag. It is invariant under T↦−T for large r because 2D₀=r−m is integral. One need never test centrality to run an incidence trial.

For distinct nonzero central tags and L=o(r), the following statements hold.

1. If L^(m−1)/r→∞, then g=1 with probability 1−o(1) over the hashes, uniformly in these tags. A sufficiently large constant multiple of S=(r/F)^(1/(m−1)) gives probability at least 1−ε for any prescribed constant ε>0. In particular uniform targets give constant success without rejection by group index.
2. If m≥4 and L^(m−2)/r→∞, then with probability 1−o(1) over the hashes there is a useful certificate of O_m(log r) rows. For independent uniform targets conditioned on distinctness, nonvanishing and centrality, [the direction bound](LOWER.md) matches this up to constants. See [the binary argument](SHORT.md).

For m≥5, choose 1/(m−2)<a<2/m and L≈r^a. The second conclusion gives logarithmic support on an event of fixed positive probability. Uniform injection with the same sizes instead has a power-law lower bound with high probability even conditional on the same central event. The prescribed order matters. The example gives no support upper bound of logarithmic size at S.

## Lattices and the small-basis event

Write c=i+m u. In each slot the permitted pairs (u,v) are the intersection of the integer rectangle

    0≤u≤floor((r−1−i)/m),          0≤v≤L−1

with a translate of

    Λ_i = { (s,t)∈ℤ² : t ≡ m a_i s mod r }.

The translate satisfies v≡a_i(i+m u)+b_i. For an index set I of size h≥2 define the integer lattice

    Γ_I = { (s_i,t_i)∈⊕_{i∈I} Λ_i : Σ_{i∈I} s_i = 0 in ℤ }.

Always measure real sizes after dividing first coordinates by X and second coordinates by Y. Use the maximum norm for boxes. The following basis bounds also hold in Euclidean norm with constants depending on m. For any fixed small τ>0 and μ_h=L^h/r sufficiently large, the probability that Γ_I lacks an integral basis of scaled size at most τ is

    O_{m,τ}( μ_h^(−1/(2h−2)) ).

For an individual Λ_i the bound is O_{m,τ}(1/L). They require only the slopes. The offsets may take arbitrary values.

**Proof.** In the real hyperplane eliminate one s coordinate, changing metric constants by bounded factors. The dimension is d=2h−1. The h congruences have index r^h because the t coordinates are free before imposing them. The scaled covolume is Θ_m(r^h/(X^(h−1)Y^h))=Θ_m(1/μ_h). In a ball of radius z<1, all unscaled coordinates have absolute value <r. A nonzero slot must have both coordinates nonzero. For j such slots the number of candidates is bounded by O_m((zX)^(j−1)(zY)^j), since the last s is forced. For each candidate the slope probability is (r−1)^(−j). There are no j=1 candidates. Hence the chance of a nonzero vector of scaled norm ≤z is bounded by

    O_m( Σ_{j=2}^h z^(2j−1) L^j/r ).

Take z=A μ_h^(−1/(d−1)) for a sufficiently large constant A depending on m,τ. Then z² L=A²(r/L)^(1/(h−1))≥1, and the sum is O_{m,A}(μ_h^(−1/(d−1))). By [Minkowski's second theorem, Theorem 2](https://mathweb.ucsd.edu/~jverstra/minkowski.pdf), the product of successive minima of a fixed unit ball is at most a dimension constant times the covolume. If the first exceeds z, the last is at most O_m(1/(μ_h z^(d−1)))=O_m(A^(−(d−1))). The single-slot case has dimension two and covolume m/L. Use z=A/L and the direct probability bound O_m(z²L).

For clarity, d independent short vectors alone might generate a proper sublattice. A basis of size O_d(λ_d) for last Euclidean minimum λ_d follows inductively. A shortest nonzero vector is primitive and extends to an integral basis by the Euclidean algorithm in lattice coordinates. Project orthogonally along it. The resulting lattice has last minimum ≤λ_d. Lift an inductive basis, reducing each component parallel to the shortest vector to at most half its length. The lifts with that vector form a full basis, as claimed. Increase A for the desired τ. A lattice with such a basis has covering radius at most dτ by rounding coordinates. The same holds on every translated real affine subspace containing a lattice coset.

In what follows intersect the basis events for the single slots, all h=m−1 subsets and the full h=m set. In the second theorem also use all h=m−2 subsets. Their number is bounded. One can take τ=δ/(10⁵m⁴). For growing μ_h the failure probability tends to zero. At L≥C_m S the worst μ_{m−1} is at least a constant growing with C_m.

## Local equations on one central slice

Use the all-positive type and the first tag T₁. Rows with integer sum Σu_i=D(T₁) are genuine rows. For fixed D(T₁) their unrestricted integer solutions form a coset of Γ_all because every integer u_i permits an integer v_i. The all-slot center (U,V) displaced by (D(T₁)−D₀)/m in each first coordinate lies on the real slice, with scaled displacement at most δ. Thus there is an actual row within 2δ of the center. This works on every required signed slice. For any prescribed single slot in its coset within scaled distance 1/8 of the center, the other m−1 slots can complete the first slice inside distance 1/4 of their centers. Indeed distribute the remaining displacement equally among them and round in Γ_{−i}, where −i denotes omission of i. The real shift in any of them has scaled size at most (mδ+1/8)/(m−1). Rounding adds ≤2mτ. The rectangles contain the entire scaled 1/3 boxes for large r.

Let f_i denote candidate labels on retained points of slot i satisfying every tagged row equation for some z. Fix i. For each j≠i take a small homogeneous movement g_j from Γ_{−j}, with zero in slot j. Put h=m−1. From a first-slice completion at point x of slot i, all 2^h subset sums of the g_j stay in the rectangles if the g_j have size ≤τ. Alternating the row equations over that cube cancels every other slot because slot j misses movement g_j. The constant right side cancels as well. With π_i the projection to slot i,

    ∏_{j≠i} Δ_{π_i g_j} f_i(x) = 0,           Δ_v f(x)=f(x+v)−f(x).     (1)

We need this with arbitrary sufficiently small steps of Λ_i. The projection of Γ_{−j} onto Λ_i is onto over the integers. Given (s,t) in slot i, use a third slot to absorb −s and any compatible second coordinate. Hence the projected **basis** generates Λ_i. To express a given short step v as a path in its signed generators, write v=Σ n_l p_l with n_l≥0 after absorbing signs. Interleave the n_l copies at times k/n_l for k=1,…,n_l, resolving ties in any order. Every partial sum lies within (2m)τ of the segment from 0 to v, because each coefficient differs from its simultaneous real interpolation by at most one. This assertion bounds the excursion even if the path is very long.

For each j take such a path for any step v_j of size ≤δ. Expand Δ_{v_j} as the telescoping sum of translated single-step differences. Their product is a sum of instances of (1) at starting points displaced from x by at most h(δ+2mτ). Each instance can use its own completion of T₁. In particular for every x within 1/16 of the center,

    Δ_{v_1} … Δ_{v_h} f_i(x) = 0        whenever all steps have size ≤δ.   (2)

Steps and starting points here use the slot lattice and its affine coset respectively. Only the selected slot follows the long paths. No simultaneous excursion in the other slots is required.

## From local polynomials to the tag equations

Choose an origin o_i in each slot coset within 2τ of the center. Use the two short basis vectors of Λ_i as coordinates relative to this origin. All polynomial arguments are in these **abstract integer coordinates reduced modulo r**. Reducing the two ambient components (u,v) directly would collapse a dimension.

On a translated h-by-h grid of consecutive basis coordinates there is a unique polynomial of individual degrees <h agreeing with the labels, by interpolation since r>h. Equation (2) with the same basis direction h times gives zero h-th forward difference. The next row or column in either direction is determined by the preceding h values, with unit leading coefficient up to sign. Thus adjacent grids inside the region of validity have identical interpolating polynomials. Any coset point within 1/32 of center can be reached from o_i using the interleaving argument on the two basis vectors. The path, and its translated grids with one extra row or column, lie within 1/16. It follows that f_i equals one polynomial P_i on the entire inner 1/32 box.

Take a first-slice row near center as above and vary it on a full grid of side 2h+1 in a short basis of Γ_all. The rows stay in the inner boxes since at most (2m−1)2hτ is added. On that grid ΣP_i=z₁. The total degree of the difference polynomial is at most 2(h−1), so interpolation gives this identity on the full affine parameter space over F_r. The image of that space is exactly the hyperplane Σu_i=D(T₁) in abstract coordinates. Indeed the integer functional Σs_i on the direct sum of slot lattices maps onto ℤ. Its kernel has the chosen basis, which extends by one vector of functional value 1 to an integral basis of the direct sum. Reducing this change of basis preserves its rank modulo r. Likewise each first-coordinate map within one slot is primitive. Use u_i and a complementary variable as field coordinates there.

Varying the complementary variable freely shows each P_i depends only on u_i. For any two slots the u values are independent free parameters since a third slot can absorb their sum. Translating those two entries by +d and −d shows each one-variable difference is constant, the same increment for all slots. Additivity in the prime field gives

    P_i = λ u_i + β_i.

For each required sign ε=±1 and tag T a central row on Σu_i=D(εT) exists. Its evaluation is

    z_T = ε(λ D(εT) + Σβ_i) = (λ/m) T + ε(Σβ_i − λ C/m).

For both signs the last parenthesis must vanish, since r is odd. With only positive rows a common intercept is allowed. Actual point labels, and constant labels in the latter case, achieve all these evaluations. Thus the evaluation spaces have dimension one and two respectively. By [the projection identity](../g22/RANK.md) the projected dimension is exactly one. The conclusion concerns evaluations. In particular one may add a constant to each slot with sum zero, giving at least m−1 invisible directions when each bucket is occupied.

[Short certificates with additional density](SHORT.md) · [Tests](README.md)

## A deterministic failure event specific to this encoding

The constant probability qualifier matters even with all list entries available. The sum of the m maximum allowed u values is r−m, since the bucket sizes sum to r. A positive row at T therefore has exactly the integer sum D(T) whenever it exists. For D(T)≤r/(8m) every slot lies in the low part u≤r/(8m). For r−m−r/(8m)≤D(T)≤r−m every slot is within r/(8m) of its maximum. The low and high parts are disjoint for large r.

For three positive tags take the first two low and the third high. Labels zero on low points and 1/m on high points admit the evaluation (0,0,1), independent of the unavoidable T and constant evaluations when the first two targets differ. For the two signed tags take both low. The negative rows lie high because D(−T)=r−m−D(T) in this range. Labels 1/m on low points and −1/m on high points give the additional evaluation (1,1) for distinct targets. Extend the labels arbitrarily elsewhere. Both events force g=0 regardless of the seed or the size of the list, including empty blocks, and have probability bounded below by positive constants for independent uniform tags. These statements refer to the particular K=m assignment and weights of this example.
