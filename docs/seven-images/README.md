# Seven values in affine dimension three

**Every passing seven-value table has a mass greater than √(2/97).**
This excludes uniform masses and a neighborhood of them, even if the
transition law has no extra symmetries. We classify the possible
difference equalities and obtain stronger bounds off the punctured cube.

| Pattern class | Orbits | Necessary largest mass |
|---|---:|---:|
| Some site occurs in no nontrivial relation | 64 | > 1/4 |
| All sites occur, top seven multiplicities sum to at most 23 | 83 | > 1/√46 |
| Cube minus one vertex | 1 | > √(2/97) |

The minimum size for the strict tests remains **seven or eight** by
[#8256](https://github.com/isogeny-labs/crypto/pull/8256) and the cube in
[#8252](https://github.com/isogeny-labs/crypto/pull/8252). The census
covers patterns of values. Feasibility with general unequal masses
remains open. We give a polynomial reduction for the three exceptional
binary patterns below. No geometric realization or global norm bound
is claimed.

## Tests and census

Take seven distinct real vectors v_i of affine dimension three and a
symmetric probability table q with positive row masses m_i. Let s_w
be the mass of directed difference w=v_j−v_i. Put

    z_ij = q_ij²/(m_i m_j s_w),    d_i = √z_ii,
    R_i = Σ_j z_ij,    E_i = Σ_j z_ij²,    Z_w = Σ_{ij of difference w} z_ij.

Absent labels have zero cost. Require R_i,Z_w ≤ M for some M<2
and use the relaxed circle inequality Σ d_i²/(1−E_i/8) ≤ 2.
This follows from the circle test at M. By weighted Cauchy applied
to Σ d_i, it implies

    (Σ d_i)² ≤ 14 − Σ E_i/4.                                      (1)

By the active-collision lemma of
[#8250](https://github.com/isogeny-labs/crypto/pull/8250), repeated
differences on positive edges span the affine relation space. Indeed,
centered functions annihilating the collisions have increments determined
by the difference. The odd conditional projection estimate there bounds
their dimension by 4(M−1)<4. Affine functions already give three.
Thus the relation space has dimension 7−1−3=3.

There are 105 possible midpoint relations and 105 parallelograms up to
sign. Start with seven coordinate vectors. To impose a relation whose
current vector sum is u≠0, choose k with u_k≠0 and replace every site
v by u_k v−v_k u. This linear map has kernel exactly the line of u.
Reject identifications of sites. Close by collecting all relations that
now vanish. The closure spans the imposed space since it includes the
generators. At each rank extend every orbit representative by every
independent relation and minimize the sorted closure under all 5040
permutations. This suffices by induction since a valid triple has valid
prefixes and relabeling transports every extension. The final quotient
has affine dimension three and realizes exactly the prescribed equalities.

[check.txt](check.txt) lists 441,945 labeled closures in 148 orbits.
Each row gives the ID, orbit size, number of unordered bases in the
closure, number of distinct binary codes, maximum even partition size,
then the descending multiplicities of nonzero differences **up to
sign** (one digit per pair of labels) and the full closure. For example
46=55 means v₄+v₆=2v₅. To get the directed list double every entry's
frequency and add a single 7 for zero.

Run `sh docs/seven-images/replay.sh` with a C++17 compiler and UBSan.
The checker independently reconstructs closures by grouping the 28
unordered pair sums including doubles. A direct traversal of all triples
counts 1,100,820 independent triples avoiding site identifications.
The sum of orbit sizes times basis counts agrees, using stabilizers for
orbit sizes and positive Gram determinants for independence. The checker
also matches orbit 147 to the actual binary cube with 111 removed.

## Concentration proof

Write h=max m_i and k_w for the number of directed pairs of difference w.
Summing square roots gives √s_w=Σ √(m_i m_j z_ij) on that label.
For a site i in no relation every outgoing nonzero label is unique.
Divide its row mass identity by m_i to get

    1 = d_i Σ m_j d_j + Σ_{j≠i} m_j z_ij
      < d_i √(2h) + h(2−d_i²) ≤ 1/2 + 2h.

Here Σ m_j²≤h and Σ d_j²<2. The final inequality completes a square.

In general 1=Σ s_w ≤ h² Σ k_w Z_w by Cauchy. Each label costs
less than two and total cost is less than fourteen, so filling the
seven largest multiplicities to two gives a strict upper bound on
Σ k_w Z_w. This proves the second row of the table. The census checks
the split into all three rows directly.

For orbit 147 write Z=Z_0 and let X be total cost on the six directed
labels of multiplicity three. All other nonzero labels have multiplicity
at most two. Keep the zero label separate to obtain

    1/h² ≤ (Σ d_i)² + Σ_{w≠0} k_w Z_w
         < (Σ d_i)² + 28 − 2Z + X.

Using (Σ d_i)²≤7Z and X≤12 gives 40+5Z as an upper bound.
For a second bound use z²≥2az−a² on the 18 cells of multiplicity
three with a=2/3 and on the seven diagonal cells with a=2/7. Hence

    Σ E_i ≥ 4X/3 − 8 + 4Z/7 − 4/7.

Substituting in (1) and again using X≤12 gives (365−15Z)/7.
The smaller of the two bounds peaks at Z=17/10 with value 97/2.
This proves the last row, strictly, and 97/2<49.

## Binary codes and two markers

Even subsets are binary indicators annihilating every relation modulo
two. The checker enumerates all 128 masks. In every orbit exactly 16
are even, including the constant indicators. Membership in a basis
modulo constants therefore gives three bits. Equality of codes is
equivalently indistinguishability by all even sets.

| Distinct codes | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|
| Orbits | 65 | 61 | 19 | 3 |

The codes span binary affine three-space. With at most six codes,
project along a line joining two missing codes as in #8256 to get
three nonempty even blocks. With seven codes, every nonconstant even
indicator has weight three or four, so only two blocks are possible.
This occurs exactly for **145, 147 and 148**.

For these cases choose any nonconstant even indicator and its complement
as blocks. Choose a maximum-mass anchor in each. The even indicators
vanishing on both anchors have dimension two since the block indicators
give independent evaluations. Choose a basis, giving bits b₁,b₂.
For each nonzero bit pair take the largest ratio of mass to its own
block anchor mass, using zero for an empty class. A basis change can
permute the three nonzero pairs arbitrarily. Order the maxima A≥B≥C
at 10,01,11. Independence gives B>0. Put

    t₁=A,    t₂=max(B,C/A),    n_i=p_{g(i)} t₁^{b₁(i)} t₂^{b₂(i)} w_i²,
    S=Σ n_i,    m_i=n_i/S.

Here p is the pair of anchor masses normalized to sum to one and
g is block membership. All w lie in (0,1] since the respective
ratio ceilings are 1,t₁,t₂,t₁t₂. The two anchors, a leader at 10
and a leader at 01 or 11 all have w=1. Thus only three free w remain.
For the other orbits the three- or four-block construction of #8256
likewise fixes four w. No symmetry of the masses is imposed.

To see the polynomial benefit, expand q_xy via the square-root identity
above, divide the row sum by m_x and multiply by S w_x. The result is

    w_x S = w_x Σ_y n_y d_x d_y + w_x Σ_{y≠x} n_y z_xy
          + Σ p_j t₁^a₁ t₂^a₂ w_y w_k w_l √(z_xy z_kl).

The last sum pairs each outgoing nonzero edge xy with every other
edge kl of that directed difference. Among y,k,l cancel one occurrence
of the block of x. The remaining two have common block j by evenness.
For each bit b the exponent (b(y)+b(k)+b(l)−b(x))/2 is an integer
in {0,1} by evenness, including repeated indices. This removes all
mass denominators and retains separate linearity in each marker.
The reduction covers positive masses by finitely many discrete choices
and continuous boxes. The replay checks the discrete census and split.
It does not certify infeasibility over those boxes.
