# Finite attainment by the unit equation

The supremum C of the complex ratio matrix norms from
[#8242](https://github.com/isogeny-labs/crypto/pull/8242)
is a **maximum on a uniformly bounded finite support**.
In particular C is a real algebraic number. This upgrades the
countable attainment and approximation in
[#8245](https://github.com/isogeny-labs/crypto/pull/8245).

Here is one explicit cutoff, chosen for ease of verification:

    H = 2^(2^6201),        N = 2^(8(60H²+1)).
    C = C_N,

where C_n allows at most n points. Every maximizing unit
amplitude vector has support size ≤N. For 0≤η≤10^(−6),
every unit vector giving norm ≥C−η has squared mass ≤16η
outside a set of at most N points. The set can be taken to
consist of solutions x,1−x in a multiplicative group of rank
≤30H².

The cutoff is impractical. It turns the sharp 1/√2 conjecture
into a finite decision problem but does not settle it.
[#8244](https://github.com/isogeny-labs/crypto/pull/8244)
gives C₅=1/√2.

## 1. Setup and the external theorem

Take distinct x,y in the complex numbers off 0,1 and set

    r=y/x,       t=(1−y)/(1−x).

Write Φ for the sum over these tuples of the product of four
functions in slots x,y,r,t respectively. Any two slots determine
the tuple. In particular x=(1−t)/(r−t). Cauchy on complementary
pairs bounds the absolute sum by the product of the four
counting ℓ² norms.

For a unit amplitude vector c put c(x) conjugate(c(y)) at
(r,t) in D_c, zero elsewhere. C is the supremum of ‖D_c‖op
for finite supports. The same bound holds on countable
supports by continuity. Taking entrywise moduli can only
increase the norm. For nonnegative c, consider nonnegative
unit tests a,b satisfying a(r)=a(1/r), b(t)=b(1/t). Such
tests attain the norm: the matrix is Hilbert–Schmidt and
commutes with simultaneous inversion, so add the inverted
nonnegative singular pair and normalize. We have

    1/√2 ≤ C ≤ 1

by two equally weighted opposite points and Cauchy.

We use the following characteristic-zero theorem twice.
Beukers and Schlickewei, *The equation x + y = 1 in finitely
generated groups*, Acta Arith. 78 (1996), 189–199, Theorem 1.1,
bounds the number of solutions of X+Y=1 in a subgroup of
(ℂ*)² of rank R by 2^(8(R+1)). We need only the finitely
generated case. Rank ignores the finite torsion subgroup.
When both coordinates lie in the same rank-r group we apply
the theorem to its **product**, of rank 2r.

## 2. The finite support mechanism

For a near-maximizing input take the four factors
u₁=u₂=|c|, u₃=a, u₄=b as above, so Φ≥C−η. Let g_i be the
contraction obtained by summing the other three factors at a
fixed value in slot i. The approximate stationarity bound is

    ‖g_i−C u_i‖₂ ≤ √(2Cη).                                     (1)

Indeed the last two contractions have norm ≤C by definition.
In the first two slots the kernel a(y/x)b((1−y)/(1−x))
is symmetric and nonnegative, with zeros at invalid pairs.
Its operator norm is ≤C because its absolute quadratic forms
are bounded by the forms at the entrywise moduli. Thus every
contraction has norm ≤C and (1) follows by expanding the
square. This is the stationarity argument of #8245.

Suppose each factor has tail norm ≤1/20 outside a head of
at most H indices. This follows qualitatively for sufficiently
small η from #8245. Sections 3–5 below prove the stated
explicit constants independently.

Generate a subgroup G of ℂ* as follows.

* Include each head point and its complement, and each head
  ratio. This costs at most 6H generators.
* For each pair of heads in distinct slots and each pair of
  indices therein, complete the tuple if valid. Include
  x,1−x,y,1−y for every resulting tuple. This costs at most
  24H² further generators and automatically includes r,t.

Its rank is ≤30H². A point is good when both it and its
complement belong to G. A ratio is good when it belongs to G.
Two elementary implications are decisive:

1. No valid tuple has exactly one bad slot. For a missing
   ratio use division. For a missing point use y=rx and
   1−y=t(1−x), or their inverses.
2. A tuple with any bad slot contains at most one head
   index by construction.

Let u be the largest ℓ² norm of a factor on its bad indices.
At a bad output, one of the three input slots is bad and a
different input is outside its head. Sum over the six choices
of that ordered pair. Positivity and the four-factor Cauchy
bound, testing on any nonnegative unit vector of bad outputs,
give ‖1_bad g_i‖₂≤6u/20. Therefore

    (C−3/10)u ≤ √(2Cη),         u≤4√η.                         (2)

Exact maximizers vanish outside the good sets. The unit
equation theorem applied to G × G gives at most N good points.
For η>0 discard all bad indices. The lost terms contain at
least two bad slots, costing at most 6u²≤96η by the same
Cauchy bound. What remains is bounded by C_N since the field
vector is now supported on at most N points and all restricted
norms are ≤1. Hence C−η≤C_N+96η. Letting η tend to zero
gives C=C_N even without assuming countable attainment.

## 3. A rank estimate from a small quotient set

We give the explicit head bound in three steps. First let
S⊂ℂ* be finite, nonempty and |S/S|≤K|S|. Then

    rank ⟨S⟩ ≤ 2K².                                             (3)

Here are details to account for torsion and constants.
First |SS|≤K²|S| by the minimal-growth argument of Petridis.
Choose nonempty X⊂S⁻¹ minimizing λ=|XS|/|X|≤K. For any
finite set B one has |BXS|≤λ|BX|. Indeed add translates bX
successively. If bY is the part of bX already covered, then
bYS is already covered on the product side. The new product
contribution is at most |XS|−|YS|≤λ(|X|−|Y|), by minimality,
also valid for empty Y. Take B=S and use a single translate
of SS inside SXS.

Project ⟨S⟩ modulo torsion onto an integer lattice. Give each
point of the projected set its fiber size as weight. If its
affine dimension is d, triangulate its convex hull using all
points as vertices, in its affine span. One can start with
a triangulation of the extreme vertices and insert remaining
points by subdividing their containing faces and incident
simplices. Each vertex has degree at least d. Edge midpoints
and vertices are all distinct by the face intersection
property. Thus vertex doubles and edge sums represent distinct
fibers of SS. A vertex double contributes at least its weight
by translation, and each edge sum contributes at least the
average of its endpoint weights. Consequently

    |SS| ≥ (1+d/2)|S|.

The rank is at most d+1, giving (3).

## 4. Explicit density cutoff for tuples

For four finite sets of sizes at most M, with M≥2^(2^6200),
the number of admissible tuples is less than α M², where
α=2^(−512). Suppose otherwise. Form the bipartite graph on
the first two sets joining valid x,y whose ratios are in the
last two sets. Pad each side to M with isolated vertices.
Call an ordered pair on the left bad if its common neighborhood
has size less than βM, β=α²/1024.

Choose a uniform right vertex and let D be its left neighborhood,
L=|D|. Then E L²≥α²M², while the expected number b of ordered
bad pairs in D² is at most βM². Choose D with

    L²−256b ≥ (3/4)α²M².

In particular L≥αM/2. Retain the vertices of D with at most
L/4 bad partners in D, obtaining a set S of size ≥L/2.
For x,z in S, at least L/2 middle vertices in D have at least
βM common neighbors with each endpoint. Hence there are at
least α M (βM)²/4 walks x,y,j,w,z. Repetitions are allowed.

Reading the four first-ratio labels along a walk recovers
z/x by alternating multiplication and division. For fixed x
the labels determine the walk. Thus each quotient in S/S
uses at least α M (βM)²/4 distinct words out of at most M⁴,
by picking one representative endpoint pair. The complement
labels work identically for (1−S)/(1−S). Both quotient sets
have size at most 2^22 α^(−5) M, hence at most K|S| with

    K=2^24 α^(−6)=2^3096.

By (3) the product ⟨S⟩ × ⟨1−S⟩ has rank ≤4K². Apply the
unit equation theorem to (x,1−x) for x∈S. This gives

    M ≤ 4α⁻¹ |S| ≤ 4α⁻¹ 2^(8(4K²+1)) < 2^(2^6200),

a contradiction. No implicit incidence constant is needed.

## 5. Explicit heads from the density cutoff

Order each factor by decreasing size and use blocks of
ranks 2^j through 2^(j+1)−1. A block of nominal size 2^j
is bounded pointwise by c_j 2^(−j/2), where c_j is 2^(j/2)
times its leading entry, zero for an absent block. For
each factor Σ c_j²≤3 by comparison with the previous blocks
and counting the first entry separately.

Keep ranks below H in each head. Test one contraction
against the tail of its own factor, without renormalizing.
In every contributing quadruple of blocks the largest
nominal size M is ≥H. Write 2^d for the largest to smallest
size ratio. After removing the four c coefficients the
contribution is at most

    min(2^(−d/2), α 2^(3d/2)) ≤ α^(1/8) 2^(−d/4).

Indeed the two smallest slots bound the tuple count by
the product of their sizes, and §4 bounds it by α M².
Divide by the square root of the product of all four sizes.

For fixed offsets of the indices from their maximum, Hölder
over that maximum bounds the sum of coefficient products
by 9, using ℓ⁴≤ℓ². There are at most (d+1)^4 offset choices.
Consequently the full tail test is bounded by

    9 α^(1/8) Σ_{d≥0} (d+1)^4 2^(−d/4)
    ≤ 216 · 2^(−64) / (1−2^(−1/4))^5 < 2^(−41).

All sums have nonnegative terms. For tail norm T, (1)
therefore gives C T²≤2^(−41)+√(2Cη)T. With C≥1/√2 and
η≤10^(−6) this forces T<1/20 as required.

## 6. Algebraic reduction and remaining gap

There are finitely many row and column equality patterns on
at most N points. Their realizability is expressible by
integer polynomial equations and inequations after clearing
nonzero denominators. For any realizable pattern the norm
maximum is attained by compactness on finite unit spheres.
Thus C_N is attained. Equivalently specify complex locations
by real and imaginary parts, impose the pattern, and optimize
the four-factor polynomial over nonnegative unit vectors.
Quantifier elimination over real closed fields gives an
algebraic maximum and permits algebraic witnesses, including
locations. In particular C>1/√2 is decidable by a finite
algorithm with the explicit N above.

There is also a restriction
on how the support can be generated. For example,
if G is any subgroup containing the heads and their pair
completions as in §2, the equations force the full support
into G, regardless of the rank of G. Applying this to the
subgroup generated by the listed elements gives the rank
bound without including any additional support points as
generators. It does not bound the orders of roots of unity
in an arbitrary realization.

This proof establishes neither the conjectured value nor a
tractable exhaustive search. A finite counterexample would
still have to pass the structural tests of #8243–#8245.

## Native checks

Run `sh replay.sh` with C++17 and UBSan. The independent
[checker](check.cpp) counts walks in 70 finite-field graphs
and compares them with alternating words in both ratio sets.
It also generates subgroups from 632 head choices and tests
both tuple implications and the contraction estimate on
outside indices. In 18 cases the subgroup is proper, so
the outside check is nonvacuous. The [output](check.txt)
records the per-field counts.

These tests use finite examples of the elementary identities.
The cited unit equation theorem is applied only in
characteristic zero. No finite-field unit equation estimate
is inferred from the replay.
