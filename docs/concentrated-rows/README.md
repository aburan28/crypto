# Removing Fourier flatness from the Jacobi half bound

The [strict half bound of #8237](https://github.com/isogeny-labs/crypto/pull/8237)
extends to **all** weights 0≤a≤1 over prime fields when both
the mass x and the reciprocal density (p−1)/x tend to infinity.
No rate of divergence is required.

Write q=p−1, K=min(x,q/x) and k=‖R²(a)‖₁/x, with x≥1.
We prove

    k ≤ 1/2 + O(K^(−1/80)),
    k < 1/2 − 10^(−8) for sufficiently large K.                (1)

At x=p^(2/3+o(1)) the first error is O(p^(−1/240+o(1))).
The power saving is on the contribution from concentrated
rows and on the error in the first bound. A bound k=o(1)
remains open. We give no numerical onset for the strict gap.

The key step is a four-function estimate. Two edges sharing
one endpoint produce a Cartesian point-line incidence.
Ordering coefficients by magnitude then avoids logarithmic
losses even if K grows slowly.

## 1. A sparse restriction estimate

Write G for the multiplicative group of F_p. Below z,w are
distinct elements of G off 1 and

    r=w/z,       t=(1−w)/(1−z).

Let 1≤K≤√q. For four functions of counting ℓ² norm at most
one, suppose one is supported on at most q/√K elements and
one has supremum at most 1/√K. These can be the same function.
Then

    Σ_{z,w} |A(z) B(w) C(r) D(t)| ≪ K^(−1/80).                (2)

### Restricted sets

First count edges subject to four set restrictions in the
same order. Denote their number by E. Any two coordinates
determine the edge, using z=(1−t)/(r−t) for the ratio pair.
In particular E is at most the product of the two smallest
set sizes.

If all four sizes are at most M≤q, counting ordered pairs
of edges (z,w),(z,v) gives at least E²/M paths by Cauchy.
Each gives an incidence between

    point (1/r,1/t'),     line w X + (1−v) Y = 1,

where r=w/z and t'=(1−v)/(1−z). Indeed the two terms are
z and 1−z. The lines determine w,v since the right side is
fixed and nonzero. The incidence recovers z=w/r, so the map
is injective even for w=v. Pad to an M by M grid and M²
distinct lines if necessary.

For M≤p^(3/5), the Cartesian incidence bound of Stevens and
de Zeeuw, [Theorem 4](https://arxiv.org/abs/1609.06284),
gives O(M^(11/4)+M²) incidences. Its size conditions hold:
the two sides are equal, M³≤(M²)³ and M·M²≤p².
Thus E≪M^(15/8). For M>p^(3/5), the elementary bound is
M⁴/p+√p M². Indeed for P points the sum over all affine
lines of (line count−P/p)² is pP−P²/p by counting ordered
pairs, giving the claim by Cauchy. Hence in this range

    E ≪ M² [(M/p)^(1/2) + (√p/M)^(1/2)].

In particular for √K≤M≤p/K^(1/4) both ranges give

    E ≪ M² K^(−1/16).                                         (3)

For the second range use p^(−1/20)≤K^(−1/10).

### Summing arbitrary weights

Sort each nonzero support separately by decreasing modulus.
Use blocks of ranks 2^j through 2^(j+1)−1, truncating the last
one. A block of nominal size N=2^j is bounded pointwise by
c_j/√N, where c_j is √N times the leading modulus. Then
Σ c_j²≤3 by comparison with the preceding blocks, counting
the first term separately. For the supremum-constrained
function the sum over N<√K is ≤2/√K by geometric summation.

For one quadruple of nominal sizes order them as
N₁≤N₂≤N₃≤N₄=M and put J=M/N₁. After dividing E by the
square root of their product the two-smallest bound gives
≤J^(−1/2). In the middle range (3) also gives ≪J^(3/2) K^(−1/16).
Taking the geometric mean with respective weights 4/5 and
1/5 gives ≪J^(−1/10) K^(−1/80). If M>p/K^(1/4), the sparse
function forces N₁≤q/√K, so J≥K^(1/4) and the same estimate
follows from the two-smallest bound alone.

For each fixed set of offsets of the four indices from their
maximum, sum the product of the four c coefficients over that
maximum. Hölder and ℓ⁴≤ℓ² bound this by an absolute constant.
When M<√K the restricted ℓ² bound above saves K^(−1/4)
instead, so the two-smallest bound suffices there too.
The number of offset choices with J=2^j is at most (j+1)^4,
summable against 2^(−j/10). This proves (2).

## 2. Deleting large Fourier coefficients

Let Γ be the character group of G. For the real weight a
write x=Σ a and P_a(z)=Σ_χ a(χ)χ(z). Set f=P_a/√(qx)
off 0,1 and zero there. Define

    m(ψ)=R(a)(ψ)
        =(1/q) Σ_χ a(χ) |Σ_{z≠0,1} f(z) conjugate(χ(z)) ψ(1−z)|².

Send zero to zero. Write g=P_m/√(qx) on G with g(1)=0.
By Parseval ‖f‖₂²=Σ a²/x−x/q≤1−x/q, 0≤m≤1, Σ m=x‖f‖₂²
and ‖g‖₂²=k. Define the matrix D_b(r,t)=b(z) conjugate(b(w))
on ratio pairs and zero elsewhere. Orthogonality gives

    g(t)=Σ_r D_f(r,t) f(r).

Indeed summation over ψ fixes t and summing a gives P_a(r).
Let b equal f except where |f|²>√K/q, setting it to zero
there. This deletes at most q/√K entries. Since
‖f‖∞≤√(x/q)≤1/√K, (2) gives

    ‖g−g_b‖₂ ≪ K^(−1/80),        g_b(t)=Σ_r D_b(r,t) b(r).     (4)

Expand the difference of the three factors by telescoping.
Each term contains one deleted factor and can be paired
with any unit test on t in (2). In particular the same saving
holds if we restrict only the r factor to any q/√K rows.

## 3. Half retention after truncation

Keep the original g in both tests. Put h=‖b‖₂², μ=|b|²,
L(r,t)=g(t)+conjugate(g(t/r)), C(r)=Σ_t g(t)g(t/r).
With m₀ the mean of m, orthogonality gives

    C(r)=(1/x) Σ_ψ (m(ψ)−m₀)(m(ψ⁻¹)−m₀) ψ(r).

Since |m−m₀|≤1 and Σ(m−m₀)²=xk, we get
‖C‖₂≤√(qk/x). Therefore Σ μ|C|≤‖b‖∞√h ‖C‖₂≤K^(−1/4).

The cutoff preserves b(1/z)=conjugate(b(z)). Inverting z,w
gives D_b(r,t)=conjugate(D_b(1/r,t/r)). Consequently each
term of conjugate(b(r)) L(r,t) has real inner product
Re ⟨g_b,g⟩ with D_b. Expanding gives

    E₀ = ‖D_b−conjugate(b)L‖₂²
       = h²−Σ μ² + 2hk + 2 Re Σ μ C − 4 Re ⟨g_b,g⟩
       ≤ h² − 2k + 2K^(−1/4) + 4‖g_b−g‖₂.                    (5)

This proves the first bound of (1). In particular the large
coefficients need not have small total squared mass for the
projection error in (4) to be small.

## 4. Transferring the strict gap

Here is the detailed interface to the stability proof in
[#8237 §§2–4](https://github.com/isogeny-labs/crypto/pull/8237).
The change of input matters because g need not be the return
projection of the truncated b.

Let ε=10^(−8). For K sufficiently large the last two errors
in (5) sum to ≤2ε by (4). Also K^(−1/4), 1/√x and
√p ‖b‖∞²≤√(pK)/q are each ≤ε. If k≥1/2−ε, (5) gives

    E₀≤4ε,    h²≥1−4ε,    |2k−1|≤2ε,    x/q≤4ε,

the last by h≤‖f‖₂²≤1−x/q. Hence |D_b|² is within 0.0005
in ℓ¹ of μ(r)|L(r,t)|² by Cauchy. Its first marginal is
μ*μ with the unit entry Σ μ²≤ε deleted. The model marginal
is μ(r)(2k+2 Re C(r)). Since Σ μ|C|≤ε, this gives
‖μ*μ−μ‖₁<0.00051. The rounding argument in #8237 §2 applies
verbatim to this μ. It gives uniform probability u on a
subgroup H of size n with ‖μ−u‖₁<0.002. In particular

    √p/n≤2ε,     ‖ |D_b|²−u(r)|L(r,t)|² ‖₁ < 0.009,

using n‖μ‖∞≥h−0.002 and Σ_t |L(r,t)|²≤4k.

For clarity the remaining exclusions in #8237 use only
the following facts, all preserved here.

* Ratio pairs from H have model mass >0.986, since the
  actual mass is at least h²−Σ μ²−2h μ(G outside H).
  For index l≥3 the affine intersection count of §3 gives
  model mass ≤4k(1/l+√p/n), already impossible.
* At index two the untwisted cross term is bounded by
  Σ μ|C|+0.002≤ε+0.002. The quadratic twist in §3 uses
  g=P_m/√(qx) off 1, m≥0 and Σ m≤x. Its two Jacobi sums
  give ≤2px/q²≤16ε. Including the diagonal parts and the
  correction for r=1 gives at most
  2k(1/2+2ε)+ε+0.002+16ε+2k/n<0.51.
* For H=G the actual squared magnitudes are within
  0.004+3/q of uniform on G² by the ratio bijection.
  Thus for independent uniform t,s the variables
  A=√q g(t), B=√q g(s) satisfy
  η=E | |A+conjugate(B)|²−1 |<0.014. Their common law is
  invariant under conjugation and the mean has modulus
  |m(trivial)−m₀|/√x≤ε. Subtracting the conjugated-A test
  gives (E|Im A|)²≤η/2. Averaging those tests and centering
  in each variable gives (E|Re A−E A|)²≤2η as in §4.
  Therefore 1−η≤E|A+conjugate(B)|≤2(ε+√(2η)+√(η/2))<0.51.

Each possibility contradicts near equality. The only place
requiring the original projection identity after truncation
was the real inner product in (5), controlled by (4).

## Native checks and remaining difficulty

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
counts edges, common-endpoint paths and incidences independently,
checks the elementary incidence bound, computes two returns by
character sums and verifies the telescoping identity, truncated
deficit and correlation bound. The [output](check.txt) covers
160 grids and 1,151 weights. The tests do not verify the cited
incidence theorem or the asymptotic onset of the gap.

At the full field scale the incidence bound allows a main
term of order M² for the edge count. Saving on the diffuse
contribution itself would require additional cancellation
or other information about the four functions.
