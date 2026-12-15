# Uniform two-step contraction of Jacobi returns

The [weighted return map of #8235](https://github.com/isogeny-labs/crypto/pull/8235)
satisfies a uniform gap over prime fields. For every weight
0≤a≤1 of mass x≥2,

    ‖R²(a)‖₁ ≤ (1−10^(−4)) x.                                 (1)

There is no Fourier flatness assumption. This covers, in
particular, the diffuse weights of mass near p^(2/3). A return
is one application of R, so R² means composition. The constant
is conservative. We prove a fixed fractional loss, leaving open
a power saving in p at the two-thirds scale.

The proof uses two features of the ratio coordinates. Near
equality makes the first marginal almost idempotent under
multiplicative convolution. Additive expansion forces the
resulting subgroup to be the whole group. Inversion then
forces the second factor of a nearly rank-one matrix to be
nearly constant, contradicting the bound on a single return.

## 1. Definitions and projection deficit

Let p be prime, G the multiplicative group of F_p, q=p−1,
Γ its character group. Use counting norms. For a on Γ set

    x = Σ_χ a(χ),       P_a(z) = Σ_χ a(χ) χ(z),
    f(z) = P_a(z)/√(qx) for z in G except 1,    f(0)=f(1)=0,
    m(ψ) = R(a)(ψ)
         = (1/q) Σ_χ a(χ) |Σ_{z≠0,1} f(z) conjugate(χ(z)) ψ(1−z)|².

Send the zero weight to zero. By Parseval,

    h = ‖f‖₂² = Σ a²/x − x/q ≤ 1,
    0 ≤ m ≤ h,      Σ m = xh.

Write g(t)=P_m(t)/√(qx) on G except g(1)=0. Applying the
same mass formula to m gives

    k = ‖R²(a)‖₁/x = ‖g‖₂² = [Σ m² − (Σ m)²/q]/x.

For z,w outside 0,1 with z≠w put

    D(r,t)=f(z) conjugate(f(w)),    r=w/z,    t=(1−w)/(1−z),

and put zero elsewhere on G². The ratios recover z=(1−t)/(r−t)
and w=rz. Expanding m and summing over ψ gives

    g(t)=Σ_r D(r,t) f(r).

Indeed orthogonality fixes (1−w)/(1−z)=t and the remaining
character sum is P_a(w/z). Removing t=1 discards the diagonal.

Put μ=|f|² on G. Then μ is inversion invariant since a is real.
Cauchy gives k≤h‖D‖₂²≤1. For δ=1−k we have

    ‖D‖₂² = h² − Σ μ² ≥ k,           Σ μ² ≤ δ,
    ‖D − conjugate(f) ⊗ g‖₂² = ‖D‖₂² − (2−h)k ≤ δ.             (2)

Consequently the squared magnitudes differ in ℓ¹ by ≤2√δ,
using Cauchy and the sum of the two norms. The first marginal
of |D|² is μ*μ with its unit value Σ μ² deleted, where * is
counting convolution on G. The product marginal is kμ. Thus

    ‖μ*μ − μ‖₁ ≤ 2√δ + 2δ.                                     (3)

From now on suppose δ≤10^(−4). We will obtain a contradiction.

## 2. Finding a genuine subgroup

We include the rounding argument to keep the bound independent
of q. Let e be unit point mass and b=4(μ*μ−μ), so ‖b‖₁≤0.0808.
In the convolution algebra set

    v = (e+b)^(−1/2),     u = [e+(2μ−e)*v]/2.

Here v is given by the binomial series at e with convolution
powers of b. Absolute convergence follows from submultiplicativity
of the norm. Since (2μ−e)²=e+b in this algebra, u*u=u. Also

    ‖u−μ‖₁ ≤ (3/2)[(1−0.0808)^(−1/2)−1] < 0.066.              (4)

The Fourier coefficients of u are zero or one, using unnormalized
sums. The trivial one is one because h≥k. For any character χ
with coefficient one we have Σ μ(z)|1−χ(z)|²≤2·0.066.
For two such characters χ,ψ the same sum for χ/ψ is at most
8·0.066 by the triangle inequality in ℓ²(μ). Thus the real part
of its μ coefficient is at least h−4·0.066>0.066. By (4) its
u coefficient is one. The support in Γ is therefore a subgroup.
By Fourier inversion u is uniform probability on its annihilator
H in G. Since μ(1)=0, (4) gives n=|H|≥16.

## 3. Affine intersections rule out proper H

Suppose H is proper. For each t≠0,1 let

    N_t = |{z∈H : tz+1−t∈H}|.

The translates tH+(1−t)c for c∈H each intersect H in N_t
points by scaling. Any two of these translates overlap on at
least 2N_t−n points. Their differences of translation parameters
range over (1−t)(H−H), of size ≥2n−1 by Cauchy–Davenport in
F_p since n≤(p−1)/2. Summing the intersection counts of tH
with its translates over all shifts gives n². Hence

    (2N_t−n)(2n−1) ≤ n²,        N_t/n ≤ 1/2+n/(4n−2) < 0.76.

Let S consist of ratio pairs from distinct z,w in H off 1.
Each t column has at most N_t entries. Thus the mass of
u ⊗ |g|² on S is ≤0.76 k. On the other hand |D|² has mass
at least h²−Σ μ²−2h μ(G outside H) ≥ k−2·0.066 on S.
By (2) and (4) its distance in ℓ¹ to u ⊗ |g|² is at most
2√δ+0.066. Therefore the product mass on S exceeds 0.78,
a contradiction. This proves H=G.

## 4. Inversion rules out full H

The permutation (z,w) ↦ (1/z,1/w) sends (r,t) to
(1/r,t/r). Since f(1/z)=conjugate(f(z)), we have

    D(r,t)=conjugate(D(1/r,t/r))

including on the zero extension. Apply this isometry to (2)
and compare the two rank-one approximations. Their squared
distance gives

    Σ_r μ(r) Σ_t |g(t)−conjugate(g(t/r))|² ≤ 4δ.

The inner sum is ≤4k, so replacing μ by uniform probability
costs at most 4·0.066. Under uniform averaging t and t/r
range independently. The resulting expression is

    2k − (2/q) Re[(Σ_t g(t))²] ≥ 2k − 2/x,

because Σ_t g(t)=(q m(trivial)−Σ m)/√(qx) and 0≤m≤1.
For x≥2 this is at least 0.9998, exceeding 4δ+4·0.066.
This proves (1).

## Consequences and checks

Since mass never increases, after 2j steps it is at most
max(2,(1−10^(−4))^j x). The lower bounds in #8235 decay
much faster. The gap alone therefore does not exclude the
overlap grid. Small mass genuinely matters. For a single
character of weight one, m at the trivial character is
(1−1/q)², so k tends to one as p grows.

Run `sh replay.sh` with C++17 and UBSan. The [check](check.cpp)
computes two returns by character sums and compares with the
ratio projection. It tests the deficit, inversion and convolution
bounds, all indicator inputs of mass at least two at p=7,11,
fractional weights and subgroup examples, and all proper
subgroups and nontrivial affine parameters in the five fields.
The [output](check.txt) covers 1,151 weights and 524 affine tests.
