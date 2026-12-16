# A strict gap below half for two Jacobi returns

We sharpen the [uniform gap in #8236](https://github.com/isogeny-labs/crypto/pull/8236)
in the diffuse regime. With the notation below, put d=Δ(a)/x.
For any nonzero weight in [0,1],

    k = ‖R²(a)‖₁/x ≤ 1/2 + d.                                 (1)

Moreover, for ε=10^(−8),

    d ≤ ε,    √p ‖f‖∞² ≤ ε,    1/√x ≤ ε
          imply    k < 1/2 − ε.                               (2)

For [#8235](https://github.com/isogeny-labs/crypto/pull/8235)
admissible weights Δ(a)≤√p, both of the first two parameters
are ≤(p/q)√p/x. Thus (1) gives a power-saving error at
x=p^(2/3+o(1)) and (2) gives a strict gap for sufficiently
large p. The gap is small and the explicit size requirements
are large. A bound tending to zero remains open.

## 1. Two projections

Let p be prime, G the multiplicative group of F_p, q=p−1,
Γ its character group. All norms use counting measure. Set

    x=Σ_χ a(χ),    P_a(z)=Σ_χ a(χ)χ(z),    Δ(a)=max_{z∈G off 1}|P_a(z)|,
    f(z)=P_a(z)/√(qx) off 0,1,    f(0)=f(1)=0,
    m(ψ)=R(a)(ψ)
        =(1/q) Σ_χ a(χ) |Σ_{z≠0,1} f(z) conjugate(χ(z)) ψ(1−z)|².

Take p odd and send zero to zero. Write μ=|f|², h=Σ μ.
By Parseval h=Σ a²/x−x/q≤1−x/q, m≤h and Σ m=xh.
Let g(t)=P_m(t)/√(qx) on G except g(1)=0. Applying the mass
formula to m gives k=‖g‖₂². Both f and g turn into their
conjugates under inversion.

On G² write D(r,t)=f(z) conjugate(f(w)) for distinct z,w
off 0,1 with r=w/z and t=(1−w)/(1−z), zero elsewhere.
The inverse is z=(1−t)/(r−t), w=rz when r,t≠1 and r≠t.
Orthogonality in the expansion of m gives
g(t)=Σ_r D(r,t) f(r). The inversion of z,w gives
D(r,t)=conjugate(D(1/r,t/r)). Consequently each of

    U(r,t)=conjugate(f(r)) g(t),
    V(r,t)=conjugate(f(r)) conjugate(g(t/r))

has inner product k with D. Put C(r)=Σ_t g(t)g(t/r).
Denoting the mean of m by m₀, orthogonality gives

    C(r)=(1/x) Σ_ψ (m(ψ)−m₀)(m(ψ⁻¹)−m₀) ψ(r).

Since |m−m₀|≤1 and Σ(m−m₀)²=xk, we have ‖C‖₂≤√(qk/x).
Thus Σ μ|C|≤‖f‖∞√h ‖C‖₂≤d, using k≤1 by Cauchy on the
projection. In particular

    E = ‖D−U−V‖₂²
      = h²−Σ μ² + 2hk + 2 Re Σ μ C − 4k
      ≤ 1−2k+2d.                                               (3)

This proves (1).

## 2. Near half forces subgroup concentration

Suppose the hypotheses of (2) hold but k≥1/2−ε.
Then E≤4ε. Also 1−h²≤4ε by (3) retaining h², so x/q≤4ε.
Set L(r,t)=g(t)+conjugate(g(t/r)). The distance in ℓ¹
between |D|² and μ(r)|L(r,t)|² is at most

    √E (2+√E) < 0.0005.                                       (4)

The first marginal of |D|² is μ*μ with its unit entry
Σ μ²≤ε deleted, since μ is inversion invariant. Here *
is counting convolution. The model marginal is
μ(r)(2k+2 Re C(r)). Since |2k−1|≤2ε, (4) gives

    ‖μ*μ−μ‖₁ < 0.00051.

It follows that for some subgroup H of G, with u uniform
probability on H,

    ‖μ−u‖₁ < 0.002.                                            (5)

For completeness, in the convolution algebra with unit e
put b=4(μ*μ−μ) and u=[e+(2μ−e)*(e+b)^(−1/2)]/2. The binomial
series converges absolutely. Squaring 2u−e gives e, hence
u*u=u, and the series gives distance at most
(3/2)[(1−0.00204)^(−1/2)−1]<0.002. Fourier coefficients of
u are zero or one. The trivial one is one by h≥1−4ε.
Characters with coefficient one satisfy Σ μ|1−χ|²≤0.004.
For their quotients the sum is ≤0.016 by the triangle
inequality in ℓ²(μ), so the corresponding μ coefficient
has real part ≥h−0.008. The u coefficient must then be one.
Thus its Fourier support is a subgroup and inversion gives
uniform probability on its annihilator.

Write n=|H|, l=q/n. We have n‖μ‖∞≥h−0.002, hence √p/n≤2ε.
By Σ_t |L(r,t)|²≤4k≤4, (4) and (5) imply

    ‖ |D|² − u(r)|L(r,t)|² ‖₁ < 0.009.                        (6)

## 3. Excluding a proper subgroup

Let S be the ratio pairs from distinct z,w in H off 1.
The |D|² mass on S is ≥h²−Σ μ²−2h μ(G outside H)>0.995.
Thus the model in (6) must give S mass >0.986.

For t≠0,1 the number of z∈H with tz+1−t∈H satisfies

    N_t ≤ n²/q + √p.

Indeed expand the two indicators as averages over the l
characters trivial on H, extended by zero at zero. The
trivial pair contributes (p−2)/l². Every other sum has
magnitude ≤√p by scaling to a Jacobi sum. With one trivial
character or trivial product the magnitude is one, and
otherwise the Gauss sum quotient gives √p.

The |g(t)|² part of the model on S therefore contributes
≤k(1/l+2ε). The |g(t/r)|² part has the same bound by
inverting z,w. If l≥3, the whole mass is ≤4k(1/l+2ε)
by the squared triangle inequality, a contradiction.

For l=2 let ρ be the nontrivial character trivial on H.
For r∈H set s=t/r. When t,s≠1,

    ρ(z)=ρ(1−t) conjugate(ρ(1−s)),

since r−t=r(1−s). The cross term on S equals, up to an error ≤2k/n, the real part
of the sum of the untwisted and ρ-twisted averages

    B_χ = Σ_{r,t} u(r) g(t)g(t/r) χ(1−t) conjugate(χ(1−t/r)).

Indeed 1_H(z)=(1+ρ(z))/2 and the factor two cancels.
The error allows r=1 in both averages, each at cost ≤k/n.
Terms with t=1 or t/r=1 vanish.

For the trivial character, |B_1|≤d+0.002 by (5), |C|≤k
and §1. To estimate B_ρ, expand u(t/s) by orthogonality.
For any χ the exact expression is

    B_χ = (1/q) Σ_{α trivial on H}
          [Σ_t g(t) α(t)χ(1−t)]
          [Σ_s g(s) conjugate(α(s)χ(1−s))].

For χ=ρ each bracket is at most √(px/q) in magnitude.
Indeed insert P_m/√(qx), omitting 1, and apply the Jacobi
bound termwise using Σ m≤x. Thus |B_ρ|≤2px/q²≤16ε.
Together with the diagonal parts this bounds the model
mass by 2k(1/2+2ε)+d+0.002+16ε+2k/n < 0.51, impossible.

## 4. The full group and two independent samples

Now u is uniform on G. The product μ(z)μ(w) is within
0.004 in ℓ¹ of uniform probability on G² by (5). Restrict
to distinct pairs off 1 and use the ratio bijection.
At most 3q omitted pairs cost at most 3/q in uniform mass.
Thus by (6), |L|²/q is within 0.014 of uniform in ℓ¹.

For independent uniform t,s in G write A=√q g(t), B=√q g(s).
Since (r,t)↦(t,t/r) is bijective, this says

    η = E | |A+conjugate(B)|²−1 | < 0.014.

The common law is invariant under conjugation. Its mean
c is real with |c|=|m(trivial)−m₀|/√x≤ε. Write A=X+iY
and B=X'+iY'. Replacing A by its conjugate and subtracting
the two squared magnitudes gives 4YY', so (E|Y|)²≤η/2.
Averaging the same two expressions after subtracting one
gives a function of ℓ¹ norm ≤η,

    |A|² + |B|² − 1 + 2XX'.

Center in each variable separately, subtracting the average
over that variable. Each operation costs at most a factor
two in ℓ¹. The result is 2(X−c)(X'−c), so (E|X−c|)²≤2η.
We conclude

    1−η ≤ E |A+conjugate(B)|
         ≤ 2(ε+√(2η)+√(η/2)) < 0.51,

where the first inequality uses |v−1|≤|v²−1| for v≥0.
This contradiction proves (2).

## Checks and limits

Run `sh replay.sh` with C++17 and UBSan. The [check](check.cpp)
uses independently computed returns, the direct ratio matrix,
the inverse-character formula for C, the deficit and magnitude
bounds, and the final independent-sample inequality. It also
checks the affine counts and the twisted factorization with
r=1 included for all proper subgroups over five fields.
[Output](check.txt) covers 1,151 weights and 208 twists.
The small fields test identities and intermediate bounds.
They do not enter the asymptotic regime of (2).

This argument uses near equality in (3). Away from half,
the squared magnitudes need no longer approximate a product
with a small enough error to round the first marginal.
The result does not exclude the smaller overlaps in #8235.
