# Interior stability with unrestricted table entries

For **every support** in the marginal region below and 0 < ε ≤ .01,
every passing budget exceeds **M + .18 ε**, where

    1.9980559619682794498962228 < M < 1.9980559619682794498962229.

This removes the entrywise condition in the finite-scale result of
[#8281](https://github.com/isogeny-labs/crypto/pull/8281) at the cost
of reducing .30 to .18. The result is local in the masses. It does
not settle the global minimum.

## Setting

Use the bit vectors of 0 through 6, with real differences w_ij from
i to j. Write the symmetric nonnegative probability table as

    [ X   εY  ] / N,       N=1+ε(1+Σ y_i),    y_i=Σ_j Y_ij,
    [ εYᵀ εZ  ]

where X on 0–3 sums to one and Y and Z together sum to one.
Write q for the same blocks without ε or normalization. The chart
masses m are row sums of X and of [Yᵀ Z] on the two layers.
Take |m_i/m⁰_i−1| ≤ .00030, using the table W in check.cpp with
X and (Y,Z) separately normalized as above. More generally allow
|m_i/m*_i−1| ≤ .00031 around the certified root of
[#8280](https://github.com/isogeny-labs/crypto/pull/8280).
This contains the first region since the root differs from m⁰ by
less than one part per million relatively. Each region can also
be transported by swapping the low bits with the corresponding
relabelling. The actual light fraction is ε/N, so the scale range
includes every such law with light fraction at most 1/102.

The cost of a probability cell is its square divided by the
product of its two probability marginals and the total probability
on its directed difference. A zero cell has zero cost. For i≤j put
A_i=1+ε y_i/m_i on the heavy square and 1 on the light triangle.
Let D_w sum X plus ε times Z on horizontal differences and Y on
upward differences. Cancellation gives symmetric costs

    z_ij=N q_ij²/(m_i m_j A_i A_j D_w).

Passing requires every row and directed label cost sum ≤ B and

    Σ z_ii/b_i ≤ B,     b_i=1−Σ_j z_ij²/(2B²).

By monotonicity it suffices to exclude B=M+.18 ε. Row bounds
give b_i≥1/2.

## Boundary input

Use the moving dual of #8280 at m. The included verifier rebuilds
that certificate. Denote the nine prices by p (seven rows and the
two positive horizontal axes), the loop tangents by t, potentials
by π and fixed circle price by g. Use the 20 unordered cells of W
with positive entries, always oriented i≤j. For each, P is the sum
of prices on distinct endpoints and the applicable axial price.
Write H for **twice** the H of #8280, J for the denominator price,
and L_w for the sum of J over these cells of difference w. Put

    T=H² m_i m_j/(4J),    C=g Σ_endpoints t_i²/(2M²).

The input is the nonnegative bound

    F₀=Σ m_i π_i−M Σ p−g Σ t_i²−Σ (T−P)²/(4C) ≥ 0.

This scalar inequality depends only on m, so it holds even if
the unscaled table has no admissible boundary costs. The matching
identity says H less L_w on X and Y, unchanged on Z, with the
additional terms 2g t_i/m_i on all loops and −gM on heavy loops,
gives the coefficient of
q_ij in Σ m_i π_i. In particular Y counts only its light endpoint.

## Transport

Choose v=(0,0,0,0,.9,.5,.65) and δ_i=π_i*+1/8 on the square,
where the star denotes the exact root. Price heavy rows at
p'_i=p_i(2A_i−1), keeping other prices fixed. Form P' accordingly.
Use the following tangents and changes to direct coefficients.

    τ_i=t_i+ε m_i u_i/(2g)
    u_i=.18g on the square, L_0−v_i+gB on the triangle
    d_ij=δ_i−v_j on Y, L_w−v_i−v_j on off-diagonal Z,
         zero otherwise.

Multiply the circle residual by g N D_0. Its positive terms become
g N² q_ii²/(m_i² A_i² b_i). Completing the square against τ_i A_i
bounds each below by 2g N τ_i q_ii/m_i−g τ_i² A_i² b_i.
This remains true when D_0=0 since all loops then vanish.
Add the priced row and axis residuals. On each retained cell set

    C'=g Σ_endpoints τ_i² A_i²/(2B²),
    T'=T A_i A_j (1+ε d_ij/H)².

The two square inequalities are

    P'z+C'z² ≥ T'z−(T'−P')²/(4C'),
    T'z ≥ N [(H+ε d_ij)q_ij−J D_w].

The second follows directly by squaring and holds for D_w=0.
After dividing linear terms by N, the new denominator charge on
Z is −ε L_w. The trace charge is −gB on X loops and −εgB on
Z loops. Substitution of u and d thus changes the coefficients
by −εv_i per light endpoint and adds εδ_i on Y.

For the omitted singleton 03 use p'_0+p'_3 ≥ p_0+p_3 >
(m_0+.01)(m_3+.01)(π_0+π_3). Every omitted upward label is
entirely omitted. For each, the verifier checks

    V Σ_label (m_i+.01)m_j/(p_i+p_j) < 1,
    V=max(0, max_cross [π_j+ε(δ_i−v_j)]).

Weighted Cauchy gives Σ_label P'z ≥ NV D_w, also true at
zero total. All unused quadratic terms are nonnegative.
Consequently passing implies

    0 ≥ F = N Σ m_i(π_i−εv_i)+εN δ·y
            −B Σ p'−g Σ τ_i² A_i²−Σ (T'−P')²/(4C').

## Fifteen interval comparisons

The vector y lies in the simplex with vertices 0 and the four
unit vectors. Draw two independent vertices a,b with mean y.
Replace each product of affine factors f h in the displayed
formula and in T',P',C' by

    [f(a)h(b)+f(b)h(a)]/2.

Apply this before taking the quadratic-over-linear penalties,
leaving factors independent of y alone. All polarized C' are
positive. Expectations recover the inputs, so convexity of
(x,c) ↦ x²/(4c) gives F at least the average of the resulting
pair bounds. There are only 15 unordered pairs.

For each pair use Δ for the divided difference from ε=0.
With R=(T−P)/(2C) and U=ΔT'−ΔP', the exact divided difference
of its penalty is

    R(U−R ΔC') + ε (U−2R ΔC')²/(4C').

The verifier uses pairs (a,d) representing a+εd with interval
ε in [0,.01]. Product differences use Δ(fh)=Δf h(0)+f Δh,
and quotient differences use (Δf−(f/h)(0) Δh)/h. No division
by ε occurs. It proves each pair exceeds F₀ by more than
.007 ε, a contradiction.

For tight R intervals reuse the 72 vertices in #8280. With
s the maximum relative displacement and R* the root cost,
the numerator T−P−2(R*)C has zero
constant term. Its linear coefficient is "diff" in evaluate,
and "rest" bounds the absolute higher terms divided by s²
by the same expansion as in #8280. Thus rb bounds |R−R*|
by maximizing ρ(|diff|+ρ rest)/(2 lower) at ρ=.00031.
Only diff varies by direction in this expression, linearly.
Use T=P+2CR to avoid losing that cancellation.

## Replay

Run `sh replay.sh` with C++17 and GMP. This rebuilds the root
and shell proof and checks the interval comparisons using 256
fractional bits with outward rounding. Floating point chooses
candidate response coefficients only. As a separate cross-check
at ε=.01 and root masses, endpoint solves for the tangents and
direct coefficients from the desired linear form by scanning
labels and evaluates all 15 penalties directly without divided
differences. The interval comparisons establish the continuum
claim. initial.md records the preliminary approach before the
change of multiplier and introduction of the Y premium.
