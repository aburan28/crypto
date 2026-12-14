# Uniform restriction for weighted Jacobi rectangles

We extend [#8239](https://github.com/isogeny-labs/crypto/pull/8239)
from returns to arbitrary unit vectors and two arbitrary
weights. The estimate uses the returns of the **original**
weights. Thus a large rectangle forces simultaneous overlap
conditions, which apply separately to every large subrectangle.

## 1. Results

Let p be an odd prime, q=p−1, Γ the multiplicative characters
of F_p. Use counting norms and let f be any complex vector off
0,1 with ‖f‖₂≤1. Put

    T_f(χ,ψ) = |Σ_z f(z) χ(z) ψ(1−z)|²/q.

Let u,v take values in [0,1] on Γ with positive masses U,V.
Write M=√(UV), X=max(U,V), and define

    Λ(u,v) = sup_f u^t T_f v / M.

This is the squared operator norm of the linear map with
entries √(u(χ)v(ψ)/(qM)) χ(z) ψ(1−z). Parseval gives row
and column sums ‖f‖₂² for T_f, so Λ≤M/X.

For a weight a write a⁻(χ)=a(χ⁻¹) and define

    P_a(z)=Σ_χ a(χ)χ(z),
    F_a(z)=P_a(z)/√(q Σ a) off 0,1, zero otherwise,
    R(a)=T_{F_a}^t a⁻,       I(a,b)=Σ_χ a(χ)b(χ⁻¹).

Use R(0)=0. Parseval gives ‖F_a‖₂≤1, 0≤R(a)≤1 and
Σ R(a)=Σ a²−(Σ a)²/q≤Σ a. Conjugation gives R(a⁻)=R(a)⁻.

**Uniform bound.** For M≤p^0.67,

    Λ(u,v) ≤ min( M/X,
        1/M + C p^(−1/320) + [M² I(R(u),R(v))/p²]^(1/8) ).     (1)

Here C is absolute. In particular I(R(u),R(v))≤M²/X.
There is no bound required on any individual Fourier
coefficient or on ‖f‖∞ beyond the norm hypothesis.

* If M grows and M=o(p^(2/3)), then Λ tends uniformly to
  zero. For p^σ≤M≤p^(2/3−σ) the bound is
  O(p^(−min(1/320,3σ/8))).
* For M=(c+o(1))p^(2/3) with fixed c>0,

      limsup Λ ≤ min(1, (ρ c³)^(1/8)),   ρ=1/2−10^(−8).         (2)

  Indeed on any subsequence with Λ bounded below, X=O(M),
  so both masses are comparable to p^(2/3). Apply the strict
  two-step bound of [#8238](https://github.com/isogeny-labs/crypto/pull/8238)
  to each weight. Then ‖R(u)‖₂²=Σ R²(u)+(Σ R(u))²/q
  ≤(ρ+o(1))U and likewise for v. Cauchy proves (2).
  The limsup is below 0.918 at c=1, and below one for
  c<ρ^(−1/3). This is a constant gap. We have no decay
  theorem at c=1.

* For M=p^(2/3+o(1)), if Λ≥p^(−o(1)), then for all fixed
  i,j≥1,

      I(R^i(u),R^j(v)) ≥ M p^(−o(1)).                         (3)

  Thus at each fixed pair of depths there are at least
  M p^(−o(1)) common characters after inversion where both
  weights are ≥p^(−o(1)). This follows by discarding terms
  with either factor below I/(4X), since X≤M/Λ. These sets
  may vary with the depths.

## 2. Truncating the field vector

If X>p^0.68 then M/X≤p^(−0.01) in (1). Otherwise take
K=p^(1/4) and let b agree with f except where |f|²>√K/q,
setting those entries to zero. With m=u^t T_b v,

    u^t T_f v / M ≤ m/M + M/q + O(K^(−1/80)).                  (4)

Indeed the diagonal terms z=w in the expansion cost at most
M/q after normalization. Off the diagonal the summands are

    f(z) conjugate(f(w)) P_u(z/w) P_v((1−z)/(1−w)) / (q M).

The normalized character sums P_u/√(qU), P_v/√(qV)
have counting norm ≤1 on the nonzero group and supremum
≤√(X/q)≤1/√K for large p. Telescope the change in the two
field factors. Each term contains a deleted factor supported
on at most q/√K elements. Apply #8238 (2) to the four
functions, interchanging z and w to match its ratio convention.
This proves (4).

Define the nonnegative vectors

    A=T_b v,    B=T_b^t u.

They have masses ≤V,U respectively and satisfy

    |P_A(z)|≤√(KV),       |P_B(z)|≤√(KU)      (z≠0,1).        (5)

For A, orthogonality fixes the ratio of the two field
arguments. For this nonunit ratio the ratios of their
complements are distinct. The result follows from
‖b‖∞² Σ_s |P_v(s)|≤(√K/q)q√V. The other case interchanges
the arguments with their complements.

## 3. Controlling the quotient weights in the Gram form

For t∈Γ put

    r(t) = Σ_{χ/ψ=t} u(χ)v(ψ) √(A(χ)B(ψ)),
    s(t) = Σ_{χ/ψ=t} u(χ)B(ψ),
    d(t) = Σ_{χ/ψ=t} A(χ)v(ψ).

By Cauchy, Σ r≤√(U m)√(V m)=M m. Another Cauchy at
each t, using 0≤u,v≤1, gives r(t)²≤s(t)d(t). By (5),

    Σ s² = (1/q) Σ_{z≠0} |P_u(z)P_B(z)|² ≤ U⁴/q+KU²,

and similarly Σ d²≤V⁴/q+KV². Hence

    Σ r² ≤ (M⁴/q) √((1+qK/U²)(1+qK/V²)).                      (6)

The square roots of A and B keep the original weights
inside the sixth moment while controlling the quotient count.

Write G(α)=Σ_{z≠0} α(z) exp(2πiz/p)/√p and

    W_t(ψ,χ)=√(v(ψ)u(χ)) √p/q conjugate(G(tψ/χ)),
    H=(1/q) Σ_t tr((W_t W_t*)³).

We have

    m(m−q/p) ≤ Σ_t r(t) ‖W_t‖op.                              (7)

For detail let J have columns conjugate(χ(z)ψ(1−z))/√q off
0,1. Set c=J* b, e(χ,ψ)=u(χ)v(ψ)c(χ,ψ). Then ‖Je‖₂²≥m²
by Cauchy. As in #8239 §3, the Gram entry with α=χ/χ'
and β=ψ/ψ' is

    (√p/q) G(α) G(β) conjugate(G(αβ)) + (q/p) 1_{α=β=1}.

The correction costs ≤(q/p)m. Fix χ,ψ' and extract
u(χ)v(ψ'). What remains pairs W_{χ/ψ'} with the vectors

    √v(ψ) conjugate(c(χ,ψ)) G(ψ/ψ'),
    √u(χ') c(χ',ψ') G(χ/χ').

Their norms are at most √A(χ), √B(ψ') since |G|≤1.
This proves (7). Hölder now bounds the sixth power of the
right side by qH (Σ r)^4 Σ r². For m>q/p use (6), cancel
m⁴ and use m²≥(m−q/p)². The resulting inequality, also
trivial for smaller m, is

    [(m−q/p)_+/M]^8 ≤ H √((1+qK/U²)(1+qK/V²)).                (8)

## 4. Keeping the leading constant

Use the exact weighted sixth moment
[#8235 (3)](https://github.com/isogeny-labs/crypto/pull/8235).
With a circle denoting subtraction of means and U_j=Σ u^j,
V_j=Σ v^j it gives

    H = p/q⁶ [D + q³ UV I(R(u)°,R(v)°)] − U₃ V₃/q²,
    D = q²(U³ V₃+V³ U₃) − U³ V³ + 3U(qU₂−U²)V(qV₂−V²).

Dropping the final subtraction, restoring means and using
D≤5q² UV X², the right side of (8) is at most

    (p/q³) √((U²+qK)(V²+qK)) [I(R(u),R(v))+5X²/q].            (9)

For M≤p^0.67, X≤p^0.68 the radical is bounded by

    M² + 2X√(qK) + qK ≤ M² + O(p^1.305).

Since I≤M and X²/q=O(p^0.36), (9) is at most

    M² I(R(u),R(v))/p² + O(p^(−0.025)).

Taking eighth roots costs an additive O(p^(−1/320)).
Combining with (4) proves (1).

## 5. All positive depths and subrectangles

For any pair of weights a,b let M'=√((Σ a)(Σ b)). If
M'=p^(2/3+o(1)) and Λ(a,b)≥p^(−o(1)), (1) gives

    I(R(a),R(b)) ≥ (p²/M'²) (Λ(a,b)−1/M'−C p^(−1/320))_+^8.

This starts (3). Put a_i=R^i(u), b_j=R^j(v).
Given a lower bound M p^(−o(1)) for I(a_i,b_j), write

    I(a_i,b_j) = (a_{i−1}⁻)^t T_{F_{a_{i−1}}} b_j⁻.

Each input mass is at least this overlap by the row and
column sums and at most X=p^(2/3+o(1)). Thus the preceding
bound applies to these inverted inputs, giving the desired
overlap at (i,j+1) by inversion symmetry. Interchanging the
roles advances i. This proves (3).

In fact for every pair of subweights u'≤u and v'≤v for
which a single unit vector gives (u')^t T_f v'≥M p^(−o(1)),
the same argument starts from u',v'. Their masses are again
between the observed value and X. All these conclusions
hold simultaneously for fixed depths. No shared choice of
characters across distinct subrectangles is required.

## Native replay

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
checks the change in the quadratic form under truncation,
the two Fourier bounds, the quotient majorization and the
energy bounds. It compares directly formed weighted Gram
cubes with the sixth-moment formula, tests (7) with the
Schatten-six norm upper bound and checks (8). The
[output](check.txt) covers 40 pairs, 816 shifts and 263
deleted coefficients over five fields. Some cases use K=1
to exercise the cutoff. These checks cover finite identities
and intermediate bounds, leaving the asymptotic incidence
estimate to the cited proof.
