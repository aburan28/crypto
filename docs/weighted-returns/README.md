# An iterated grid of Jacobi returns

[The sixth moment in #8234](https://github.com/isogeny-labs/crypto/pull/8234)
forced two projections to overlap. Its output lacked the
pointwise bound used at the input. Here a weighted version
closes under iteration. One can advance either projection
independently, keeping **all** earlier overlap constraints.

We prove a fixed-depth necessary condition near the two-thirds
scale. The depth depends on the losses. We do not obtain a
power saving for the overlap or exclude a surviving rectangle.

## 1. Return map and theorem

Let p be a large prime, q=p−1, N=p^(2/3) and Γ the character
group of the nonzero field elements. Use counting norms.
For f supported off 0,1 with ‖f‖₂≤1 write

    T_f(χ,ψ) = |Σ_z f(z) χ(z) ψ(1−z)|²/q.

Its rows and columns sum to ‖f‖₂² by Parseval. For a weight
a on Γ with values in [0,1] put

    x_k = Σ_χ a(χ)^k,     x=x_1,     a⁻(χ)=a(χ⁻¹),
    P_a(z) = Σ_χ a(χ) χ(z),       Δ(a)=max_{z≠0,1}|P_a(z)|,
    F_a(z) = P_a(z)/√(qx) off 0,1 and zero otherwise,
    R(a) = T_{F_a}^t a⁻.

Use zero outputs for x=0. For b use y_k,y. Write
I(a,b)=Σ_ψ a(ψ)b(ψ⁻¹). An admissible weight satisfies

    x ≤ BN,     Δ(a) ≤ p^(1/6) √N,      1 ≤ B ≤ p^0.005.       (1)

Suppose a,b are admissible and

    a^t T_f b ≥ λ₀ N,       0 < λ₀ ≤ 1.

Define λ_{k+1}=2^(−10) B^(−14) λ_k^12. For any d≥1 such that
λ_d≥p^(−1/5), write a_i=R^i(a), b_j=R^j(b). Then

    I(a_i,b_j) ≥ λ_{i+j−1} N,      i,j ≥ 1,   i+j ≤ d+1.       (2)

All these weights are admissible with the original B. In
particular both factors in (2) simultaneously exceed
λ_{i+j−1}/(4B) on at least λ_{i+j−1} N/2 characters after
the indicated inversion. Indeed dropping smaller factors
costs at most half the lower bound. One can also discard
the trivial character at cost one. No distinctness between
the sets for different pairs is asserted.

The closed form is λ_k=λ₀^(12^k) (2^(−10) B^(−14))^((12^k−1)/11).
Thus every fixed depth works for B,1/λ₀=p^o(1), or sufficiently
small fixed power losses depending on the requested depth.

## 2. Entering from an ordinary rectangle

Suppose X,Y are nonempty, M=√(|X||Y|), and

    Σ_{X × Y} T_f ≥ ηM,     0<η≤1,      √p ‖f‖∞ ≤ K.

Take a=T_f 1_Y, b=T_f^t 1_X. Both lie in [0,1], and have
masses at most |Y|,|X| respectively. The row and column
sums give |X|,|Y|≤M/η. On X × Y apply Hölder to the three
factors (T_f a b)^(1/3), (T_f/a)^(1/3), (T_f/b)^(1/3),
omitting zero entries. This gives

    a^t T_f b ≥ (ηM)³/(|X||Y|) = η³ M.

For r≠0,1, expanding P_a(r) fixes the ratio of the two field
arguments by orthogonality. The ratio of their complements
takes each value at most once, since the two ratios determine
the arguments. Thus

    |P_a(r)| ≤ (K²/p) Σ_{s≠0} |P_{1_Y}(s)| ≤ K² √|Y|.

Likewise Δ(b)≤K²√|X|. Hence one can use

    B=max(1,M/(ηN)),     λ₀=min(1,η³ M/N)

provided B≤p^0.005 and K²√B≤p^(1/6). For example in the
notation of #8234 take η=L^(−14), K=L^203, L=p^ε for fixed
0<ε≤0.0000025. Throughout N L^(−94)≤M≤N one has B≤L^14
and λ₀≥L^(−136), so d=2 works even at the largest ε
(λ₂≥2^(−130)L^(−22132)). Larger d requires smaller losses.

## 3. Why the output stays flat

Parseval gives ‖F_a‖₂²=x₂/x−x/q≤1 for x>0. Hence R(a)
takes values in [0,1] and has mass x₂−x²/q≤x. Conjugation
gives R(a⁻)=R(a)⁻. For t≠0,1, orthogonality gives

    P_{R(a)}(t) = Σ_{z,w≠0,1 : w=1+t(z−1)}
                      F_a(z) conjugate(F_a(w)) P_a(w/z).

Since z≠w and the pairing is injective in both arguments,
Cauchy gives Δ(R(a))≤‖F_a‖₂² Δ(a). This proves closure.
In particular when x≥λN the next normalized vector satisfies
√q ‖F_a‖∞ ≤ Δ(a)/√(λN), with the *original* Fourier bound
available at every later step where the same mass bound holds.

## 4. A weighted sixth moment

Put g(α)=Σ_{z≠0} α(z) exp(2πiz/p)/√p, and define

    U_t(ψ,χ)=√(b(ψ)a(χ)) √p/q conjugate(g(tψ/χ)),
    H = (1/q) Σ_t tr((U_t U_t*)³).

With ° denoting subtraction of the mean, the exact formula is

    H = p/q⁶ [D + q³ xy I(R(a)°,R(b)°)] − x₃ y₃/q²,          (3)
    D = q²(x³ y₃ + y³ x₃) − x³ y³
        + 3x(q x₂−x²)y(q y₂−y²).

Here I extends bilinearly. We give the details since the
unrestricted terms depend on third moments of the weights.

Expand the cyclic trace with Gauss variables z_i for the
entry at (ψ_i,χ_i), w_i for the conjugated entry at
(ψ_{i+1},χ_i), i modulo three. Each index contributes its
weight once. Put u_i=z_i/w_i and v_i=w_i/z_{i+1}. Averaging
over t forces ∏u_i=∏v_i=1. After summing the indices the
product is ∏ P_a(u_i) P_b(v_i). Set w_1=1 temporarily and put
X=u_1, Y=1/u_2, V=1/v_1, W=v_3. The product becomes

    K_a(X,Y) K_b(V/W,1/W),
    K_a(X,Y)=P_a(X) conjugate(P_a(Y)) P_a(Y/X).

The phase argument Σ(w_i−z_i) is (Y−1)(V−W)−(X−1)(1−W).
Summing over the free nonzero scale gives p times the
indicator of zero argument minus one. The unrestricted sum
of K_a is q² x₃ by orthogonality, giving the final subtraction
in (3) after the q^(−6) normalization.

Zero argument means the two points are collinear with (1,1).
The center contributes K_a(1,1)=x³. Inclusion-exclusion for
either point equal to the center gives the first two terms
of D. On each vertical, horizontal or diagonal line through
the center, the noncentral sum for a is x(q x₂−x²) by Parseval.
This gives the last term of D. For each remaining slope t,
the noncentral sum is qx P_{R(a)}(t) by §3. Summing products
over t≠0,1 gives q³xy I(R(a)°,R(b)°) by orthogonality.

## 5. Forcing an overlap

Suppose a^t T_f b≥λN with 0<λ≤1 and
λ'=2^(−10) B^(−14) λ^12≥p^(−1/5). Let V have columns
conjugate(χ(z)ψ(1−z))/√q off 0,1. Write c=V* f and
d(χ,ψ)=a(χ)b(ψ)c(χ,ψ). Cauchy gives

    ⟨d,V*V d⟩ ≥ |⟨f,Vd⟩|² ≥ λ² N².

For α=χ/χ', β=ψ/ψ' the Gram entry agrees with

    (√p/q) g(α) g(β) conjugate(g(αβ))

when αβ≠1, by the Gauss–Jacobi identity (group the two
Gauss arguments by their sum). For αβ=1 off the diagonal,
both magnitudes are 1/q by the substitution z↦z/(1−z)
for the actual entry and g(1)=−1/√p for the model. Each
row and column has at most q exceptions including the
diagonal, so the error operator has norm ≤4. Its cost is
≤4‖d‖₂²≤4BN=o(λ² N²) under the stated lower bound on λ'.

Fix χ,ψ' in the model form. Extract a(χ)b(ψ'). The remaining
sum pairs U_{χ/ψ'} with vectors having entries

    √b(ψ) conjugate(c(χ,ψ)) g(ψ/ψ'),
    √a(χ') c(χ',ψ') g(χ/χ').

Both norms are ≤1 by the row and column sums. Thus with
r(t)=Σ_{χ/ψ'=t} a(χ)b(ψ') we have

    Σ_t r(t) ‖U_t‖op ≥ λ² N²/2.

By (1) and Parseval,

    Σ r² = (1/q) Σ_z |P_a(z) P_b(z)|²
         ≤ x² y²/q + Δ(a)² y ≤ 3 B⁴ N⁴/p.

Here z ranges over nonzero elements and N³=p². Hölder with
exponents 6,6,3/2 on ‖U_t‖op, r^(1/3), r^(2/3) gives

    H ≥ (λ² N²/2)^6 / [q (Σ r²) (xy)^4] ≥ λ^12/(192 B^12).

In (3), pD/q⁶ ≤ O(B⁴ p^(−1/3))=o(λ^12/B^12) by the bounds
on B and λ'. Dropping the negative term, restoring means
and using pxy/q³≤2B²/N now yields

    I(R(a),R(b)) ≥ λ' N.                                      (4)

## 6. Advancing either coordinate

Equation (4) starts (2) at (1,1). Given an overlap at (i,j),
write it as

    I(a_i,b_j) = (a_{i−1}⁻)^t T_{F_{a_{i−1}}} b_j⁻.

Apply (4) with these two inverted weights, which satisfy (1)
by §3. The result is I(a_i⁻,b_{j+1}⁻)=I(a_i,b_{j+1}).
Exchanging sides advances i instead. This proves (2) by
induction. The grid uses deterministic iterates of the same
two original weights throughout.

The return mass decreases exactly by Σ a(1−a)+x²/q at one
step. This alone gives no contradiction at fixed depth when
x is around N. A useful remaining question is whether the
grid forces faster loss of mass or cancellation in the
noncentral slope sums in §4.

## Native replay

Run `sh replay.sh` with C++17 and UBSan. The [check](check.cpp)
uses direct weighted Gram cubes and independently formed
Jacobi projections. It checks (3), inversion, the mass and
Fourier identities, contraction and quotient energy over five
fields. Four starting pairs per field are tested at three
stages, including inverted and returned weights. The
[output](check.txt) covers 1,224 shifts. These are algebraic
checks only. The large-p inequalities are proved above.
