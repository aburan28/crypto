# Vanishing Jacobi retention below the two-thirds scale

For a weight a on the multiplicative characters of a prime
field, assume 0≤a≤1 and x=Σ a≥1. With the return map R of
[#8235](https://github.com/isogeny-labs/crypto/pull/8235), put
k=‖R²(a)‖₁/x. Then

    k ≪ 1/x + p^(−3/800) + (x³/p²)^(1/5).                       (1)

Thus k tends to zero whenever x tends to infinity and
x=o(p^(2/3)). For fixed σ>0 and p^σ≤x≤p^(2/3−σ) the saving
is O(p^(−min(3/800,3σ/5))). No Fourier hypotheses are needed.
A singleton explains why the small-mass end matters.

At x=p^(2/3+o(1)), if k≥p^(−o(1)), **every pair of positive
fixed iterates of the same input** has inner product at least
x p^(−o(1)). The weights in this conclusion are the original
iterates. Their supports need not coincide. The proof gives a
quantitative recurrence also slightly above the threshold.
Whether k must vanish at the threshold remains open.

Three ingredients are important. We delete large coefficients
in just two slots of the incidence estimate from
[#8238](https://github.com/isogeny-labs/crypto/pull/8238).
This produces a positive approximation to a return. Only
one side of a weighted rectangle needs this approximation.
Finally, keeping both vector norms in the Gauss calculation
reduces the twelfth power loss of #8235 to a sixth power.

## 1. Definitions and overlap recurrence

Write q=p−1 and Γ for the multiplicative characters of F_p.
Use counting norms, a superscript minus for inversion of the
argument on Γ and a circle for subtraction of the mean. Put

    P_v(z) = Σ_χ v(χ)χ(z),
    F_v(z) = P_v(z)/√(q Σ v) off 0,1 and zero otherwise,
    T_f(χ,ψ) = |Σ_{z≠0,1} f(z)χ(z)ψ(1−z)|²/q,
    R(v) = T_{F_v}^t v⁻,       S(v) = (Σ v) R(v).

Take zero outputs for v=0. For f supported off 0,1 the row
and column sums of T_f are ‖f‖₂² by Parseval. In particular
R preserves the range [0,1], commutes with inversion by
conjugation, and

    Σ R(v) = ‖v‖₂² − (Σ v)²/q ≤ Σ v.

Let a_i=R^i(a), s_i=Σ a_i/x and L_ij=⟨a_i,a_j⟩/x.
In particular s₀=1, s₂=k, L_11=k+s₁² x/q.
Assume 1≤x≤p^0.68, take K=p^0.3 and δ=K^(−1/80)=p^(−3/800).
We will prove for all i,j≥1

    L_ij ≤ 1/x + O(δ)
           + O( [(x³/p² + Kx/p)(L_{i,j+1}+δ)]^(1/6) ).        (2)

Symmetry allows either index to advance. All constants are
absolute. At critical mass the prefactor x³/p²+Kx/p is at
most p^o(1). Whenever L_ij≥p^(−o(1)), rearranging (2) gives
L_{i,j+1}≥p^(−o(1)). Starting at L_11 proves the asserted
fixed-depth conclusion. More concretely, if L_ij≥λ then
both weights are ≥λ/4 on at least λx/2 common characters,
by discarding terms where one factor is smaller.

To deduce (1), L_12≤s₂=k as a₁≤1. If k exceeds a sufficiently
large constant times 1/x+δ, (2) gives k⁵≪x³/p²+Kx/p.
For x≤p^(2/3) the latter extra term Kx/p≤p^(−1/30)
has fifth root ≤δ. For larger x use k≤1. At x=1 a single
character of weight one gives a first return with trivial
entry (1−1/q)², so k tends to one.

## 2. A positive approximation to one return

For any weight w of mass y≤x let f=F_w. Delete coefficients
where |f|²>√K/q to obtain b. Define

    v=T_b^t w⁻,       m=R(w).

Then 0≤v≤1, Σ v≤y, and

    max_{t≠0,1} |P_v(t)| ≤ √(Ky),
    ‖v−m‖₂ ≪ δ√y.                                            (3)

For y>0 and t≠0,1 expand by orthogonality:

    P_v(t)/√(qy) = Σ_{(1−z')/(1−z)=t}
                       b(z) conjugate(b(z')) f(z'/z),

where z,z' range off 0,1. Crucially the third factor is
unchanged. For fixed t the ratios z'/z are distinct, so
‖b‖∞² Σ_r |f(r)|≤√(K/q) proves the first bound.

Replacing both b factors by f gives P_m(t)/√(qy).
Telescope the two differences and pair with any unit test
on t. Each term is covered by #8238 (2): all four counting
norms are at most one, a deleted factor has support at most
q/√K, and ‖f‖∞≤√(y/q)≤1/√K for sufficiently large p.
Thus the normalized difference off the unit has norm O(δ).
Parseval gives ‖(v−m)°‖₂≪δ√y. The mean contribution has
norm at most y/√q≤δ√y. This proves (3), including the
zero case by convention.

We also need a stability bound that does not divide by a
possibly tiny mass:

    ‖S(v)−S(m)‖₂ ≤ 4x ‖v−m‖₂                                 (4)

for weights in [0,1] of masses at most x. Indeed put
B=P_v/√q off 0,1, zero otherwise. Then S(v)=T_B^t v⁻.
Replacing v⁻ costs at most x‖v−m‖₂ by the row and column
sums. With B'=P_m/√q similarly punctured, each absolute
row or column sum of T_B−T_{B'} is at most
(‖B‖₂+‖B'‖₂)‖B−B'‖₂ by Cauchy and Parseval on the two
amplitude vectors. This bounds the operator norm by
2√x ‖v−m‖₂. Multiply by ‖m‖₂≤√x to finish.

## 3. A sharper positive rectangle estimate

Let u,v be weights of masses U,V≤x, and let f be supported
off 0,1 with norm at most one. Write M=u^t T_f v,
r(t)=Σ_{χ/ψ=t} u(χ)v(ψ), E=Σ r². Use normalized Gauss sums

    G(α)=Σ_{z≠0} α(z) exp(2πiz/p)/√p,
    B_t(ψ,χ)=√(v(ψ)u(χ)) √p/q conjugate(G(tψ/χ)),
    H=(1/q) Σ_t tr((B_t B_t*)³).

We claim

    (M−q/p)_+^6 ≤ q H E U V.                                  (5)

Let W have columns conjugate(χ(z)ψ(1−z))/√q off 0,1.
Set c=W* f and d(χ,ψ)=u(χ)v(ψ)c(χ,ψ). Then ‖Wd‖₂²≥M²
by Cauchy. With α=χ/χ', β=ψ/ψ', the Gram entry is exactly

    (√p/q) G(α) G(β) conjugate(G(αβ)) + (q/p) 1_{α=β=1}.

For nontrivial product this is the Gauss–Jacobi identity.
For trivial product and nontrivial α both first terms
(the Gram entry and the Gauss expression) equal −α(−1)/q,
using z/(1−z) and G(α)G(α⁻¹)=α(−1). On the diagonal the
entry is (q−1)/q and the Gauss expression is −1/(pq).
The diagonal correction costs at most (q/p)M since ‖d‖₂²≤M.

Fix χ,ψ' in the remaining form and extract u(χ)v(ψ').
As in #8235 §5 the inner sum pairs B_{χ/ψ'} with vectors

    √v(ψ) conjugate(c(χ,ψ)) G(ψ/ψ'),
    √u(χ') c(χ',ψ') G(χ/χ').

Their squared norms are bounded by (T_f v)(χ) and
(T_f^t u)(ψ'). Weighted Cauchy in χ,ψ' now gives

    M²−(q/p)M ≤ M (Σ_t r(t) ‖B_t‖op²)^(1/2),

because the weighted sum of the product of those squared
norm bounds is M². Divide when M>0 and use Hölder:

    (Σ r ‖B_t‖op²)³ ≤ qH (Σ r^(3/2))² ≤ qH E U V.

This proves (5).

## 4. Returning to the original iterates

Take u=a_{i−1}⁻, f=F_{a_{i−1}} and apply (3) with
w=a_{j−1}, m=a_j. Then M=⟨a_i,v⟩, so

    |M−x L_ij|≪δx,      E≤x⁴/q+Kx².

The energy bound follows by Parseval on r, using (3)
on P_v away from 1 and Σ |P_u|²≤qx there.

For H use the exact weighted sixth moment
[#8235 (3)](https://github.com/isogeny-labs/crypto/pull/8235).
Writing I(A,B)=Σ_χ A(χ) B(χ⁻¹) and U_j=Σ u^j,
V_j=Σ v^j (local subscripts for moments), it gives

    H = p/q⁶ [D + q³ I(S(u)°,S(v)°)] − U₃ V₃/q²,
    D = q²(U³V₃+V³U₃) − U³V³
        + 3U(qU₂−U²)V(qV₂−V²).

Here the centered term has absorbed both masses into S.
Drop the final negative term and restore means by positivity.
Since D≤5q² x⁴ and S(u)=U a_i⁻, we have

    I(S(u),S(v)) ≤ I(S(u),S(m)) + O(δx³)
                  ≤ x³ (L_{i,j+1}+O(δ)).

Indeed ‖S(u)‖₂≤x√x, so (3)–(4) control the first error.
The main term is exactly U (Σ m) x L_{i,j+1}. Hence

    H ≪ (x³/p²)(L_{i,j+1}+δ+x/p).

As x/p≤δ, substituting into (5) and dividing by x⁶ gives
(2), using q E U V/x⁶≤1+qK/x². This argument pays for
approximating only one side at each step. It never assumes
that v and m have nearly equal masses.

## Native replay and limits

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
checks the exact Gram formula including all exceptional
characters, the positive approximation in ratio coordinates,
Parseval with the mean restored, the energy estimate, (4),
the weighted sixth moment by direct Gram cubes and (5).
[Output](check.txt) covers 25 nonzero test pairs and 510
shifts in five fields. Cases with numerically zero truncated
mass are skipped for the normalized return calculation.
Some checks use K=1 to vary the cutoff. These small cases
test identities and intermediate bounds only.

The x³/p² term comes from the mean of the quotient count
and the overlap part of the sixth moment. At critical mass
the recurrence still permits nonvanishing retention followed
by rapidly decreasing overlaps. At polynomially larger mass
it can become vacuous. No uniform vanishing claim is made
in either regime.
