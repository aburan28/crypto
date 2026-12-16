# A sixth moment and two simultaneous Jacobi projections

Following [#8233](https://github.com/isogeny-labs/crypto/pull/8233),
we obtain an exact sixth moment for restricted Gauss matrices.
It forces both sides of a near-threshold rectangle to generate
new biased rectangles with a common set of columns up to inversion.
The new vectors are specified by the sides alone. We also improve
the loss in the size bound from L^(−500) to a constant times
L^(−280/3). The main exponent 2/3 remains open to improvement.

## 1. Statement

Let p be a sufficiently large prime, q=p−1, Γ the character group
of the multiplicative group of F_p. Use counting norms and put

    T_f(χ,ψ) = |Σ_{z≠0,1} f(z) χ(z) ψ(1−z)|²/q.

For any nonempty S ⊂ Γ define

    P_S(z) = Σ_{χ∈S} χ(z),
    F_S(z) = P_S(z)/√(q|S|) off 0,1 and zero otherwise,
    m_S(ψ) = Σ_{χ∈S} T_{F_S}(χ⁻¹,ψ).

Thus m_S measures how much squared Fourier mass returns to S
after multiplying by ψ(1−z). By Parseval

    0 ≤ m_S ≤ 1,       Σ_ψ m_S(ψ) = |S|(1−|S|/q).

Use the hypotheses of #8233 in any frame. Explicitly take
L=p^ε for fixed 0<ε≤0.0000025, η=L^(−14), f supported off 0,1,
h=‖f‖₂²≤1, ‖f‖∞≤L^203/√p and max T_f≤2L^(−200).
Suppose X,Y ⊂ Γ are nonempty, M=√(|X||Y|), and

    |Σ_{X × Y} (T_f − h/q)| ≥ ηM.

Then

    M ≫ η^(20/3) p^(2/3).                                      (1)

In the range M≤p^0.73, there are A⊂X, B⊂Y with |A|,|B|≥ηM/2
and a common set J of nontrivial characters such that

    |J| ≫ η^20 p²/M²,
    min(m_A(ψ), m_B(ψ⁻¹)) ≥ τ = c η^21 p²/M³     (ψ∈J)          (2)

for an absolute c>0. Thus every column of A⁻¹ × J for F_A and
B⁻¹ × J⁻¹ for F_B has positive discrepancy at least τ/2 summed
over its rows. Indeed the uniform contribution is ≤M/(ηq)=o(τ).
At M around p^(2/3) these columns account for a large fraction
of the total mass summed over the indicated rows, up to L losses.

## 2. A core and a lower bound on its sixth moment

The row and column sums h imply ηM≤|X|,|Y|≤M/η. A negative
discrepancy requires M≥ηq. We can therefore assume positive
discrepancy and M≤p^0.73 throughout the proof of (1)–(2).
By #8233 (2), M≥p^(2/3)L^(−500).

Repeatedly delete a row or column whose current mass is below
η²/8. The cost is ≤ηM/4. Call the surviving sets A,B of sizes
x,y. They have mass ≥3ηM/4, so x,y≥3ηM/4.

Write E(S)=Σ_t |{(a,b)∈S² : a/b=t}|². On Γ use counting convolution
and W=1_A * 1_{A⁻¹} * 1_A. This nonnegative weight sums to x³
and its sum on A is E(A). Consequently

    (η²/8) E(A) ≤ Σ_{χ∈Γ,ψ∈B} W(χ) T_f(χ,ψ)
                 ≤ x³ y/q + L^406 √(xy E(A)).

Indeed in the expansion of T_f the diagonal costs at most x³y/q.
Off the diagonal the two ratios z/w and (1−z)/(1−w) determine
z,w. Use |f(z) f(w)|≤L^406/p and bound the two Fourier means by
mean |P_A|³ ≤ √(x E(A)) and mean |P_B| ≤ √y by Parseval.
Absorbing the square root gives

    E(A) ≪ η^(−2) x³ y/p + η^(−4) L^812 xy ≪ η^(−2) x³ y/p,

since x≥3ηM/4 and M≥p^(2/3)L^(−500). Interchange A,B for
the second estimate. Thus r(t)=|{(a,b)∈A × B : a/b=t}| satisfies

    Σ r² ≤ √(E(A) E(B)) ≪ η^(−2) M⁴/p                          (3)

by Cauchy on the two internal quotient counts.

Let e(z)=exp(2πiz/p), g(χ)=Σ_{z≠0} χ(z)e(z)/√p and put

    U_t(b,a)=√p/q conjugate(g(tb/a)),     b∈B, a∈A.

We have Σ r(t) ‖U_t‖op ≫ η³ M² by the argument of #8233 (5).
For clarity, discard entries above 8/(ηM), costing ≤ηM/4 by
Σ T_f²≤2 (the injective ratio map and Parseval). On retained
indices let V have columns conjugate(a(z)b(1−z))/√q off 0,1,
and d=V* f. Extend d by zero elsewhere. Then

    ⟨d,V*Vd⟩ ≥ ‖d‖₂⁴ ≥ η² M²/4.

By the Gauss–Jacobi identity the Gram entry indexed by (a,b),(a',b')
equals g(a/a') g(b/b') U_{a/b'}(b,a') except when ab=a'b'.
The error has bounded operator norm since off the diagonal each
exception costs ≤2/q and each row and column has ≤q exceptions.
This costs O(‖d‖₂²)=O(M) in the form. For fixed a,b' the two
vectors on either side of U have product of norms ≤8√(xy)/(ηM).
This proves the asserted estimate. Hölder with exponents 6, 6, 3/2
on ‖U_t‖op, r^(1/3), r^(2/3) and (3) now gives

    H = (1/q) Σ_t tr((U_t U_t*)³)
      ≫ (η³ M²)^6 / [q (Σ r²) (Σ r)^4] ≫ η^20.                (4)

## 3. Exact sixth moment for arbitrary nonempty A,B

Let m° denote subtraction of the mean on Γ. We claim

    H = p/q⁶ [D + q³ xy Σ_ψ m°_A(ψ) m°_B(ψ⁻¹)] − xy/q²,        (5)
    D = q²(x³y + y³x) − x³y³ + 3x²(q−x)y²(q−y).

Expand the trace with cyclic indices i=1,2,3. Use field variables
z_i for U_t(b_i,a_i) and w_i for its paired conjugate at (b_{i+1},a_i).
Summing the indices leaves the product of P_A(u_i) P_B(v_i), where

    u_i=z_i/w_i,    v_i=w_i/z_{i+1}.

Averaging t imposes ∏ u_i=1, hence ∏ v_i=1. Every such pair of
triples has one free common scale w_1. With w_1 initially set to 1
put X=u_1, Y=1/u_2, R=1/v_1, S=v_3. The two products are

    K_A(X,Y) K_B(R/S,1/S),
    K_A(X,Y)=P_A(X) conjugate(P_A(Y)) P_A(Y/X).

The additive phase has argument Σ(w_i−z_i), equal to

    (Y−1)(R−S) − (X−1)(1−S).

Summing over the common nonzero scale contributes p times the
indicator of zero argument minus one. Each unrestricted sum of K
is q² times its set size by orthogonality. With the factor q^(−6)
from the six entries the minus one gives −xy/q².

For the zero argument condition the two pairs (X,Y) and
(R/S,1/S) lie on the same line through (1,1), allowing either
pair to be the center. Center cases cost q²(x³y+y³x)−x³y³ by
inclusion-exclusion. For each of the vertical, horizontal and
diagonal lines the noncentral sum of K_A is x²(q−x) by Parseval.
Together these give D. For other slopes s put

    C_A(s)=Σ_{X,Y≠0,1 : Y−1=s(X−1)} K_A(X,Y).

The remaining contribution inside brackets is Σ_{s≠0,1} C_A(s) C_B(s).
Expanding the definition of m_A gives

    q² x m°_A(ψ) = Σ_{s≠0,1} C_A(s) conjugate(ψ(s)),

since centering removes X=Y. Orthogonality with the inverse
character on the B side proves (5).

## 4. Consequences and limits

In our range pD/q⁶ ≪ η^(−2) M⁴/p³ = o(η^20). Combining (4)
and (5) therefore gives

    Σ_ψ m_A(ψ) m_B(ψ⁻¹) ≫ η^20 p²/M²,

since restoring the means only increases the sum. The left side
is ≤min(x,y)≤M, proving (1). Dropping the trivial character costs
at most one. Dropping terms where either factor is below τ costs
at most τ(x+y)≤2c η^20 p²/M². This proves (2).

The return vectors have additional restrictions. For any S=A,B
and nontrivial ψ, the Gauss–Jacobi bound on each summand from
P_S gives max_χ T_{F_S}(χ,ψ) ≤ p|S|/q². Also on nonzero arguments
|P_S|⁴ sums to q E(S). For example

    Σ_z |F_A(z)|⁴ ≤ E(A)/(q x²) ≪ η^(−2) M²/p².

This fourth moment does not provide the pointwise flatness of
the original f. One cannot simply reapply the theorem to F_A.
A saving over M for the overlap in (5) at M near p^(2/3)
would improve the exponent if it beats the η losses. No such
uniform saving is proved here.

## Replay

Run `sh replay.sh` with a C++17 compiler and UBSan. The [native
check](check.cpp) forms the Gram cubes directly, computes each
return from punctured-field sums, and separately sums slope
products. It checks the centered identity and (5) for full,
singleton and patterned sets over five fields. [Output](check.txt)
covers 816 matrices in 40 averages. These finite tests check
normalizations and exceptional contributions, not asymptotic bounds.
