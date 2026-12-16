#set page(paper: "a4", margin: 1.8cm)
#set text(size: 9.6pt)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14.5pt, weight: "bold")[Anassociative Killing Geometry: 2-Dimensional Chiral Defect Algebras for Ordinary Elliptic Curves] \
  #v(2pt)
  #text(size: 8.8pt)[`research/anassociative_killing_geometry_20261212` · strictly ordinary non-special curves ($j != 0, 1728$) · 17 Lean 4 theorems (`0 sorry`) · empirical counts `[pcc:unverified]` · no speed or breakthrough claim]
]

= Problem Statement and Intrinsic Axiomatization
Classical elliptic-curve frameworks view a point $P$ as a coordinate tuple on a curve or cover, an invertible sheaf, or a divisor variable inside Semaev's summation polynomials. Here we introduce *Anassociative Killing Geometry*: each non-identity point $P$ of an ordinary non-special elliptic curve $E_(a,b) : y^2 = x^3 + a x + b$ ($Delta != 0$, $j != 0, 1728$, $"char"(K) != 2, 3$) is realized as the $"GL"_2(K)$-isomorphism class of a rigid 2-dimensional non-associative, non-commutative, unitless algebra $(frak(A)_P, star)$ governed solely by basis-free operator trace and determinant axioms:
1. *Trace-Chirality Splitting:* Define $tau_+(u) = 1/2 "Tr"(L_u + R_u)$ and $chi(u) = 1/2 "Tr"(L_u - R_u)$ with $chi != 0$. There exists a unique chiral axis $v_chi in ker(tau_+)$ satisfying $chi(v_chi) = -1$ and iso-determinantal chirality $det L_(v_chi) = det R_(v_chi)$.
2. *Seed Closure and Rank-1 Commutator:* $e_0 := v_chi star v_chi in ker(chi) backslash {0}$ satisfies $tau_+(e_0 star e_0) = 0$ and $[u, v_chi]_star = 1/2 (u star v_chi - v_chi star u) = psi(u) e_0$.
3. *Killing–Symplectic Balance:* Let $cal(K)_a (u, w) = 1/4 "Tr"((L_u + R_u)(L_w + R_w)) + a/4 psi(u) psi(w)$ and $Omega(u, w) = 1/2 (psi(u) chi(w) - chi(u) psi(w))$. Requiring $cal(D)_(a,b)(frak(A)) := det cal(K)_a + b det Omega = 0$ forces the canonical invariants $X = 2 tau_+(e_0)$ and $Y = -2 chi(e_0 star e_0)$ onto the short Weierstrass locus $4 cal(D)_(a,b) = X^3 + a X + b - Y^2 = 0$, with $"Aut"_K (frak(A)_P) = {"id"}$ everywhere (including $X = 0$ since $b != 0$, and $2$-torsion $Y = 0$).

= Machine-Checked Structural Theorems (`lean/AnassociativeKillingGeometry.lean`)
All 17 core theorems in `lean/` compile under `leanprover/lean4:v4.35.0` and pass `tools/lean/proof-gate.sh` (`0 sorry`, `0 native_decide`):
- *Opposite-Algebra Group Inversion & 2-Torsion Self-Duality:* $(frak(A)_P)^"op" tilde.equiv frak(A)_(-P)$, so $2$-torsion points are precisely the anti-self-dual chiral defect algebras ($frak(A)_P^"op" tilde.equiv frak(A)_P$).
- *Subalgebra–Associator Coincidence & Collinear Conservation:* On $u(t) = 2 e_0 + t v_chi$, both $det[u, u star u]$ (1D subalgebras) and $[u, u, u]_star$ (3-power associativity) are governed by the same horizon cubic $f_P^"hor"(t) = t^3 - 4 X_P t - 4 Y_P$; along any collinear triple $P_1 plus.o P_2 plus.o P_3 = cal(O)$ ($Y = lambda X + nu$), the state $u_L = 2 e_0 - lambda v_chi$ conserves $[u_L, u_L, u_L]_(star_P) = -(lambda^3 + 4 nu) e_0$.
- *Symplectic–Killing Clifford Spin-Sphere:* $S_P := Omega^(-1) cal(K)_a (frak(A)_P) in frak("sl")_2(K)$ satisfies $S_P^2 = b I_2$ ($b != 0$) and recovers chord addition via $-det(S_P - S_Q) = (X_P - X_Q)^2 X_(P plus.o Q)$.
- *Grassmannian $"Gr"(4, W_7)$ Gauge Cohomology:* Every $frak(A)_P$ is globally derivation-rigid ($"Der"_K (frak(A)_P) = {0}$, verified across all $1,022$ points of $E(FF_1009) backslash {cal(O)}$ `[pcc:unverified]`). Its $4$D $frak("gl")_2$-coboundary plane $Pi_P = "Im"(d^1_P) subset K^8$ vanishes on the universal anomaly functional $Lambda(c) = 2 c_010 + c_011 + 2 c_100 - c_101 + 2 c_111 = 0$, embedding $E_(a,b) backslash {cal(O)} arrow.hook "Gr"(4, W_7)$ such that $Pi_(-P) = Theta(Pi_P)$ and $P_1 plus.o P_2 plus.o P_3 = cal(O) arrow.l.r.double Pi_(P_1) inter Pi_(P_2) inter Pi_(P_3) != {0}$ generically.
- *Dual Horizon Curve $E_(a,b)^"hor"$ & Stickelberger Law:* The horizon cubic discriminant $Delta_"hor"(frak(A)_P) = -16(11 X_P^3 + 27 a X_P + 27 b)$ defines a distinct non-special elliptic curve $E_(a,b)^"hor"$ with $j(E_(a,b)^"hor") = 1728 (4 a^3)/(4 a^3 + 297 b^2) != j(E_(a,b))$ that stratifies curve points into $(1, 0, 3)$ internal 1D subalgebras with asymptotic Galois densities $(1/2, 1/3, 1/6)$.

#figure(
  image("figures/stickelberger_stratification.svg", width: 96%),
  caption: [Four-curve exhaustive Stickelberger / Chebotarev 1D-subalgebra census ($8,466$ non-identity points across $FF_523, FF_1009, FF_2003, FF_5003$); all 12 Kummer-orbit binomial $z$-scores lie inside $|z| <= 3$ `[pcc:unverified]`.]
)

= Controlled 3-Phase Pure Index Calculus Study and Cold Cost Ledger
We evaluate three strictly algebraic Pure-IC arms (`0` non-IC walks, $|cal(B)| = max(8, floor(n^(1/3)))$, $|cal(B)| / sqrt(n) in [0.240, 0.357] < 0.50$, target $Q$ strictly excluded from Phases 1–2, $100%$ factor-base logs $[ell_i]G = B_i$ verified before Phase-3 descent, `5` replicates/rung $times$ `2` master seeds = `90/90` exact $[x]G = Q$ solves, `0`-byte replay diff `[pcc:unverified]`):

#table(
  columns: (auto, auto, auto, auto, auto, auto),
  stroke: 0.4pt,
  inset: 3.8pt,
  [*Rung ($p, n, |cal(B)|$)*], [*$|cal(B)|/sqrt(n)$*], [*Arm 1 Walks (`FPM`)*], [*Arm 2 Walks (`FPM`)*], [*Arm 3 Walks (`FPM`)*], [*Primary / A/A Walk Cut*],
  [`p=523, n=503, |B|=8`], [`0.357`], [`43.0` (`122k`)], [`38.2` (`205k`)], [`10.8` (`118k`)], [`1.13x..1.07x` / `3.98x..3.75x`],
  [`p=2003, n=1933, |B|=12`], [`0.273`], [`174.6` (`1.21M`)], [`81.8` (`1.19M`)], [`18.4` (`0.77M`)], [`2.13x..1.89x` / `9.49x..5.83x`],
  [`p=5003, n=5011, |B|=17`], [`0.240`], [`248.2` (`4.24M`)], [`142.0` (`4.54M`)], [`33.4` (`5.32M`)], [`1.75x..2.49x` / `7.43x..10.53x`],
)

#figure(
  image("figures/pure_ic_tradeoff.svg", width: 96%),
  caption: [3-Phase Pure-IC scaling across primary and A/A master seeds: group-walk sample complexity (left) vs fully charged cold $FF_p$ multiplications including quotient-ring polynomial arithmetic in $cal(R)_cal(B)$ (right) `[pcc:unverified]`.]
)

= Verdict and Limits
Anassociative Killing Geometry provides an axiomatically rigid non-associative dictionary for ordinary elliptic curves ($j != 0, 1728$), linking magma cohomology in $"Gr"(4, W_7)$, Clifford spin-spheres in $frak("sl")_2(K)$, and the dual horizon curve $E_(a,b)^"hor"$. Inside Pure Index Calculus, cyclic-horizon large primes with Paterson–Stockmeyer evaluation + 2-core reduction (`Arm 2`) reduce candidate group walks by `1.75x..2.49x` at $p = 5003$, and arity-3 chiral cascade (`Arm 3`) reduces candidate walks by `7.43x..10.53x` on $|cal(B)| = floor(n^(1/3))$ alone, while the cold $FF_p$-multiplication ledger (`4.24M` vs `4.54M` vs `5.32M` at $p = 5003$) exposes the exact algebraic elimination cost of degree-$|cal(B)|$ quotient-ring evaluations (`[pcc:unverified]`; no sub-$sqrt(n)$ claim).
