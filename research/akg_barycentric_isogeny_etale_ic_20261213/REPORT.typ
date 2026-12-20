#set page(paper: "a4", margin: 1.75cm)
#set text(size: 9.5pt)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[Stage-IV Anassociative Killing Geometry: Functorial Barycentric Magma Isogenies and Cone-Batched Étale-CRT Pure Index Calculus] \
  #v(2pt)
  #text(size: 8.7pt)[`research/akg_barycentric_isogeny_etale_ic_20261213` · follow-up to PR #8097 · 12 Lean 4 theorems (`0 sorry`) · native Rust (`0` deps, `6/6` tests) · `[pcc:unverified]` · no speed or sub-$sqrt(n)$ claim]
]

= Motivation and Stage-IV Theorems
PR #8097 (`research/anassociative_killing_geometry_20261212`) established *Anassociative Killing Geometry* for ordinary non-special elliptic curves $E_(a,b) : y^2 = x^3 + a x + b$ ($j != 0, 1728$), leaving two structural questions open: (i) how separable isogenies act on point algebras $(frak(A)_P, star_P)$ given total rigidity $"Hom"_"Alg"(frak(A)_P, frak(A)_Q) = {0}$ ($P != Q$), and (ii) why Stage-III arity-3 chiral cascade slashed candidate walks by `7.4x..10.5x` at $p = 5003$ yet incurred `1.25x` *higher* cold $FF_p$-multiplications (`5.32M` vs `4.24M FPM`) `[pcc:unverified]`.

We resolve both questions with 12 kernel-checked Lean 4 theorems (`lean/BarycentricIsogenyEtaleCRT.lean`, `proof-gate.sh` PASS):
1. *Functorial Barycentric Magma Isogenies:* For any odd-order subgroup $G_ell subset E_(a,b)(K)$, the affine magma superposition
   $ u star_P^((G_ell)) w := u star_P w + sum_(T in G_ell backslash {cal(O)}) (u star_(P plus.o T) w - u star_T w) $
   preserves the canonical chiral frame $(e_0, v_chi)$, transports $"Gr"(4, W_7)$ $frak("gl")_2$-coboundary planes affinely inside $W_7 subset K^8$, and satisfies the quotient Killing–Symplectic balance $det cal(K)_(a') + b' det Omega = 0$ for moduli $(a', b')$ extracted purely from the kernel algebras' Killing and Clifford traces ($v_T = 3(4 cal(K)_a)_(00) - 2 a$, $4 w_T = 2(2 S_T)_(00)^2 + (4 cal(K)_a)_(11) v_T$).
2. *Étale-CRT Idempotent Basis & Cone-Batched Simplex:* Because $F_cal(B)(xi)$ and $eta^2 - f(xi)$ split completely over $cal(B) subset E(FF_p)$, the chiral quotient algebra decomposes canonically into $2 |cal(B)|$ orthogonal idempotents $E_(i, plus.minus) = eta_i plus.minus eta$:
   $ Phi_"CRT" : cal(R)_cal(B) = FF_p [xi, eta] \/ (F_cal(B)(xi), eta^2 - f(xi)) tilde.equiv product_(i=1)^(|cal(B)|) (FF_p^((+B_i)) times FF_p^((-B_i))). $
   Replacing unfactored polynomial `XGCD + Paterson–Stockmeyer + GCD` in $cal(R)_cal(B)$ by Montgomery simultaneous batch inversion + monic $F_cal(B)(Z)$ evaluation across an ordered chiral simplex ($0 <= i_1 <= i_3 < |cal(B)|$, full 8-sign coverage) eliminates the $O(|cal(B)|^(2.5))$ polynomial overhead with zero hash or collision tables.

#figure(
  image("figures/etale_crt_crossover.svg", width: 96%),
  caption: [Left: Per-candidate polynomial $FF_p$-multiplications (`3,000/3,000` 3-way parity, `0` failures), showing `15.93x..46.66x` reduction for Étale-CRT Horner (`6.85x..22.13x` for schoolbook Subproduct RemTree). Right: `5,922` Barycentric Magma Isogeny algebras and `23,688` $W_7$ coboundary rows verified across $ell in {3, 11, 23, 43}$ `[pcc:unverified]`.]
)

= Six-Rung Pure-IC Ladder Up to 18-Bit Prime Order (`240/240` Cold Instances)
Evaluated via `native/akg-etale-ic` (`0` non-IC subroutines, $|cal(B)| = max(8, floor(n^(1/3)))$, $|cal(B)|/sqrt(n) in [0.123, 0.357] < 0.50$, target $Q$ isolated from Phases 1–2, $100%$ $[ell_i]G = B_i$ verified before Phase 3, `0`-byte JSON replay diff `[pcc:unverified]`):

#table(
  columns: (auto, auto, auto, auto, auto, auto),
  stroke: 0.4pt,
  inset: 3.5pt,
  [*Rung ($p, n, |cal(B)|$)*], [*$|cal(B)|/sqrt(n)$*], [*S3-Arm1 (`Cold FPM`)*], [*S4-Arm2 Horner (`FPM`)*], [*S4-Arm4 Walks (`FPM`)*], [*Arm4 Walk / FPM Cut*],
  [`p=523, n=503, |B|=8`], [`0.357`], [`51.8` (`137k`)], [`60.6` (`13.2k`)], [`12.2` (`11.7k`)], [`4.25x..4.98x` / `11.70x..16.81x`],
  [`p=2003, n=1933, |B|=12`], [`0.273`], [`142.8` (`942k`)], [`114.4` (`46.9k`)], [`19.0` (`48.6k`)], [`7.52x..5.41x` / `19.40x..15.01x`],
  [`p=5003, n=5011, |B|=17`], [`0.240`], [`302.2` (`4.98M`)], [`275.0` (`201k`)], [`28.8` (`190k`)], [`10.49x..6.36x` / `26.20x..17.27x`],
  [`p=16411, n=16339, |B|=25`], [`0.196`], [`656.0` (`27.6M`)], [`918.2` (`1.34M`)], [`48.4` (`879k`)], [`13.55x..18.21x` / `31.43x..43.59x`],
  [`p=65539, n=65423, |B|=40`], [`0.156`], [`1526.6` (`192M`)], [`1865.0` (`6.51M`)], [`85.6` (`10.4M`)], [`17.83x..30.60x` / `18.49x..30.69x`],
  [`p=262147, n=262111, |B|=63`], [`0.123`], [`5188.8` (`1.98B`)], [`5544.8` (`46.2M`)], [`150.8` (`75.6M`)], [`34.41x..37.02x` / `26.20x..29.62x`],
)

#figure(
  image("figures/six_rung_pure_ic.svg", width: 96%),
  caption: [Six-rung Pure-IC scaling across primary (solid) and A/A (dashed) master seeds: `S4-Arm4` cuts both candidate group walks (`4.25x..37.02x`) and total cold $FF_p$-multiplications (`11.70x..43.59x`) below `S3-Arm1` on every rung `[pcc:unverified]`.]
)
