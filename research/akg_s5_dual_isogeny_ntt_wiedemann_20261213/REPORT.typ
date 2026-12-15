#set page(paper: "a4", margin: 1.65cm)
#set text(size: 9.2pt)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 13.4pt, weight: "bold")[Stage-V Anassociative Killing Geometry: Enveloping Simplicity, Dual Barycentric Magma Isogenies, 2-Prime NTT Remainder Trees, and 22-Bit Sparse Wiedemann Pure Index Calculus] \
  #v(2pt)
  #text(size: 8.5pt)[`research/akg_s5_dual_isogeny_ntt_wiedemann_20261213` · follow-up to PR #8097 & PR #8099 · 9 Lean 4 theorems (`0 sorry`) · Rust (`0` deps, `7/7` tests) · `[pcc:unverified]` · no speed or sub-$sqrt(n)$ claim]
]

= Global Enveloping Simplicity, Dual Magma Isogenies, and 2-Prime NTT Crossover
PR #8097 and PR #8099 constructed *Anassociative Killing Geometry* for strictly ordinary non-special elliptic curves $E_(a,b) : y^2 = x^3 + a x + b$ ($Delta != 0$, $j != 0, 1728$), leaving three structural and algorithmic bottlenecks open at 18-bit scale: (i) whether every point algebra $(frak(A)_P, star_P)$ is globally simple with full multiplication enveloping algebra $"Env"(frak(A)_P) = frak("gl")_2(K)$ and scalar centroid $Gamma(frak(A)_P) = K dot I_2$ even on the singular $X = 0$ fiber ($Y^2 = b != 0$), and whether composing a Barycentric Magma Isogeny $phi_(G_ell)$ with its dual $hat(phi)_(hat(G)_ell)$ recovers $[ell]$ purely from non-associative tensor superpositions; (ii) replacing Stage-IV's schoolbook subproduct remainder tree by a 64-bit 2-prime NTT + Hensel/Newton reciprocal remainder tree; and (iii) replacing $O(|cal(B)|^3)$ Gaussian elimination and full-$|cal(B)|$ arity-3 cones by $O(|cal(B)|^2)$ Sparse Scalar Wiedemann and width-$K_* = min(6, ceil(sqrt(|cal(B)|)/2))$ truncated cones up to 22-bit prime order.

We prove 9 kernel-checked Lean 4 theorems (`lean/EnvelopingSimplicityDualIsogeny.lean`, `proof-gate.sh` PASS):
1. *Enveloping Simplicity & Centroid Rigidity:* For $X != 0$, ${L_2(e_0), R_2(e_0), L_2(v_chi), R_2(v_chi)}$ linearly span $frak("gl")_2(K)$ with $4 times 4$ determinant $-16 X^2$; at $X = 0$, the quadratic product $(L_2(e_0)+R_2(e_0))(L_2(e_0)-R_2(e_0)) = 8 Y E_(11)$ ($Y^2 = b != 0$) completes $frak("gl")_2(K)$, forcing $Gamma(frak(A)_P) = K dot I_2$ for all $P != cal(O)$ (`1,043/1,043` verified on $E_(1009)^((1,18))$).
2. *Intrinsic Doubling & Dual Magma Isogeny Composition:* Tangent doubling $frak(D)_2(frak(A)_P) = frak(A)_([2]P)$ holds intrinsically via $(4 cal(K)_a, 2 S_P)$, and composing two affine Barycentric Magma Superpositions $hat(phi)_(hat(G)_3) circle.small phi_(G_3)$ yields weight-6 homogeneous moduli $(3^4 a, 3^6 b)$ and invariants $(3^2 X_([3]P), 3^3 Y_([3]P))$ (`4,140/4,140` algebras across all `4` rational order-3 subgroups of $E_(1009)^((1,18))$, $j = 117$).
3. *2-Prime NTT + Cyclic Newton-Reciprocal Remainder Tree:* Using $P_1 = 998244353$, $P_2 = 1004535809$ (`P_1 P_2 approx 10^18`), monic power-of-two tail convolutions, length-$2 L$ cyclic Hensel/Newton reciprocals ($1 - f g_1 = (1 - f g_0)^2$), and cyclic $FF_p [Z]/(Z^N - 1)$ remainder recovery achieves `4,032/4,032` 3-way parity (`0` mismatches) and crosses below *both* `Schoolbook-RemTree` (`1,289.5 -> 933.2 FPM/leaf`, `1.38x`) and `Monic-Horner` (`1,024.0 -> 933.2 FPM/leaf`, `1.10x`) at $|cal(B)| = 1024$ (`1 mul = 1 fmul`) `[pcc:unverified]`.

#figure(
  image("figures/ntt2_crossover_and_dual_isogeny.svg", width: 96%),
  caption: [Left: Charged multiplications per query leaf (`4,032/4,032` 3-way parity over $FF_(4194319)$), showing `NTT2Prime-NewtonRecip-RemTree` crossing below both `Schoolbook-RemTree` (`1.38x`) and `Monic-Horner` (`1.10x`) at $|cal(B)| = 1024$. Right: `1,043/1,043` $"Env"(frak(A)_P) = frak("gl")_2$ and `4,140/4,140` dual Barycentric Magma Isogeny $[3]$ verifications `[pcc:unverified]`.]
)

= Six-Rung Pure-IC Ladder Up to 22-Bit Prime Order (`108/108` Cold Instances)
Evaluated via `native/akg-s5-ntt-wiedemann` (`0` non-IC subroutines, $|cal(B)| = floor(n^(1/3)) in {17..161}$, $|cal(B)|/sqrt(n) in [0.0786, 0.2402] < 0.50$, Cayley–Hamilton full-rank Scalar Wiedemann over $ZZ\/n ZZ$, target $Q$ isolated from Phases 1–2, $100%$ $[ell_i]G = B_i$ checked before Phase 3, `0`-byte JSON replay diff `[pcc:unverified]`):

#table(
  columns: (auto, auto, auto, auto, auto, auto),
  stroke: 0.4pt,
  inset: 3.2pt,
  [*Rung ($p, n, |cal(B)|$)*], [*$|cal(B)|/sqrt(n)$*], [*S4-Frozen Walks (`LA Muls`)*], [*S5-Wiedemann Walks (`LA Muls`)*], [*S5-TruncCone Walks (`LA Muls`)*], [*22b LA / Walk Cut*],
  [`p=5003, n=5011, |B|=17`], [`0.2402`], [`295.0..319.0` (`4.37k..3.94k`)], [`304.7..305.3` (`3.38k..3.31k`)], [`71.3..58.0` (`4.12k..5.66k`)], [`1.19x..1.29x` / `4.14x..5.50x`],
  [`p=16411, n=16339, |B|=25`], [`0.1956`], [`446.3..758.0` (`7.38k..12.8k`)], [`743.3..844.0` (`6.57k..13.0k`)], [`123.0..145.7` (`7.25k..7.96k`)], [`0.98x..1.12x` / `3.63x..5.20x`],
  [`p=65539, n=65423, |B|=40`], [`0.1564`], [`1555..1601` (`23.4k..31.8k`)], [`1413..1176` (`38.6k..38.6k`)], [`189.3..234.3` (`18.8k..42.2k`)], [`0.61x..0.82x` / `6.83x..8.21x`],
  [`p=262147, n=262111, |B|=63`], [`0.1231`], [`6999..4469` (`120k..89.8k`)], [`5872..4397` (`52.3k..137k`)], [`576.7..582.3` (`46.4k..46.9k`)], [`0.66x..2.28x` / `7.67x..12.14x`],
  [`p=1048583, n=1048799, |B|=101`], [`0.0986`], [`12642..13193` (`246k..255k`)], [`11564..14814` (`633k..140k`)], [`1110..1245` (`130k..325k`)], [`0.39x..1.83x` / `10.59x..11.39x`],
  [`p=4194319, n=4194599, |B|=161`], [`0.0786`], [`35637..37358` (`794k..917k`)], [`34675..31885` (`354k..327k`)], [`3594..3632` (`382k..395k`)], [`2.25x..2.80x` / `9.92x..10.29x`],
)

#figure(
  image("figures/high_field_22b_wiedemann_ic.svg", width: 96%),
  caption: [Six-rung Pure-IC scaling up to 22-bit prime order (`108/108` solves, primary solid / A/A dashed): at $p = 4194319$ ($|cal(B)| = 161$), `S5-TruncCone` cuts candidate group walks by `9.92x..10.29x` while Sparse Scalar Wiedemann cuts Phase-2 $ZZ\/n ZZ$-multiplications by `2.25x..2.80x` (`2.08x..2.32x` on `S5-TruncCone`) `[pcc:unverified]`.]
)
