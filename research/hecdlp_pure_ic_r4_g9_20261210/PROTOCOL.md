# Protocol: Round-4 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

## 1. Objective & Scope

This protocol governs the Round-4 pure-Rust Index Calculus (IC) frontier study at genus $g = 9$ under `/Volumes/SSD990/hecdlp-g9/research/hecdlp_pure_ic_r4_g9_20261210/` (branch `codex/hecdlp-pure-ic-r4-g9-20261210`), extending Round-1 (`crypto#7208..#7314`, `workspace#472`), Round-2 (`PR #7423`, `crypto#7436..#7443`, `workspace#481`), and Round-3 (`PR #7593`) strictly against frozen Round-2 and Round-3 Pure-IC baselines.

### Hard Policy Invariants (Programmatically Enforced)
1. **Pure Index Calculus Only**: Zero generic group-collision, birthday, walk-based, or subgroup-decomposition routines anywhere in `src/` (enforced by static regex audit returning `0` hits), and zero group random walks inside Round-4 relation-collection or target-descent stages (`0` walk steps).
2. **Strictly Ordinary Asymmetric Non-Special Curves**: Every genus-9 curve $C_9/\mathbb{F}_p$ and every non-hyperelliptic $\Phi_9$ plane-octic target $D'_9 \subset \mathbb{P}^2$ must satisfy:
   - Full Cartier–Manin Hasse–Witt matrix rank $\mathrm{rk}(\mathrm{CM}) = 9$ (strictly ordinary);
   - Non-special / asymmetric defining polynomial ($\ge 4$ interior nonzero coefficients across even and odd degrees so $\mathrm{Aut}(C_9) = \{\pm 1\}$); for the $\Phi_9$ plane-octic family, base cubic $j(E) \not\equiv 0, 1728 \pmod p$ and $\Delta(E) \not\equiv 0 \pmod p$;
   - Prime subgroup order $r \mid \#\mathrm{Jac}(C_9)(\mathbb{F}_p)$ non-anomalous ($\#\mathrm{Jac}(C_9)(\mathbb{F}_p) \neq p^9$, $r \neq p$), high embedding degree ($k > 12$), and strict sub-square-root factor base bound $|\mathcal{B}|/\sqrt{r} < 0.50$ ($4 |\mathcal{B}|^2 < r$).
3. **Zero-Secret Coordinate-Only API**: Every discrete-logarithm solver takes only divisor coordinates `(D_1, D_2)` on $\mathrm{Jac}(C_9)(\mathbb{F}_p)$ (or Khuri–Makdisi subspace coordinates `(W_D1, W_D2)` on $J(D'_9)(\mathbb{F}_p)$, or `(D_1, [Q_1, \dots, Q_K])` for multi-target Order-Free runs), optional subgroup order `r_opt` (or `None` for Order-Free runs), and a deterministic seed. Every recovered scalar is verified directly via `[d_hat] D_1 == D_2` on $\mathrm{Jac}(C_9)(\mathbb{F}_p)$ or `km.eq_class(&km.scalar_mul(&d_hat, &w_d1), &w_d2)` on $J(D'_9)(\mathbb{F}_p)$.
4. **Honest Cold-Charged Accounting & Disjoint Solve Ledger**: Every field multiplication, squaring, inversion, NTT butterfly, twiddle setup multiply, Garner CRT recombination, Newton power-series reciprocal step, and modular reduction over $\mathbb{F}_p$ and $\mathbb{F}_r$ is charged via `FPM = fmul + fsqr + 10 * finv` (`1` integer mul = `1 fmul`). Top-level `solve_accounting` in `receipts/r4_genus9_campaign.json` partitions every run into strictly disjoint buckets (`disjoint_known_order_solves`, `disjoint_order_free_solves`, `disjoint_control_solves`, and `non_dlp_benchmark_runs`) with zero overlapping target slices or double-counted replay seeds.

## 2. Prior Art & Knowledge-Base Provenance

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Diem / Enge–Gaudry factor-base and double-large-prime index calculus complexity on higher-genus curves.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic curve index calculus structure and factor-base splitting regimes.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree analysis and polynomial-system / sieve relation costs.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare embedding floor and non-hyperelliptic Brill–Noether geometry.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at $g = 5$), `workspace:docs/notes/higher-genus-20261121/README.md` (no genus-9 runs), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5: $\Phi_9: J(C_9) \to J(D'_9)$ lands on a 12-nodal plane octic of exact Brill–Noether degree $d(9) = \lceil 18/3 \rceil + 2 = 8$).
- Prior genus-9 campaigns: Round-1 (`crypto#7208..#7314`, `workspace#472`), Round-2 (`PR #7423`, `crypto#7436..#7443`, `workspace#481`), and Round-3 (`PR #7593`).

## 3. Experimental Arms & Pre-Registered Ladder

### Part A — R4-L1: Division-Free Pellet–Stickelberger & Scaled Multi-Prime NTT Remainder Tree (`src/pellet_ntt.rs`)
- Grid: $(p, |\mathcal{B}|) \in \{(1009, 512), (2053, 1024), (4099, 2048)\}$, batch sizes $M \in \{256, 512, 1024\}$, `1,024` degree-9 polynomial candidates per cell (`9` non-DLP benchmark cells, `9,216` audited candidates).
- Arms (5-way exact parity):
  1. `R4-L1-ScaledNttTree`: Cold-charged 2-/3-prime Garner CRT NTT (`998_244_353`, `1_004_535_809`, `469_762_049`) + quadratic Newton-reciprocal remainder tree (`1 mul = 1 fmul`);
  2. `KaratsubaRemainderTree`: Exact balanced product/remainder tree with Karatsuba polynomial multiplication;
  3. `SchoolbookRemainderTree`: Frozen Round-2/Round-3 $O(d^2)$ remainder-tree baseline;
  4. `R4-L1-Pellet-Stickelberger-B2` & `R4-L1-Pellet-Stickelberger-B1`: `100%` division-free (`0 finv`, `0 fp.pow`) subresultant pseudo-remainder discriminant (`odd_scale = u.lead()`, closed-form quartic discriminant) + zero-`fmul` binary integer Jacobi symbol (`deg 2..9`) + degree-4 Stickelberger zero-`compose_mod` theorem ($\left(\Delta(u_4)/p\right) = +1 \wedge \gcd(x^p - x, u_4) = 1 \iff u_4 = q_2^{(1)} q_2^{(2)}$) + fixed-$p$ addition-chain $x^p \bmod u$ + Brent–Kung $O(\sqrt{d})$ block-matrix modular polynomial composition;
  5. `Frozen-R3-Frobenius-B2` & `Frozen-R3-Frobenius-B1`: Frozen Round-3 Frobenius modular-composition oracles.
- Gate: `1,024/1,024` (`100%`) 5-way smoothness parity in every cell (`9,216/9,216` total).

### Part B — R4-L3 & R4-L4: General Ordinary Asymmetric IC-vs-IC Ladder (`src/bigray_sge.rs`, `src/block_wiedemann_b8.rs`, `src/solver.rs`)
- Curves: Strictly ordinary Cartier–Manin rank-9 asymmetric monic degree-19 hyperelliptic curves $C_9/\mathbb{F}_p$ across $p \in \{19, 23, 29, 37, 47\}$ (`5` disjoint deterministic seeds `1..=5` per rung $\times$ `6` Pure-IC arms = `150` disjoint coordinate-only solves).
- Arms:
  1. `Frozen-R3-OddPencilSieve-IC` (Round-3 low-$p$ / $p=47$ overall FPM reference);
  2. `Frozen-R3-Fused-EvenPade-GraySieve-IC` (Round-3 $p=37$ leader and Jacobian-op leader);
  3. `Frozen-R3-ScalarWiedemann-Dcap4-IC` (Round-3 `D_cap = 4` + Scalar Wiedemann `b = 1` baseline);
  4. `Frozen-R3-BlockWiedemann-b4-Dcap4-IC` (Round-3 `D_cap = 4` + Block Wiedemann `b = 4` baseline);
  5. `R4-L4-Delayed-BW8-Dcap4-IC` (Flat CSR + Transpose-CSR row-wise `U256` delayed-reduction `b = 8` Block Wiedemann with exact $16 \times 16$ Beckermann–Labahn right $\sigma$-basis over $\mathbb{F}_r^{8 \times 8}[x]$, adaptive `b = 4` when $N_{\mathrm{core}} < 64$, evaluated on the exact same `D_cap = 4` matrix as Arms 3 and 4);
  6. `R4-L3-BiGray-MarkowitzSGE-BW8-IC` (2D Bi-Gray Split-Even $Y^2 = F_{20}(X)$ Padé Sieve with `0 fmul` Gray axis + `0 fmul` orthogonal 2nd-order finite-difference norm axis + rational Weierstrass $(X_w, -Y_\infty(X_w))$ 2-torsion parity bucketing + lazy factored base/$t_2$ norms + strict $\deg \le 8$ parity-filtered collision bucketing + non-monic `0 finv` Pellet prefilter + Zero-Walk 2D Binary-Reflected Gray-Code Doubling-Lattice Coset Stepper + Unimodular $\pm 1$ Markowitz SGE + Delayed `b = 8` Block Wiedemann + Zero-Walk 2-Level Algebraic FB-Tree `1LP` Target Descent).

### Part C — R4-L2: $\Phi_9$ Adjoint Quintics/Quartics & Live Standalone `KhuriMakdisiJac9` $J(D'_9)$ DLP (`src/phi9_r4.rs`)
- Part C1 (Non-DLP benchmarks, `6` runs):
  - Multi-node adjoint linear-system & Pellet node-anchored `deg 5` line sweep across $p \in \{59, 101, 151, 251, 401\}$ ($j(E) \not\equiv 0, 1728$, $\mathrm{rk}(\mathrm{CM}) = 9$), constructing exact canonical adjoint quintics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(5))$ ($\dim = 9$) and multi-node adjoint quartics $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(4))$ ($\dim = 3$) through all 12 geometric nodes $\Sigma$ (including conjugate $\mathbb{F}_{p^d}$ node clusters), benchmarked against `Frozen-R3-NodeLine` and `Frozen-R2-SecantLine`;
  - Compact $D_0$ `KhuriMakdisiJac9` over $\mathbb{F}_{199}$ ($d_0 = 20 \ge 2g + 1 = 19$, shrinking Round-3's $d_0 = 32$, $\dim = (24, 56, 88)$ down to $\dim = (12, 32, 52)$) certifying all 6 group axioms.
- Part C2 (Standalone Non-Hyperelliptic $J(D'_9)(\mathbb{F}_{59})$ DLP, `5` disjoint solves, seeds `1..=5`):
  - Coordinate-only discrete-logarithm recovery directly on compact `KhuriMakdisiJac9` $J(D'_9)(\mathbb{F}_{59})$ ($d_0 = 19$, $\dim = (11, 30, 49)$, $j = 48$, $r = 729,108,493,991$ [40b], $|\mathcal{B}| = 79$, $|\mathcal{B}|/\sqrt{r} = 0.000093$) taking ONLY `(km, w_d1, w_d2, r, seed)` (zero $C_9$ curve coordinates, zero $C_9$ fallback, zero fake gauge rows, zero secret scalar, zero random walk), harvesting pure-$D'_9$ principal divisors from tetragonal fibers, node-anchored lines, $H + F_{\mathrm{tet}}$ (`dim 6, deg 12`), and canonical $W_1 = H^0(D'_9, K)$ (`dim 9, deg 16`) bucket sieving, and verifying `km.eq_class(&km.scalar_mul(&d_hat, &w_d1), &w_d2)`.
- Part C3 (Coupled `(D'_9, C_9)` Pullback Regression DLP, `3` disjoint solves, seeds `21..=23`):
  - Zero-walk coupled $\Phi_9^*$ pullback + Zero-Walk 2D Bi-Gray $C_9$ descent verifying `[d_hat] D_1 == D_2` on $\mathrm{Jac}(C_9)(\mathbb{F}_{59})$ ($r = 5,132,839$ [23b]).

### Part D — R4-L4: Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT Descent (`src/solver.rs`)
- Primes $p \in \{19, 23\}$ ($r \in \{15,439, 4,173,223\}$), strictly non-overlapping target slices across $K \in \{1, 4, 16, 32\}$ (`[0..1]`, `[1..5]`, `[5..21]`, `[21..53]` = `53` unique targets per prime, `106` disjoint Order-Free coordinate-only solves total).
- Cold phase runs with `r_opt = None` and 2-torsion-exact ($\mathbb{Z}$-lattice preserving) Zero-Walk 2D Bi-Gray collection, reduces via strictly unimodular ($\det U = \pm 1$) Markowitz SGE over $\mathbb{Z}$, recovers exact prime subgroup order $r$ via Multi-Prime CRT determinant GCD, solves the FB+LP discrete-log vector via Delayed `b = 8` Block Wiedemann + exact reverse SGE back-substitution, and descends every target via Zero-Walk Level-0/1/2 Algebraic FB-Tree `1LP` Descent.

### Part E — Controls & Reproducibility Gates
- Independent-seed same-curve paired A/A control on $p = 23$ (`R4-L3`, `5` disjoint pairs: seeds `101..=105` vs `201..=205` = `10` disjoint control solves).
- Deterministic replay gate (`1` unique control seed `307` on $p = 23$, executed twice without double-counting, plus full `--out` JSON bitwise `0`-byte diff verification).
- `3/3` negative controls (`InvalidDivisor`, `InvalidOrder`, `NotInPrimeSubgroup`) and `5/5` policy rejections ($j=0$, $j=1728$, isotrivial, low embedding degree, oversized factor base).
- Compiler, hygiene, and prose gates: `#![forbid(unsafe_code)]`, `rustfmt --edition 2021 --check`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release`, static zero-non-IC regex grep (`0` hits), `.gitignore` excluding `target/` and `Cargo.lock`, and `tools/pcc/pcc.py lint-prose` (`0` findings).
