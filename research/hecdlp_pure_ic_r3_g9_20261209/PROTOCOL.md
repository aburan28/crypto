# Protocol: Round-3 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

## 1. Objective & Scope

This protocol governs the Round-3 pure-Rust Index Calculus (IC) frontier study at genus $g = 9$ under `/Volumes/SSD990/hecdlp-g9/research/hecdlp_pure_ic_r3_g9_20261209/` (branch `codex/hecdlp-pure-ic-r3-g9-20261209`, tracking draft `isogeny-labs/crypto#7593`), extending Round-1 (`crypto#7208..#7314`, `workspace#472`) and Round-2 (`crypto#7436..#7443`, `workspace#481`) strictly against frozen Round-2 Pure-IC baselines.

### Hard Policy Invariants (Programmatically Enforced)
1. **Pure Index Calculus Only**: Zero generic group-collision, birthday, baby-step/giant-step, kangaroo, or subgroup-decomposition routines anywhere in `src/` (enforced by static regex audit returning `0` hits).
2. **Strictly Ordinary Asymmetric Non-Special Curves**: Every genus-9 curve $C_9/\mathbb{F}_p$ must satisfy:
   - Full Cartier–Manin Hasse–Witt matrix rank $\mathrm{rk}(\mathrm{CM}) = 9$ (strictly ordinary);
   - Non-special / asymmetric monic equation with no nontrivial small-order automorphisms; for the $\Phi_9$ plane-octic family, base cubic $j(E) \not\equiv 0, 1728 \pmod p$ and $\Delta \not\equiv 0 \pmod p$;
   - Prime subgroup order $r \mid \#\mathrm{Jac}(C_9)(\mathbb{F}_p)$ non-anomalous ($r \neq p$), high embedding degree ($k > 12$), and strict sub-square-root factor base bound $4 |\mathcal{B}|^2 < r$.
3. **Zero-Secret Coordinate-Only API**: Every DLP solver takes only divisor coordinates `(D_1, D_2)` (or `(D_1, [Q_1, ..., Q_K])`), optional subgroup order `r_opt` (or `None` for Order-Free runs), and a deterministic seed, and verifies `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_p)`.
4. **Honest Accounting**: Every field multiplication, squaring, inversion, NTT butterfly, twiddle multiply, CRT recombination, Newton power-series reciprocal step, and modular reduction over $\mathbb{F}_p$ and $\mathbb{F}_r$ is charged via `FPM = fmul + fsqr + 10 * finv` (`1` integer mul = `1 fmul`).

## 2. Prior Art & Knowledge-Base Provenance

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Diem / Enge–Gaudry factor-base and double-large-prime index calculus complexity on higher-genus curves.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic curve index calculus structure and factor-base splitting regimes.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree analysis and polynomial-system / sieve relation costs.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare embedding floor and non-hyperelliptic Brill–Noether geometry.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at $g = 5$), `workspace:docs/notes/higher-genus-20261121/README.md` (no genus-9 runs), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5: $\Phi_9: J(C_9) \to J(D'_9)$ lands on a 12-nodal plane octic of exact Brill–Noether degree $d(9) = \lceil 18/3 \rceil + 2 = 8$).
- Prior genus-9 campaigns: Round-1 (`crypto#7208..#7314`, `workspace#472`) and Round-2 (`crypto#7436..#7443`, `workspace#481`).

## 3. Experimental Arms & Pre-Registered Ladder

### Part A — R3-L1: Zero-Dependency Multi-Prime NTT + Newton-Reciprocal Remainder Tree
- Primes: $p \in \{101, 257, 521, 1009\}$ ($|\mathcal{B}| \in \{48, 116, 248, 532\}$), batch sizes $M \in \{16, 64, 256, 512\}$, `512` candidates per cell (`16` cells total).
- Arms: `NttRemainderTreeOracle` (1-prime `998_244_353` fast path when $\min(\ell_a,\ell_b)(p-1)^2 < P_1$, 2-prime CRT with `1_004_535_809`, 3-prime Garner CRT with `469_762_049`, hybrid cutoff `64`, quadratic-convergence Newton power-series reciprocal division) vs `SchoolbookRemainderTree` (exact Round-2 reference) vs `Frozen-R2-Frobenius-Quad2LP` and `Frozen-R2-Frobenius-B2`.
- Gate: `512/512` (`100%`) bit-exact smoothness/hit parity against `SchoolbookRemainderTree` and `Frozen-R2-Frobenius-B2` in every cell, reporting honest `FPM/cand` and `setup_fpm`.

### Part B — R3-L2 & R3-L4: General Ordinary Asymmetric IC-vs-IC Ladder
- Curves: Ordinary Cartier–Manin rank-9 monic degree-19 hyperelliptic curves $C_9/\mathbb{F}_p$ at $p \in \{19, 23, 29, 37, 47\}$ (`5` deterministic seeds per rung = `125` live solves across `5` arms).
- Arms (all solving identical coordinate-only `(D_1, D_2)` instances):
  1. `Frozen-R2-OddPencilSieve-IC` (Round-2 overall FPM leader);
  2. `Frozen-R2-SplitEvenPade-IC` (Round-2 split-even Padé baseline);
  3. `Frozen-R2-ScalarWiedemann-Dcap4-IC` (Round-2 `D_cap = 4` + Scalar Wiedemann `b = 1` baseline);
  4. `R3-L2-Fused-EvenPade-GraySieve-IC` (quadratic-form precomputed norm polynomials + binary-reflected Gray-code inner loop with `0 fmul`/step, $\le 1$ `fadd`/FB point, residual degree $\le 9$, plus `D_cap = 4`);
  5. `R3-L4-BlockWiedemann-b4-Dcap4-IC` (pure-Rust Block Wiedemann $b = 4$ with exact Beckermann–Labahn right $\sigma$-basis over $\mathbb{F}_r^{4 \times 4}[x]$ on the exact same `D_cap = 4` contracted system as Arm 3).

### Part C — R3-L3: Node-Anchored $\Phi_9$ Plane-Octic ($d(9) = 8$) & Khuri–Makdisi $J(D'_9)$
- Rung sweep: $p \in \{59, 101, 151, 251, 401\}$ on smooth $\Phi_9$ octics ($j(E) \not\equiv 0, 1728$, $\mathrm{rk}(\mathrm{CM}) = 9$, `16/16` dual `[2]` checks, `100%` held-out vanishing, `100%` tetragonal fibers).
- Compares Round-3 Node-Anchored lines through $\mathbb{F}_p$-rational nodes (residual degree $8 - 2 - 1 = 5$) against Frozen Round-2 Secant lines through two smooth FB points (residual degree $8 - 2 = 6$) on both complete `(1^6)` splits and `B=2` smooth line sections.
- Direct $J(D'_9)$ arithmetic verification: Pure-Rust `KhuriMakdisiJac9` over $\mathbb{F}_{199}$ ($j = 187$, $\mathrm{rk}(\mathrm{CM}) = 9$, $D_0 = 2K$ of degree $d_0 = 32$, $\dim(V_1, V_2, V_3) = (24, 56, 88)$ on `140 > 128` smooth points via Max Noether's theorem) verifying all 6 group axioms (`identity`, `inverse`, `commutativity`, `associativity`, `scalar_mul [5]A == [3]A + [2]A`, and `tetragonal_fiber_equivalence`).
- Coordinate-only coupled `(D'_9, C_9)` DLP: `5` independent seeds on the Kedlaya-certified $p = 59$ $\Phi_9$ curve ($j = 44$, $r = 5,132,839$), verifying `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_{59})` with zero secret scalar access inside the solver.

### Part D — R3-L4: Order-Free (`r_opt = None`) Full-Kernel Multi-Target Algebraic Descent
- Primes $p \in \{19, 23\}$ ($r \in \{15,439, 4,173,223\}$), target counts $K \in \{1, 4, 16\}$ (`42` total independent coordinate-only targets).
- Cold phase runs with `r_opt = None`: recovers exact subgroup order $r$ via Multi-Prime CRT Sparse Wiedemann determinant GCD, then extracts the full FB+LP discrete-log database via Block Wiedemann ($b = 4$) and descends each independent target $Q_k$ algebraically.

### Part E — Controls & Reproducibility Gates
- Independent-seed same-curve paired A/A control at $p = 23$ (`R3-L2`, seeds `1..5` vs `101..105`).
- Deterministic replay gate (`--out` JSON diff == `0` bytes across repeated runs).
- `3/3` negative controls (`InvalidDivisor`, `InvalidOrder`, `NotInPrimeSubgroup`) and `5/5` policy rejections ($j=0$, $j=1728$, isotrivial, low embedding degree, oversized factor base).
- Compiler/lint gates: `rustfmt --edition 2021 --check`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release`, static zero-non-IC regex grep, and `pcc.py lint-prose` (`0` findings).
