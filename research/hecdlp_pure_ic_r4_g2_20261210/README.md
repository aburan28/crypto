# Round-4 Pure Index Calculus HECDLP for Genus 2 (`hecdlp_pure_ic_r4_g2_20261210`)

Standalone 100% pure zero-dependency Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) research crate advancing Pure Index Calculus (`IC`) on general ordinary asymmetric non-special genus-2 Jacobians $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ ($y^2 = f_5(x)$, $j \ne 0, 1728$, $\operatorname{Aut}(C_2) = \{\pm 1\}$, Cartier-Manin rank $2$, non-anomalous, MOV $k > 12$, strict sub-square-root factor base $|\mathcal{B}| / \sqrt{r} < 0.50$) across a 7-rung prime ladder $p \in \{251, 521, 1031, 2081, 4099, 8209, 16411\}$ up to $28$-bit prime subgroup order $r$.

## Crate Layout

- `src/field.rs` — Exact `OpCount` (`FPM = fmul + fsqr + 10 * finv`), zero-`fmul` binary Euclidean integer Jacobi symbol `jacobi_symbol_u64`, Montgomery `batch_inv`, quadratic residue tables, `U1024` 1024-bit integer arithmetic, and dynamic-prime `U1024` CRT Euclidean rational reconstruction.
- `src/invariants.rs` — Programmatic non-special elliptic ($j \ne 0, 1728$) and genus-2 curve guards, 2-prime NTT Cartier-Manin $2 \times 2$ Hasse-Witt rank certification, Weil real-root interval + multi-divisor Jacobian annihilation order certification, and MOV $k > 12$ subgroup validation.
- `src/curve.rs` — Mumford divisor arithmetic (`Cantor`, explicit affine `Harley` chord-and-tangent, `W`-lane Montgomery batch addition) and Lagrange prime-torsion subgroup certification.
- `src/pellet_ntt.rs` — **Lead `R4-L1`**: Division-free Samuelson-Berkowitz Sylvester discriminant (`0 finv`) + zero-`fmul` Pellet-Stickelberger discriminant-parity splitting oracle (`0` Frobenius powers on degree-2 Mumford/Padé polynomials), 2-bit windowed addition-chain $x^p \bmod u$, and scaled 2-prime/3-prime Garner CRT NTT + cyclic Bernstein-Harvey Newton-reciprocal remainder trees (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`).
- `src/tree_descent.rs` — **Lead `R4-L2`**: `LazyAnchorInvCache`, Pellet-prefiltered odd Gray `Quad-1LP` collision sieve, and 2-level deterministic algebraic $\mathcal{L}(3 D_\infty)$ / $\mathcal{L}(4 D_\infty)$ / `1LP` tree target descent (`0` random or sequential group-walk steps).
- `src/bigray_even_sieve.rs` — **Lead `R4-L3` (Part A)**: Split-even birational sextic model $Y^2 = Y_\infty(X)^2 + E_2(X)$ ($\deg E_2 \le 2$), 2D Bi-Gray stepper (`0 fmul` sign-cube evaluation flips + `0 fmul` second-order finite-difference Padé cubic norm updates on $M_t(X)$), `1LP`-collision-first priority harvesting, and division-free $M_t(X)$ Pellet `2LP` prefiltering.
- `src/linalg.rs` — **Lead `R4-L3` (Part B) & Lead `R4-L4`**: Exact reverse-backsubstituted Markowitz SGE (`weight <= 3`, `max_fill <= 4`, Pass-0 hair-forest back-substitution), CSR row-wise delayed-reduction $b = 8$ Block Wiedemann (`16x16` $[0^8, 1^8]$-shifted Beckermann-Labahn Matrix Berlekamp-Massey over $\mathbb{F}_r^{8 \times 8}[x]$ with $O(1)$ lag-invariant `p_top`, adaptive $b = 4$ fallback for $N_{\text{core}} < 64$), and Unimodular $\pm 1$ Markowitz SGE over $\mathbb{Z}$ + `U1024` CRT Order-Free (`r = None`) kernel certification.
- `src/solver.rs` — Coordinate-only single-target (`7` Pure-IC arms: `3` Frozen Round-3 baselines from `crypto#7586` + `4` Round-4 leads), multi-target ($K \in \{1, 4, 16, 32\}$, Known-Order and Order-Free `r = None`), and 5-way identical-matrix linear-algebra ablation harness.
- `src/bin/r4_g2_campaign.rs` — Deterministic, timestamp-free campaign runner (`--out <path>`) emitting `receipts/r4_genus2_campaign.json` with disjoint `solve_accounting`.

## Knowledge-Base & Prior-Round Citations

- KB receipts: `source:0550a958dcd2a68327a2ef3fb26ad575`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:3e0e246fd084f8419d409c84ac303f01`.
- Prior rounds: Round 1 (`isogeny-labs/crypto#6923`), Round 2 (`isogeny-labs/crypto#7416`), and Frozen Round-3 Pure-IC champions (`isogeny-labs/crypto#7586`).

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g2 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path research/hecdlp_pure_ic_r4_g2_20261210/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g2 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo clippy \
  --manifest-path research/hecdlp_pure_ic_r4_g2_20261210/Cargo.toml \
  --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g2 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path research/hecdlp_pure_ic_r4_g2_20261210/Cargo.toml \
  --release --bin r4_g2_campaign --jobs 2 \
  --config profile.release.debug=0 -- \
  --out research/hecdlp_pure_ic_r4_g2_20261210/receipts/r4_genus2_campaign.json
```
