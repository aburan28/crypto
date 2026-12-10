# Round-3 Pure Index Calculus Frontier for Genus 2 (`g = 2`, General Ordinary Non-Special Curves)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, empty `[dependencies]`) advancing Round-3 Pure Index Calculus (`HECDLP`) on general ordinary asymmetric non-special genus-2 Jacobians $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ (`y^2 = f_5(x)`), benchmarked strictly IC-vs-IC against frozen Round-2 Pure-IC champions (`crypto#7416`). [pcc:unverified]

## Scope and Policy Compliance

- **General Ordinary Non-Special Curves Only**: `src/invariants.rs` rejects singular, $j \in \{0, 1728\}$, supersingular, and anomalous elliptic curves, and enforces on every genus-2 quintic $C_2 : y^2 = f_5(x)$ non-singularity ($\operatorname{disc}(f_5) \not\equiv 0$), exclusion of isotrivial cyclic ($x^5 + a$ and affine shifts), dihedral ($x^5 + a x$), and bielliptic ($c_4 = c_2 = c_0 = 0$) families, full rank-2 Cartier-Manin / Hasse-Witt ordinariness ($\det H_{\text{HW}} \not\equiv 0 \pmod p$), non-anomalous subgroup order ($\#J \ne p^2$, $r \ne p$), and MOV embedding degree $k > 12$. [pcc:unverified]
- **Pure Index Calculus Only**: Zero BSGS, Pollard $\rho$, kangaroo, distinguished-point walks, MITM, or Pohlig-Hellman subroutines exist anywhere in `src/`. Every solver arm uses an explicit sub-$\sqrt{r}$ algebraic factor base ($|\mathcal{B}| < 0.5\sqrt{r}$), algebraic polynomial/Padé/Riemann-Roch decomposition, and sparse linear algebra. [pcc:unverified]
- **Honest Cold Operation Counting**: `FPM = fmul + fsqr + 10 * finv` charges every $\mathbb{F}_p$ operation and every auxiliary-prime NTT butterfly, twiddle, pointwise multiplication, and Garner CRT multiplication 1-for-1 (`1 mul = 1 fmul`). [pcc:unverified]

## Crate Architecture

- `src/field.rs`: Counted $\mathbb{F}_p$ arithmetic, Montgomery batch inversion, quadratic character / Tonelli-Shanks tables, deterministic `SplitMix64` PRNG, Miller-Rabin, and 512-bit unsigned `U512` CRT + alternating-sign Euclidean rational reconstruction.
- `src/invariants.rs`: Elliptic and genus-2 curve-exclusion guards, $2 \times 2$ Cartier-Manin / Hasse-Witt rank-2 verifier, and Taylor-expanded exact `#C_2(F_{p^2})` Jacobian order counter.
- `src/curve.rs`: Degree-$\le 2$ Mumford divisor representation, generic Cantor composition, explicit affine Harley chord-and-tangent addition/doubling, and $W$-lane batched Jacobian stepping.
- `src/ntt_rem_tree.rs` (**Lead R3-L1**): Zero-dependency 2-prime NTT ($P_1 = 998244353$, $P_2 = 1004535809$) + Garner CRT, Harvey cyclic middle-product Newton reciprocal $\operatorname{rev}(B)^{-1} \bmod x^k$, cyclic Bernstein-Harvey remainder $(A - Q B) \bmod (x^{N_{\text{cyc}}} - 1)$, and 3-way `100%` parity crossover harness against `Frozen-R2-Schoolbook-RemTree` and `Frozen-R2-Frobenius-CZ`. [pcc:unverified]
- `src/even_gray_sieve.rs` (**Lead R3-L2**): Rational non-Weierstrass anchor transformation to split-even $C_{\text{even}} : Y^2 = F_6(X)$, `0 fmul / 1 fadd` Gray-code window stepper, lazy per-anchor `2 fmul`/point slope bucket sieve, zero-sqrt linear Vieta `0LP`/`1LP` extraction, and batched degree-2 Padé norm splitting with sparse regulator column $D_\infty$.
- `src/l3dinf_sieve.rs` (**Lead R3-L3**): Riemann-Roch $\mathcal{L}(3 D_\infty) = H^0(C_2, 6[\infty])$ batched zero-walk target elimination (including 1D quadratic-cofactor sections $H^0(C_2, 6[\infty] - D_{\text{target}} - P_a - P_b)$) and two-hit projective `Quad-1LP` collision sieve.
- `src/linalg.rs` (**Lead R3-L4**): `BTreeMap`-backed deterministic `FactorBase`, edge-tagged BFS `SpanningTree`, bounded-degree `D_cap` 2-core contraction with full pivot back-substitution, 4-lane `BlockWiedemann4` with Beckermann-Labahn `[0^4, 1^4]`-shifted Matrix Berlekamp-Massey ($O(1)$ lag-invariant $P$-top tracking + cached Krylov reconstruction), and 14-prime `U512` CRT Order-Free (`r = None`) kernel builder.
- `src/solver.rs` & `src/bin/r3_g2_campaign.rs`: All 8 single-target Pure-IC arms, Known-Order and Order-Free Multi-Target (`K in {1, 4, 16}`) algebraic descent, and deterministic timestamp-free `--out` JSON receipt emitter.

## Prior Art and KB Receipts

- KB `catalog.sqlite`:
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincaré-factor embedding floor and ordinary Jacobian irreducibility).
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree structure of polynomial point-decomposition ideals).
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem small-genus hyperelliptic factor-base and double-large-prime smoothing regimes).
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus structure and general non-special baseline regimes).
  - `source:3e0e246fd084f8419d409c84ac303f01` (genus-2 curve invariants and non-bielliptic ordinary criteria).
- Repository baselines and notes:
  - Round-1 genus-2 campaign: `research/hecdlp_point_splitting_g2_20261204/` (`crypto#6923`).
  - Round-2 pure-IC genus-2 campaign: `research/hecdlp_pure_ic_r2_g2_20261208/` (`crypto#7416`, swarm Round-2 series `crypto#7436..7443`).
  - Internal theory notes: `docs/notes/hyperelliptic-ic-20261122/README.md` (low-fill 2LP kernel basis) and `docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 2: $\mathcal{M}_2 = \mathcal{H}_2$ dimension equality).

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g2 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path /Volumes/SSD990/hecdlp-g2/research/hecdlp_pure_ic_r3_g2_20261209/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g2 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path /Volumes/SSD990/hecdlp-g2/research/hecdlp_pure_ic_r3_g2_20261209/Cargo.toml \
  --bin r3_g2_campaign --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out /Volumes/SSD990/hecdlp-g2/research/hecdlp_pure_ic_r3_g2_20261209/receipts/r3_genus2_campaign.json
```
