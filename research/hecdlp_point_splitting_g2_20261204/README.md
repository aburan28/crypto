# Genus-2 Point Splitting and Hyperelliptic Curve Index Calculus (`g = 2`)

Standalone pure-Rust (`edition = "2021"`, zero external dependencies) investigation of divisor point splitting, explicit Harley batch-inversion walks, Nagao cubic-residual function-pencil sieving, implicit 2-core sparse Wiedemann, and $\zeta_5$ automorphism-equivariant factor-base folding on $\operatorname{Jac}(C_2)(\mathbb{F}_p)$. [pcc:unverified]

## Prior Art and Knowledge-Base Provenance
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare-factor embedding floor governing abelian-surface decompositions.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree function-pencil smoothness construction on hyperelliptic curves.
- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry and Diem degree-1 factor-base and double-large-prime index calculus frameworks.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus and rho equivalence classes under curve endomorphisms and automorphisms (Gaudry 2000; Duursma-Gaudry-Morain 1999).
- `source:3e0e246fd084f8419d409c84ac303f01`: Genus-2 elliptic differentials and moduli invariants.
- Internal references: `crypto:src/cryptanalysis/genus_ladder.rs`, `crypto:src/cryptanalysis/genus_ladder_sieve.rs`, `workspace:docs/notes/hyperelliptic-ic-20261122/README.md` (open item c: low-fill 2LP kernel basis), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 2: $\mathcal{M}_2 = \mathcal{H}_2$, genus-2 asymptotic exponent `1.0` matching Pollard $\rho$ exponent `1.0`, so constant factors and automorphisms determine crossover regimes). [pcc:unverified]

## Crate Layout
- `src/field.rs`: Counted $\mathbb{F}_p$ and $\mathbb{F}_r$ arithmetic (`FPM = fmul + fsqr + 10 * finv`), `1 finv + 3(W - 1) fmul` Montgomery batch inversion, quadratic character/sqrt tables, space-`O(1)` Tonelli-Shanks, Miller-Rabin, and deterministic `SplitMix64` PRNG.
- `src/curve.rs`: Smooth genus-2 curves $y^2 = f_5(x)$ and cyclic $y^2 = x^5 + a$, reduced Mumford divisors, generic Cantor composition/reduction, explicit affine Harley chord-and-tangent addition/doubling, $W = 32$ batched-inversion parallel walk steps, $\zeta_5$ action, and Weil $L$-polynomial order certification.
- `src/split.rs`: Baseline Pellet + Frobenius $x^p \bmod u$ + Cantor-Zassenhaus vs **Lead G2-L1** zero-Frobenius quadratic Vieta discriminant splitting (`VietaTable` and `VietaAlgebraic`).
- `src/sieve.rs`: **Lead G2-L3** Nagao cubic-residual function-pencil sieve $R_t(x) = (f_5 - (v + tu)^2)/u$ with batched factor-base inversion, algebraic Vieta `0LP`/`1LP`/`2LP` cofactor extraction, and two-row individual-logarithm bridging.
- `src/linalg.rs`: Standard BFS spanning-tree 2LP elimination vs **Lead G2-L4** unmaterialized 2-core gain-graph operator `[A_FB | B_LP]` sparse Wiedemann modulo $r$, plus $\zeta_5$ 5x orbit-folded factor bases.
- `src/rho.rs`: Coordinate-only distinguished-point Pollard $\rho$ (`Baseline-Rho-Neg2` and `Baseline-Rho-Auto10`) with Brent cycle guard.
- `src/solver.rs`, `src/lib.rs`, `src/main.rs`: Unified coordinate-only `solve(curve, d1, d2, r, seed)` API, 16 unit/end-to-end/control/replay tests, and multi-rung JSON campaign runner (`receipts/genus2_campaign.json`).

## Headline Numbers (`receipts/genus2_campaign.json`)
- **Lead G2-L1 (Vieta Discriminant Point Splitting)**: At $p = 2081$, point splitting drops from `98.46` FPM/candidate (`190.26` FPM/split) in `Baseline` (Pellet + $x^p \bmod u$ + CZ) to `2.55` FPM/candidate (`4.93` FPM/split, `38.6x` lower) with `VietaTable` and `23.31` FPM/candidate (`45.05` FPM/split, `4.22x` lower) with `O(1)`-memory `VietaAlgebraic`. [pcc:unverified]
- **Lead G2-L2 (Harley + `W = 32` Batch-Inversion Walk)**: At $p = 2081$, Jacobian addition drops from `121.97` FPM/add (Cantor) to `37.45` FPM/add (`Harley1`, `3.26x` lower) and `30.70` FPM/add (`HarleyBatch32`, `3.97x` lower), cutting Full-FB relation-collection cost from `612,208` to `78,830` FPM (`7.77x` reduction). [pcc:unverified]
- **Lead G2-L3 (Nagao Cubic-Residual Pencil Sieve)**: Eliminates group operations from factor-base relation harvesting; at $p = 2081$ on general quintics, `Lead-G2-L3-NagaoSieve-2LP-Tree` reaches median end-to-end `399,856` FPM (`36,204` rel FPM) vs `4,772,717` FPM for `Baseline-IC-Full` (`11.94x` lower), `878,576` FPM for `Baseline-IC-2LP-Tree` (`2.20x` lower), and `432,791` FPM for `Baseline-Rho-Neg2` (`1.08x` lower). [pcc:unverified]
- **Lead G2-L4 (Implicit 2-Core & $\zeta_5$ 5x-Folded FB)**: `Implicit2Core` (`[A_FB | B_LP]`) eliminates spanning-tree row-weight inflation on Nagao 2LP (`max_row_weight = 5` vs `31` at $p = 2081$), though at $g = 2$ uneliminated LP columns lengthen the Krylov sequence (`2,097,042` vs `399,856` FPM). On $y^2 = x^5 + a$, $\zeta_5$ 5x factor-base folding (`1026 -> 205` columns at $p = 2081$) lowers Full-FB end-to-end cost from `4,292,533` (`Baseline-IC-Full`) to `426,604` FPM (`10.06x` lower) and outperforms `Baseline-Rho-Auto10` across $p \in \{131, 251, 521, 1031\}$ before $O((p/5)^2)$ Wiedemann crosses above `Baseline-Rho-Auto10` (`324,043` FPM) at $p = 2081$. [pcc:unverified]

## Reproduction Commands
```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g2 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path research/hecdlp_point_splitting_g2_20261204/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g2 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path research/hecdlp_point_splitting_g2_20261204/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- research/hecdlp_point_splitting_g2_20261204/receipts/genus2_campaign.json
```
