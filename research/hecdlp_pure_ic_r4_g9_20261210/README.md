# Round-4 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

Standalone, zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) implementation and reproducible benchmark suite for Round-4 Pure Index Calculus HECDLP on strictly ordinary asymmetric non-special genus-9 curves and non-hyperelliptic $\Phi_9$ plane-octic Jacobians (`codex/hecdlp-pure-ic-r4-g9-20261210`).

## Provenance & Prior Art

- KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem/Enge–Gaudry factor bases), `source:7941c3f458dce0001ddcd14423fa8e84` (HEC IC structure), `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree), and `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor).
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at $g = 5$), `workspace:docs/notes/higher-genus-20261121/README.md` (no genus-9 runs), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5: $\Phi_9: J(C_9) \to J(D'_9)$ lands on a 12-nodal plane octic of exact Brill–Noether degree $d(9) = 8$).
- Prior genus-9 campaigns: Round-1 (`crypto#7208..#7314`, `workspace#472`), Round-2 (`PR #7423`, `crypto#7436..#7443`, `workspace#481`), and Round-3 (`PR #7593`).

## Crate Layout

| File | Responsibility |
| --- | --- |
| `Cargo.toml`, `.gitignore` | Zero-dependency standalone crate (`edition = "2021"`, `[[bin]] r4_g9_campaign`, excludes `target/` and `Cargo.lock`) |
| `src/u256.rs`, `src/field.rs`, `src/poly.rs` | Exact 256-bit arithmetic, $\mathbb{F}_p$ arithmetic with `OpCounter` (`FPM = fmul + fsqr + 10 * finv`), univariate polynomials |
| `src/jacobian.rs`, `src/order.rs` | Genus-9 Cantor arithmetic, Cartier–Manin rank-9 & ordinary non-special policy validation, Kedlaya/CRT order tools |
| `src/splitting.rs`, `src/ntt.rs`, `src/even_pade.rs` | Frozen Round-2 & Round-3 Frobenius, multi-prime NTT, and split-even Gray-code Padé baselines |
| `src/pellet_ntt.rs` | **R4-L1**: `100%` division-free (`0 finv`, `0 fp.pow`) subresultant Pellet–Stickelberger prefilter (`deg 2..9`), degree-4 zero-`compose_mod` theorem, fixed-$p$ addition-chain $x^p \bmod u$, Brent–Kung $O(\sqrt{d})$ modular composition, scaled 2-/3-prime Garner CRT NTT + Newton-reciprocal remainder tree vs Karatsuba & Schoolbook |
| `src/phi9_octic.rs`, `src/phi9_r4.rs` | **R4-L2**: Multi-node adjoint quintic $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(5))$ ($\dim = 9$) & adjoint quartic $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(4))$ ($\dim = 3$) engine, Pellet node-anchored `deg 5` lines, compact `KhuriMakdisiJac9` ($d_0 = 20$ on $\mathbb{F}_{199}$ and $d_0 = 19$ on $\mathbb{F}_{59}$), and live standalone coordinate-only discrete-logarithm recovery directly on non-hyperelliptic $J(D'_9)(\mathbb{F}_{59})$ |
| `src/bigray_sge.rs` | **R4-L3**: 2D Bi-Gray Split-Even $Y^2 = F_{20}(X)$ Padé Sieve (`0 fmul` Gray axis + `0 fmul` 2nd-order finite-difference norm axis + rational Weierstrass 2-torsion parity bucketing + lazy factored norms + strict $\deg \le 8$ collision bucketing + non-monic `0 finv` Pellet prefilter) + Zero-Walk 2D Gray-Code Doubling-Lattice Coset Stepper + Unimodular $\pm 1$ Markowitz SGE (`markowitz_sge_reduce`) |
| `src/wiedemann.rs`, `src/block_wiedemann.rs`, `src/block_wiedemann_b8.rs` | Frozen Round-2/3 Wiedemann (`b = 1`, `b = 4`) and **R4-L4** Flat CSR + Transpose-CSR row-wise `U256` delayed-reduction `b = 8` Block Wiedemann ($16 \times 16$ Beckermann–Labahn right $\sigma$-basis over $\mathbb{F}_r^{8 \times 8}[x]$, adaptive `b = 4` when $N_{\mathrm{core}} < 64$) |
| `src/solver.rs` | Coordinate-only Pure-IC HECDLP arms (`Frozen-R3-*`, `R4-L3`, `R4-L4`), Zero-Walk Level-0/1/2 Algebraic FB-Tree `1LP` Target Descent, and Order-Free (`r_opt = None`) Unimodular-SGE Multi-Target (`K in {1, 4, 16, 32}`) CRT Descent |
| `src/lib.rs` | `#![forbid(unsafe_code)]`, module exports, and `17` deterministic release unit/integration tests |
| `src/bin/r4_g9_campaign.rs` | Deterministic campaign runner emitting `receipts/r4_genus9_campaign.json` via `--out` with top-level disjoint `solve_accounting` |

## Reproducing All Gates & Receipts

Run from `/Volumes/SSD990/hecdlp-g9` (directing temporary build outputs to `/Volumes/SSD990-2`):

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g9
export TMPDIR=/Volumes/SSD990-2/tmp-r4
mkdir -p "$CARGO_TARGET_DIR" "$TMPDIR"
MANIFEST=research/hecdlp_pure_ic_r4_g9_20261210/Cargo.toml
FLAGS="--jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0"

# 1. Formatting & Clippy
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check \
  research/hecdlp_pure_ic_r4_g9_20261210/src/*.rs \
  research/hecdlp_pure_ic_r4_g9_20261210/src/bin/*.rs
/Users/adamburan/.cargo/bin/cargo clippy --manifest-path "$MANIFEST" --all-targets $FLAGS -- -D warnings

# 2. Release test suite (17 tests)
/Users/adamburan/.cargo/bin/cargo test --manifest-path "$MANIFEST" --release $FLAGS

# 3. Deterministic campaign replay & bitwise diff check
/Users/adamburan/.cargo/bin/cargo run --manifest-path "$MANIFEST" --release $FLAGS \
  --bin r4_g9_campaign -- --out "$TMPDIR/verify_r4_g9.json"
diff -u research/hecdlp_pure_ic_r4_g9_20261210/receipts/r4_genus9_campaign.json \
  "$TMPDIR/verify_r4_g9.json"
rm -f "$TMPDIR/verify_r4_g9.json" research/hecdlp_pure_ic_r4_g9_20261210/Cargo.lock

# 4. Zero non-IC static audit & prose lint
grep -rn -iE 'pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b' \
  research/hecdlp_pure_ic_r4_g9_20261210/src/ || true
python3 tools/pcc/pcc.py lint-prose \
  research/hecdlp_pure_ic_r4_g9_20261210/PROTOCOL.md \
  research/hecdlp_pure_ic_r4_g9_20261210/README.md \
  research/hecdlp_pure_ic_r4_g9_20261210/RESULTS.md
```

See [PROTOCOL.md](PROTOCOL.md) for the pre-registered experimental contract and [RESULTS.md](RESULTS.md) for the complete tables backed by [receipts/r4_genus9_campaign.json](receipts/r4_genus9_campaign.json).
