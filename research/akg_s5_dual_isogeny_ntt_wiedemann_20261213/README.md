# Stage-V Anassociative Killing Geometry: Enveloping Simplicity, Dual Barycentric Magma Isogeny Composition, 2-Prime NTT Remainder Trees & 22-Bit Sparse Wiedemann Pure Index Calculus (`akg_s5_dual_isogeny_ntt_wiedemann_20261213`)

Follow-up study to PR #8097 (`research/anassociative_killing_geometry_20261212`) and PR #8099 (`research/akg_barycentric_isogeny_etale_ic_20261213`) on strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$). No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical measurements carry `[pcc:unverified]`.

## Directory Layout
- `NOTE.md` — Full Stage-V research monograph (global enveloping simplicity $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(K)$ and centroid rigidity $\Gamma(\mathfrak{A}_P) = K \cdot I_2$ including the singular $X = 0$ fiber, intrinsic Killing–Clifford tangent doubling, dual Barycentric Magma Isogeny composition $\widehat{\phi}_{\widehat{G}_3} \circ \phi_{G_3} = [3]$, 2-prime 64-bit NTT + cyclic Hensel/Newton-reciprocal chunked remainder tree crossover, and 6-rung Sparse Scalar Wiedemann + Truncated-Cone 3-Phase Pure-IC cold operation ledger up to 22-bit prime order $p = 4194319, n = 4194599, |\mathcal{B}| = 161$).
- `PROTOCOL.md` & `PROTOCOL_ERRATA.md` — Pre-data frozen experimental protocol and leaf-sum arithmetic note on `P2` (`4,032` query leaves across $|\mathcal{B}| \in \{32..1024\}$).
- `REPORT.typ` & `REPORT.pdf` — Self-contained 2-page visual research report with embedded vector figures.
- `lean/` — Zero-dependency `leanprover/lean4:v4.35.0` formalization (`EnvelopingSimplicityDualIsogeny.lean`, 9 audited theorems, `0 sorry`, `0 native_decide`).
- `native/akg-s5-ntt-wiedemann/` — Standalone zero-dependency pure-Rust verification, 2-prime NTT remainder-tree crossover, and 22-bit Sparse Scalar Wiedemann Pure-IC instrument (`7/7` unit tests, `0` clippy warnings).
- `figures/` — `make_figures.py` plus vector `.svg` and `< 64 KiB` `.png` plots (`ntt2_crossover_and_dual_isogeny.{svg,png}`, `high_field_22b_wiedemann_ic.{svg,png}`).
- `records/` — `seed-manifest.json` (`experiment-seeds/v1`), `SUMMARY.json` (`0`-byte replay diff), `SUMMARY.md`, `WALL.txt`, and `SHA256SUMS`.

## Reproduction Commands
From the repository root:

```bash
# 1. Kernel-check all 9 Stage-V Lean 4 theorems (0 sorry, 0 native_decide)
tools/lean/proof-gate.sh research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/lean

# 2. Run Clippy (-D warnings), Rust unit tests (7/7), and 108/108 22-bit Pure-IC replay suite
cargo clippy --manifest-path research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/Cargo.toml --all-targets -- -D warnings
cargo test --manifest-path research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/Cargo.toml --release
cargo run --manifest-path research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/Cargo.toml --release -- \
  --manifest research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/records/seed-manifest.json \
  --out research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/records/SUMMARY.json \
  --replay-check

# 3. Regenerate SVG/PNG figures, SUMMARY.md, and REPORT.pdf
python3 research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/figures/make_figures.py
typst compile research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/REPORT.typ \
  research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/REPORT.pdf
```
