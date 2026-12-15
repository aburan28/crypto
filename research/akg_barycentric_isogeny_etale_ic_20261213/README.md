# Stage-IV Anassociative Killing Geometry: Barycentric Magma Isogenies & Cone-Batched Étale-CRT Pure Index Calculus (`akg_barycentric_isogeny_etale_ic_20261213`)

Follow-up study to PR #8097 (`research/anassociative_killing_geometry_20261212`) on strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$). No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical measurements carry `[pcc:unverified]`.

## Directory Layout
- `NOTE.md` — Full Stage-IV research monograph (functorial Barycentric Magma Isogeny theory, $\operatorname{Gr}(4, W_7)$ coboundary transport, Étale-CRT idempotent isomorphism of $\mathcal{R}_{\mathcal{B}}$, schoolbook Horner vs Subproduct Remainder-Tree degree profile, and 6-rung Pure-IC cold operation ledger up to 18-bit prime order $p = 262147, n = 262111$).
- `PROTOCOL.md` & `PROTOCOL_ERRATA.md` — Pre-data frozen experimental protocol and schoolbook remainder-tree constant-factor note at $|\mathcal{B}| = 63$.
- `REPORT.typ` & `REPORT.pdf` — Self-contained 2-page visual research report with embedded vector figures.
- `lean/` — Zero-dependency `leanprover/lean4:v4.35.0` formalization (`BarycentricIsogenyEtaleCRT.lean`, 12 audited theorems, `0 sorry`, `0 native_decide`).
- `native/akg-etale-ic/` — Standalone zero-dependency pure-Rust verification and 6-rung 3-Phase Pure-IC instrument (`6/6` unit tests, `0` clippy warnings).
- `figures/` — `make_figures.py` plus vector `.svg` and `< 25 KiB` `.png` plots (`etale_crt_crossover.{svg,png}`, `six_rung_pure_ic.{svg,png}`).
- `records/` — `seed-manifest.json` (`experiment-seeds/v1`), `SUMMARY.json` (`34.8 KiB`, `0`-byte replay diff), `SUMMARY.md`, `WALL.txt`, and `SHA256SUMS`.

## Reproduction Commands
From the repository root:

```bash
# 1. Kernel-check all 12 Stage-IV Lean 4 theorems (0 sorry, 0 native_decide)
tools/lean/proof-gate.sh research/akg_barycentric_isogeny_etale_ic_20261213/lean

# 2. Run Clippy (-D warnings), Rust unit tests, and 240/240 6-rung Pure-IC replay suite
cargo clippy --manifest-path research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/Cargo.toml --all-targets -- -D warnings
cargo test --manifest-path research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/Cargo.toml --release
cargo run --manifest-path research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/Cargo.toml --release -- \
  --manifest research/akg_barycentric_isogeny_etale_ic_20261213/records/seed-manifest.json \
  --out research/akg_barycentric_isogeny_etale_ic_20261213/records/SUMMARY.json \
  --replay-check

# 3. Regenerate SVG/PNG figures, SUMMARY.md, and REPORT.pdf
python3 research/akg_barycentric_isogeny_etale_ic_20261213/figures/make_figures.py
typst compile research/akg_barycentric_isogeny_etale_ic_20261213/REPORT.typ \
  research/akg_barycentric_isogeny_etale_ic_20261213/REPORT.pdf
```
