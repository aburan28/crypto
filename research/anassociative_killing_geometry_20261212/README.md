# Anassociative Killing Geometry: 2D Chiral Defect Algebras for Ordinary Elliptic Curves (`anassociative_killing_geometry_20261212`)

This directory contains the formalization, proofs, figures, and controlled multi-seed Pure Index Calculus study for **Anassociative Killing Geometry** (2-dimensional Chiral Defect Algebras $\mathfrak{A}_P$ over fields $K$ with $\operatorname{char}(K) \neq 2, 3$) on strictly ordinary non-special elliptic curves $E_{a,b} : y^2 = x^3 + a x + b$ ($\Delta \neq 0$, $j \neq 0, 1728$).

No speed, leaderboard, or sub-$\sqrt{n}$ asymptotic ECDLP claim is made; all empirical measurements carry `[pcc:unverified]`.

## Directory Layout
- `NOTE.md` — Full research monograph (axiomatization, structural theorems, Clifford spin-sphere, $\operatorname{Gr}(4, W_7)$ magma cohomology, dual horizon curve $E_{a,b}^{\mathrm{hor}}$, 4-curve Stickelberger census, 3-rung Pure-IC cold operation ledger, and novelty audit).
- `PROTOCOL.md` & `PROTOCOL_ERRATA.md` — Frozen pre-data experimental protocol and clerical $j$-invariant prose erratum.
- `REPORT.typ` & `REPORT.pdf` — Self-contained 2-page visual research summary with embedded vector figures.
- `lean/` — Zero-dependency `leanprover/lean4:v4.35.0` formalization (`AnassociativeKillingGeometry.lean`, 17 audited theorems, `0 sorry`, `0 native_decide`).
- `scripts/verify_all.py` — Deterministic zero-dependency verification and 3-Phase Pure-IC benchmark suite with `--replay-check`.
- `figures/` — `make_figures.py` plus vector `.svg` and compact `< 25 KiB` `.png` plots (`stickelberger_stratification.{svg,png}`, `pure_ic_tradeoff.{svg,png}`).
- `records/` — `seed-manifest.json` (`experiment-seeds/v1`), `SUMMARY.json`, `SUMMARY.md`, `WALL.txt`, and `SHA256SUMS`.

## Reproduction Commands
From the repository root:

```bash
# 1. Kernel-check all 17 Lean 4 theorems and audit transitive axioms (0 sorry, 0 native_decide)
tools/lean/proof-gate.sh research/anassociative_killing_geometry_20261212/lean

# 2. Replay all structural checks, 8,466-point Stickelberger census, and 90/90 Pure-IC solves (asserts 0-byte JSON diff)
python3 research/anassociative_killing_geometry_20261212/scripts/verify_all.py \
  --manifest research/anassociative_killing_geometry_20261212/records/seed-manifest.json \
  --out research/anassociative_killing_geometry_20261212/records/SUMMARY.json \
  --replay-check

# 3. Regenerate SVG/PNG figures and SUMMARY.md, and compile REPORT.pdf
python3 research/anassociative_killing_geometry_20261212/figures/make_figures.py
typst compile research/anassociative_killing_geometry_20261212/REPORT.typ \
  research/anassociative_killing_geometry_20261212/REPORT.pdf
```
