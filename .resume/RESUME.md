# Resume: genus-3 cube-root goal item 3: native chi_18 twist label at p > 47 — DONE

## Goal
Measure, natively and with an independent replay, the twist-only fraction of
prime-order genus-3 curves `y^2 = f(x)` at p above 47. Owner-approved 2026-12-04.
Draft PR #6729; tracking isogeny-labs/workspace#338. [pcc:unverified]

## Outcome (2026-12-04T03:45Z): coverage PERSISTS
- Pooled coverage 0.734 [0.716, 0.751] over 2,400 curves (12 primes, p=97..509),
  overlaps the reference band [0.727, 0.786]; no scale entirely outside.
- r = 0.488 [0.474, 0.502]; twist-only 0.266 [0.248, 0.284].
- Control calibrates at all 12 primes; κ_p = χ_p(−1) everywhere (P0 holds).
- Gates G2/G4/P1 clean; G5 independent replay agrees on 360/360 codomains.
- Artifacts: RESULTS.md, fig_coverage.{svg,png}, REPORT.pdf, data/summary.json,
  data.sha256, replay/ (second implementation + G5 jsons).

## State: analysis complete, committed. Remaining = PR close-out.
1. Mark #6729 ready for review + enable auto-merge (crypto rule).
2. Add workspace docs/results/index.json record; mark workspace#338 ready.
3. Tick the ACTIVE lines in crypto and workspace.
4. Restore main's `.resume/RESUME.md` before #6729 merges (this file is for this effort only).
5. Subscribe to both PRs.

## Blocker
- `scripts/checkpoint.sh push` found no AWS profile and no CHECKPOINT_UPLOAD_TOKEN
  (2026-12-04), so this note is committed to Git instead of S3.
