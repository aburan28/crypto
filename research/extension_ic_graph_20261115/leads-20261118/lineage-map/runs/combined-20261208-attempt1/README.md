# Combined round attempt 1 — 2026-12-08 (C1+C2 composition; the third flag absent)

**Class: preserved run with a runner-bug note** (AGENTS.md: retain
failures, preserve evidence, never rewrite). This was the first complete
attempt at the combined round (PROTOCOL.md §4: the combined arm carries
all passing flags). Its X arm ran **STICK=1 + W8=1 but not
SHAREDBFAST=1** — the runner's xflags conditional had a missing
`import json`; the suppressed NameError left the flag unset. The tree and
binary carried the C3 patch (the build record lists it), so the omission
was purely the runner's flag selection. The run completed all 128
targets with every gate passing; the data is sound and is preserved here
as the **C1+C2 composition measurement** — it is not the protocol's
combined arm, which is attempt 2 (`../combined-20261208/`, pending).

## The runner bug and how the provenance caught it

- `run_combined.sh`'s xflags check read the build record through an inline
  `python3 -c` that imported `sys` but not `json`; the NameError exited
  non-zero under `2>/dev/null`, and the conditional appended no
  SHAREDBFAST. The same check existed in `run_combined_resume.sh`.
- The runner writes `log/xflags.txt` at startup (`X flags: STICK=1 W8=1` —
  committed here); that provenance line is what surfaced the omission,
  alongside the consistency check below. The check is now a grep on the
  build record (no interpreter to fail); both runners are fixed.
- The dev-target pre-check (t0000, run with the flags typed explicitly)
  had shown the C3 effect (relations 913,283,323,316); the main run's
  t0000 X row showed the C-arm value (927,310,932,860) — the mismatch is
  the fingerprint of the missing flag.

## What the run measured (the C1+C2 composition)

- **R_relations (X/B) = 0.932477, 95% CI [0.931588, 0.933372] -> REDUCES**
  — the point estimate equals the C1 verdict's exactly; the cohort
  relations sum (124,633,539,358,842) equals the C1 record's C-arm sum
  exactly. Without SHAREDBFAST, the relations side is the C1 effect alone.
- **R_linear_algebra (X/B) = 0.436414, 95% CI [0.434776, 0.438091] ->
  MATERIAL-REDUCTION** — the point estimate equals the C2 verdict's
  exactly; the LA sums equal the C2 record's W/K sums exactly.
- R_descent 1.000000 exactly (built-in control); R_front 0.887784;
  R_pipeline 0.949027; E2E_with_l1c1_descent 0.921814 [0.919607, 0.924054]
  (the frozen C1 convention: front + C_l1c1).
- W8 certified 128/128, 0 fallbacks, small8 share 1.0 minimum.
- Gates: all pass (controls.kv; scope rerun:97 inherited_gated:31 — this
  run's own history: the first attempt at the combined run died at t0031's
  extraction on the malformed TIMEFORMAT field, the t0089 class, and was
  resumed per the frozen-run precedent — `../combined-20261208-failed/`).
- The exact coincidence of both point estimates with the individual
  rounds' verdicts is the composition consistency check: the C1 (relations)
  and C2 (LA) effects are independent, and the one-run paired composition
  reproduces each. `[pcc:unverified]`

## Files

- `results.tsv` — 128 rows × 17 columns; `analysis.json` (bootstrap seed
  20261231); `controls.kv` (scope rerun:97 inherited_gated:31);
  `OUT.sha256`; `xflags.txt` (the provenance line — `X flags: STICK=1 W8=1`).
- `RAW_MANIFEST_cb-run2.sha256` — the 582 per-target raw files of the
  resume tree (`/home/adamburan/work/scratch-cuberoot/cb-run2/out/`,
  t0031..t0127); the 31 inherited targets' raw files live in the first
  attempt's tree (`/home/adamburan/work/scratch-cuberoot/cb-run/out/`,
  t0000..t0030) — local-only custody, no S3 on this host (the standing
  precedent).
- The control binary is the frozen `arm_bc_prepare` (`5d24a54d…`); the
  candidate `arm_combined_prepare` (the C1+C2+C3 tree; the X arm ran it
  without the SHAREDBFAST flag).

## Standing

Every number `[pcc:unverified]`; no pcc claim; not a validated row; no
leaderboard entry; no distance-to-rho recomputation (§5a gaps open; no
ranking). Classification of the composition it does measure: engineering
(the C1 and C2 effects, each already classified engineering, composed in
one paired run).