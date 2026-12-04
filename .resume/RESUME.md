# Resume: genus-3 cube-root goal item 3: native chi_18 twist label at p > 47

## Goal

Measure, natively and with an independent replay, the twist-only fraction of prime-order genus-3 curves `y^2 = f(x)`, f a monic irreducible septic, at p above 47. A curve is twist-only if neither of its two Frobenius-stable affine (2,2,2) codomains is a plane-quartic Jacobian over F_p. The owner approved this on 2026-12-04. Draft PR #6729; tracking: isogeny-labs/workspace#338. [pcc:unverified]

## Lead / hypothesis

The 75.8% coverage at p ≤ 47 (606/800 curves with at least one Jacobian codomain, `research/g3_affine_twist_20261121/RESULTS.md`) persists at p ≈ 100, 250 and 500. The per-codomain Jacobian share r stays near 1/2, the two kernels stay independent, and the twist-only fraction stays near 1/4.

## Spec

- Protocol: `research/g3_twist_fraction_native_20261204/PROTOCOL.md`, frozen before any data above p = 47, with its hash in `frozen.sha256`.
- Instrument: the crate `research/g3_twist_fraction_native_20261204/native/` (binary `g3chi18`).
- G1 passes on every recorded p ≤ 47 row (`validation/g1_*.json`).

## State

- The crate is built, and G1 passes:
  - main: 1,600 rows, 1,680 evaluations and 800 census curves are exact;
  - control: 5,027 values and 5,040 Smith rows are exact.
- The orbit-reduced N3 count matches the full count (`validation/selftest_count.jsonl`).
- No protocol data exists yet.

## Next steps

1. Freeze `PROTOCOL.md` (done 2026-12-04T01:37Z, `frozen.sha256`).
2. Run `run_all.sh`.
3. Run `native/target/release/g3chi18 summarize data > data/summary.json`.
4. Do the independent replay G5 (`replay/`, written by a separate agent).
5. Write `RESULTS.md`, the figure and the PDF.
6. Add the workspace results-index record, tick the ACTIVE lines, and mark the PRs ready.

## Runs in flight

None yet. When launched, `run_all.sh` writes `data/main_p{p}_s{seed}.jsonl`, `data/control_p{p}_s{seed}.jsonl` and `data/run.log` under `research/g3_twist_fraction_native_20261204/`.

## Stop and success conditions

- Success:
  - every protocol cell has run, and the gates G2 to G4 are reported;
  - coverage and twist-only fractions per prime and per scale have Wilson 95% intervals;
  - the persistence decision follows the frozen rule;
  - the independent replay agrees on the preregistered sample.
- Stop: a gate fails, which is reported and not hidden, or the control fails calibration at a prime, in which case that prime is reported uncalibrated.

## Open questions

- Whether kappa_p = chi_p(-1) holds at every new prime. It is preregistered as prediction P0 and tested by the Smith control.
- Blocker: `scripts/checkpoint.sh push` found no AWS profile and no `CHECKPOINT_UPLOAD_TOKEN` (2026-12-04), so this note is committed to Git instead of S3.
