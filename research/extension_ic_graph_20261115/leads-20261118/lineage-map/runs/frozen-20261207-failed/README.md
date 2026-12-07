# Failed frozen run — 2026-12-07 (t0089 extraction)

**Class: preserved failure** (AGENTS.md: retain failures, timeouts,
regressions; never overwrite an earlier run). The frozen run
(`run.sh`, OUT=`/home/adamburan/work/scratch-cuberoot/frozen-out`, launched
~19:20 UTC) stopped at t0089's extraction after 89 fully gated targets.

## Failure

- `log/stop.txt`: `STOP: extraction failed on t0089`.
- Root cause: a one-off malformed TIMEFORMAT `%U` field in
  `log/t0089-A.time` (committed here): `15.:00 1.166 17.170` — the user-time
  field is not a float. The sibling arms of the same target
  (`t0089-B.time`, `t0089-C.time`) are well-formed, and the smoke run's 384
  timing files plus this run's other 385 were all well-formed: one corrupt
  field in 1155 files, cause not reproduced.
- Impact: none on the counts. The corrupt field feeds only the indicative
  `cpu` column (the counted columns come from `pipeline.summary.json`, and
  t0089's arms passed every gate — PC1, PC0, IDENTITY, RANK — before the
  runner died in `rowout`). `results_partial_89rows.tsv` (committed here)
  holds t0000..t0088, each row produced after passing all gates.
- Raw tree: ~340 MB under the run host's local scratch (no S3 from this
  environment, the goal-4 blocker); `RAW_MANIFEST_partials.sha256` pins the
  540 per-target `pipeline.summary.json` / `quotient.json` files by SHA-256.

## Recovery

`run_resume.sh` (committed with this record) follows the l1c1-cost resume
precedent: it inherits the 89 gated rows and re-runs t0089..t0127 with all
gates (t0089 included, so its record is born whole from one runner), with
strict `.time` validation before extraction (die on malformed — no silent
leniency). The resume run's OUT is fresh; this directory is not touched.
