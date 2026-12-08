# Failed combined run — 2026-12-08 (t0031 extraction)

**Class: preserved failure** (AGENTS.md: retain failures, timeouts,
regressions; never overwrite an earlier run). The combined run
(`run_combined.sh`, OUT=`/home/adamburan/work/scratch-cuberoot/cb-run`,
launched ~04:55 UTC) stopped at t0031's extraction after 31 fully gated
targets.

## Failure

- `log/stop.txt`: `STOP: extraction failed on t0031`.
- Root cause: a one-off malformed TIMEFORMAT `%U` field in
  `log/t0031-X.time` (committed here): `9.:00 1.305 11.316` — the
  user-time field is not a float. The sibling arm of the same target
  (`t0031-B.time`, committed as `t0031-B.time.wellformed`) is well-formed,
  and the run's other 61 timing files were well-formed: one corrupt field
  in 63 files — the same failure class as the 2026-12-07 frozen run's
  t0089 (`../frozen-20261207-failed/`, one corrupt field in 1155 files),
  cause not reproduced in either occurrence.
- Impact: none on the counts. The corrupt field feeds only the indicative
  `cpu` column (the counted columns come from `pipeline.summary.json`, and
  t0031's arms passed every gate — REPRODUCE, IDENTITY, NONCOST,
  RANK-amended, W8-STRUCTURE, W8-CERT, descent control — before the runner
  died in `rowout`). `results_partial_31rows.tsv` (committed here) holds
  the 31 fully gated rows (t0000..t0030); t0031's row is not among them
  (its extraction died, and per the frozen-run precedent the resume
  re-runs t0031 so its record is born whole from one runner).
- Raw tree: `/home/adamburan/work/scratch-cuberoot/cb-run/out/` (local-only
  custody, no S3 on this host — the C1/C2/C3 precedent);
  `RAW_MANIFEST_partials.sha256` covers the 192 per-target raw files of
  t0000..t0031.

## Recovery

`run_combined_resume.sh` (the `run_resume.sh` pattern): inherits the 31
gated rows, re-runs t0031..t0127 with ALL gates and strict `.time`
validation before extraction, keeps the rotating arm order keyed to the
target index (identical schedule), and scopes controls.kv to what it
attests (rerun:97 inherited_gated:31). The resume's output:
`/home/adamburan/work/scratch-cuberoot/cb-run2/`.