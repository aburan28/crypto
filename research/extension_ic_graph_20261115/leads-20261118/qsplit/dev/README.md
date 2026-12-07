# qsplit write-up tooling (dev, not frozen)

Dev record, 2026-12-03. Not part of the frozen protocol: these files are not in `../SOURCES.sha256` and do not
change the frozen run. Every number below is [pcc:unverified].

- `finish.sh`: reads the finished qsplit run scratch read-only and stages the `runs/` file set in the fqkara layout
  (results.tsv, analysis.json, controls.kv, build.out, sources.check, raw1.sha256.sha256, RAW.sha256.partNN split at
  60000 bytes, RAW.sha256.sha256) into a scratch dir, never the repo. It refuses an unfinished or stopped run,
  rechecks controls, sources, the run-1 input digest against fqkara's, arm A against fqkara arm B per row, LA_A == LA_B,
  re-runs `../analyze.py` and requires a byte-identical `analysis.json`, then composes end to end and fills the README.
- `compose_e2e.py`: E2E = front (results.tsv col 2 for A, col 7 for B) + run 1's `descent_l1c1` from
  `../../e2e-l1c1/compose.per-target.json` by index; distance = sum(E2E) / sum(rho), registered and Karatsuba.
- `fill_readme.py` + `README.draft.md`: mechanical placeholders from analysis.json / compose / build.out; judgment
  fields (freeze commit, host sharing, CPU note, deviations) stay as `{{UPPER_CASE}}`.

Validation on fqkara's committed data (`validate.fqkara.compose.json`) [pcc:unverified]: E2E mean A 1.699e12,
B 1.677e12, B/A 0.9871 (equals analysis.json `E2E_with_l1c1_descent`); distance registered 0.01097 / 0.01083,
Karatsuba 0.01736 / 0.01713. These equal the published fqkara README values. The RAW listing recipe
(`find out log -type f ! -path log/raw1.sha256 | LC_ALL=C sort | xargs sha256sum`) on the fqkara scratch reproduces
fqkara's `RAW.sha256.sha256` (25bebfa9...). Re-running `../../fqkara/analyze.py` reproduces fqkara's analysis.json byte for byte.
