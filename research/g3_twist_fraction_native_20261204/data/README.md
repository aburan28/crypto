# Data

The run output lives in the artifact store under SHA-256 by the repository's
`docs/artifacts.md` policy, **not** in Git. This runtime had no `aws` CLI and no
store credentials (same blocker as the checkpoint push, recorded in
`../.resume`-equivalent notes and the session log), so the raw per-curve rows
could not be pushed here; a session with store credentials can push them with
`python3 tools/artifacts/artifacts.py push research/g3_twist_fraction_native_20261204/data`.

What is kept in Git:
- `summary.json` — the full analysis (per-prime / per-scale / pooled stats, the
  control calibration, every gate). This is what `RESULTS.md` is built from.
- `../data.sha256` — SHA-256 of all 28 raw files (main, A/A and control jsonl).
- `run.log`, `jobs.txt` — the run's job queue and timing log.

The raw rows are **deterministically reproducible**: the instrument is frozen
(`../frozen.sha256`, rustc 1.97.0) and every random choice comes from a
splitmix64 stream keyed by (seed, p, stream id) under policy
`isogeny-labs/experiment-seeds/v1`. Regenerate and verify integrity with:

```bash
cd research/g3_twist_fraction_native_20261204
(cd native && cargo build --release)
./run_all.sh                      # rewrites data/main_p*.jsonl, control_p*.jsonl
cd data && sha256sum -c ../data.sha256
```
