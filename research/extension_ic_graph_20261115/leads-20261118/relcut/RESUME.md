# Resume: graph-IC cube-root item 3, relcut crossmul frozen run

This is the lane-local resume note. The repository's `.resume/RESUME.md` belongs to another effort, so it is left untouched. `scripts/checkpoint.sh push` needs AWS, which this session cannot use, so this checkpoint has no S3 copy. That is a recorded blocker.

## Goal

Measure R_relations for the crossmul cut (CROSSMUL=1) against the frozen qsplit baseline (arm A, CROSSMUL unset), reported per ladder prime (F1), on the 128 held-out p1009 targets plus the 96 ladder rows. Every result is [pcc:unverified].

## Frozen instrument

- `PROTOCOL.md`, `run.sh`, `analyze.py`, `build/build.sh` and `build/patches/crossmul.py`, as listed in `SOURCES.sha256` (the coordinator generates it at the freeze).
- The cut and its review: `dev/README.md`, `dev/REDTEAM.md` (conditions F1 to F5).
- The reviewed patched-source and binary hashes: `dev/build.sha256`.

## Runs in flight

- Nothing is running. The coordinator runs the full 224-target cohort after the freeze. The command, from the scratchpad (`/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad`, abbreviated `$SP`):
  `CARGO_TARGET_DIR=$SP/relcut-dev/cargo-target S1=$SP/l1c1-cost-run SL=$SP/ladder-run S=$SP/relcut-run SQ=$SP/qs-run LOCK=$SP/heavy.lock nohup bash research/extension_ic_graph_20261115/leads-20261118/relcut/run.sh > $SP/relcut-run.log 2>&1 &`
- Progress is in `$SP/relcut-run/log/progress.txt`, and a stop reason in `$SP/relcut-run/log/stop.txt`. It takes about 3.5 to 4 h.

## State at hand-off

- The build is validated: `relcut_prepare` sha256 `caaab928...` (byte identical to the reviewed dev binary) and `relcut_prepare_ladder` `b27e7cbd...`, from `$SP/relcut-smoke/bin`, cargo target reused at `$SP/relcut-dev/cargo-target`.
- Smoke results (t0000..t0002 + one ladder index per prime) are in `$SP/relcut-smoke/out-run/out/` [pcc:unverified, discarded]: all gates passed, PC0 reproduced the frozen qsplit relations, R_relations 0.985 at p1009, 0.987 to 0.991 across the ladder.

## How to resume from a fresh session

The inputs `l1c1-cost-run`, `ladder-run` and `qs-run` exist only in ephemeral scratch. Without them, rerun the l1c1-cost generator build, the ladder run and the qsplit run first; their committed RAW lists anchor custody. The frozen qsplit baseline (`../qsplit/runs/results.tsv`, `RAW.sha256`) is committed and pins PC0.

## After the run

1. Check `controls.kv` and `analysis.json`.
2. Write `runs/` as in `../qsplit/runs/`: README, results, analysis, controls, build.out, sources.check, and the RAW parts split at 60000 bytes.
3. Add the visual report and PDF, the SUMMARY cube-root-item-3 section and a session-log entry.
4. Tick the ACTIVE line and mark the PR ready.
