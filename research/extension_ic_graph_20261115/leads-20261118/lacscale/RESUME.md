# Resume: graph-IC round 11, LACSCALE frozen run

This is the lane-local resume note. The repository's `.resume/RESUME.md` belongs to another effort (LFD coupled divisors), so it is left untouched. `scripts/checkpoint.sh push` needs AWS, which this session cannot use, so this checkpoint has no S3 copy. That is a recorded blocker.

## Goal

Measure R_linear_algebra for Lanczos in the column-scaled basis (LACSCALE=1) against the committed rankskip run, on the 96 ladder targets. Every result is [pcc:unverified].

## Frozen instrument

- `PROTOCOL.md`, `run.sh`, `analyze.py`, `build/build.sh` and `build/patch_lacscale.py`, as listed in `SOURCES.sha256`.
- Freeze commit: 07369c6028 on branch aburan28/charming-clarke-qfc2gp, PR #6715.

## Runs in flight

- The command, started from the scratchpad (`/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad`):
  `S1=$SP/l1c1-cost-run SL=$SP/ladder-run SR=$SP/rs-run S=$SP/lc-run LOCK=$SP/heavy.lock nohup bash research/extension_ic_graph_20261115/leads-20261118/lacscale/run.sh > $SP/lc-run.log 2>&1 &`
- Progress is in `$SP/lc-run/log/progress.txt`, and a stop reason in `$SP/lc-run/log/stop.txt`. It takes about 1.5 h.

## How to resume from a fresh session

The inputs `l1c1-cost-run`, `ladder-run` and `rs-run` exist only in ephemeral scratch. Without them, rerun the l1c1-cost generator build, the ladder run and the rankskip run first. Their committed RAW lists anchor custody.

## After the run

1. Check `controls.kv` and `analysis.json`.
2. Write `runs/` as in `../qsplit/runs/`: README, results, analysis, controls, build.out, sources.check, and the RAW parts split at 60000 bytes.
3. Add the visual report and PDF, the SUMMARY round 11 section and a session-log entry.
4. Tick the ACTIVE line and mark PR #6715 ready.
