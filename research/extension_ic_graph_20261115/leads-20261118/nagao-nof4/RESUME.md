# Resume: graph-IC cube-root item 1, nagao-nof4 frozen run

This is the lane-local resume note. The repository's `.resume/RESUME.md` belongs to another effort (LFD coupled divisors), so it is left untouched. `scripts/checkpoint.sh push` needs AWS, which this session cannot use, so this checkpoint has no S3 copy. That is a recorded blocker.

## Goal

Measure R_nagao and R_descent_window for arm C (back-substitution skip, exact without a certificate; primary) and arm B (row pruning with the sound span check, k = 6; negative control) against arm A (unpruned), on held-out t0012–t0127, 24 fresh cold p1009 targets and the 96 ladder rows. Every result is [pcc:unverified].

## Frozen instrument

- `PROTOCOL.md`, `run.sh`, `analyze.py`, `build/build.sh` and `build/patches/*.py`, as listed in `SOURCES.sha256`.
- Freeze commit: 3045b96dc8 on branch aburan28/charming-clarke-qfc2gp, PR #6716.

## Runs in flight

- Command, from the repository root:
  `S1=$SP/l1c1-cost-run SL=$SP/ladder-run S=$SP/nof4-run LOCK=$SP/heavy.lock nohup bash research/extension_ic_graph_20261115/leads-20261118/nagao-nof4/run.sh > $SP/nof4-run.log 2>&1 &`
  with `SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad`.
- Progress in `$SP/nof4-run/log/`, a stop reason in `$SP/nof4-run/log/stop.txt`. About 1 to 1.3 h.

## How to resume from a fresh session

- If the scratch is gone, rebuild the inputs: the l1c1-cost run-1 scratch and the ladder run scratch (their RAW lists are committed under `../l1c1-cost/runs/` and `../ladder/runs/`), then rerun the command into an empty `S`.
- Then: commit `runs/` (summaries, hashes, analysis.json, report with PDF and figures), update SUMMARY.md, ACTIVE, the session log, and mark PR #6716 ready with auto-merge.
