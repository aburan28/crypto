# Native public endpoint run

Run `local-20261130-a`, record `20261130T1656Z-p192-degree311-round72-endpoint`.
Source publication and206 frozen hashes preceded all complete scientific calls.
The v1 freeze was never executed; run scripts select the explicit v2 manifest
and copied immutable driver. Existing local execution/Git custody applies.

From the repository root, after restoring dependencies and v2 copied executables:

```sh
sha256sum -c research/p192_degree311_round72_endpoint_20261130/FROZEN_INPUTS.v2.sha256
python3 tools/benchrec.py run NEW_RECORD -- bash research/p192_degree311_round72_endpoint_20261130/run-local.sh NEW_RUN_DIR
bash research/p192_degree311_round72_endpoint_20261130/qualify.sh NEW_RUN_DIR NEW_QUALIFICATION_DIR
```

Use new output directories; the wrappers refuse replacement. Reproduction needs
matching dependency paths or explicitly recorded adaptation. The scripts carry
no scalar argument to the bridge or solver. Native --prepare writes separate
known-answer fixture metadata and exact13-field public coordinate inputs.

The first fixed schedule ran16:56:47Z–16:57:01Z on local CPU0,
Xeon Platinum8573C, hostnameb7106ef79ae4. Each scientific command had a120-second
deadline and2-GiB virtual-memory cap. No dedicated occupancy monitor, A/A timing
comparison or L2 admission was used. All92 command exits were0. Whole-wrapper
wall time13.922s includes generation, transport, solving, qualifier recomputation,
file I/O and hashing; it is not an online solver cost.

Nine --transport calls precede72 standalone --solve outputs (four arms/two
endpoints). Nine --check-case calls recompute each solver result and compare
complete bounded witnesses; one --aggregate-check binds the full scope. The
separate O2 schedule rebuilds driver/bridge/extractor, repeats every transport
and solver call, and compares every semantic field against the qualified first
run. Only enumerated transport duration/RSS observations are excluded.
Four deliberate replacements test target y, solver count, scalar and roster.

Native timed_exec.cpp records command argv, exit, wall time, user/system CPU and
peak RSS with wait4. Logs and native outputs stay under runs/qualification and
are preserved in publication archives. Absolute file bindings refer to the
original workspace; replays elsewhere create their own new receipts. The source
report is a historical pre-run document, not a later result claim.

GMP/FLINT arithmetic is shared with the reference; no independent arithmetic
implementation is claimed. Kernel discovery is supplied/unpriced, opaque costs
are named in RESULTS.md, and no units are collapsed into GAE. Existing artifact
migration failure is retained; no S3 upload or repaired credentials are claimed.

## Supplementary qualification

The original O2 aggregate failed missing file bindings and the first record is
invalid. Source PR6072 adds a separate native binder; preserve all original data
and run `run-repair.sh ORIGINAL_RUN ORIGINAL_QUALIFICATION NEW_REQUALIFICATION`.
Its explicit REPAIR_INPUTS.sha256 must pass after restoring the published
supplemental qualifier and both original archives. It invokes no new positive
bridge/solver run; mutations use the retained O2 v2 driver.

Recorded requalification1716Z ran17:17:30Z–17:17:32Z, wrapper2.277s. Binding,
four mutation creations and final verification exited0; four mutant checks
exited1 with the expected exact error classes. The final native report binds
1,213 files. No input, scope or threshold changed during either fixed schedule.
The original failed aggregate stays in its archive and invalid record.
