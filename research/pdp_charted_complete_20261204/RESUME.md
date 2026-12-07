# Resume: crypto @ aburan28/gallant-ptolemy-3yd9uu (PDP-gate 2, phase 1)

## Goal
PDP-gate 2 of the workspace goal "PDP admission gate" (`ecdlp-ic` subproblem
`solver.completeness.charted-complete-bounded`): run each chart (G generic, C
collision, I identity) of the one-sided signed pair lift through `f4_tower`
with no wall deadline and only counted bounds, and measure how the solving
degree D and the counted work grow with the tower height t. Tracking PR
crypto#6730. [pcc:unverified]

## Lead / hypothesis
H1: D(t) bounded on the ladder (per-attempt work can then be
p^(o(1))-compatible; phase 2, extraction and union equality, follows).
H2: D(t) grows at least linearly in t (complete work 2^(Θ(t)); kill).

## Spec
`research/pdp_charted_complete_20261204/PROTOCOL.md`, frozen at commit
`84bdafa6ff` before any code or data. Harness `native_ladder.rs` (example
`pdp_charted_ladder`), checker `check.rs` (example `pdp_charted_check`, brute
force reference with its own field and group arithmetic), driver `run.sh`.

## State
Harness, checker and driver written; development probes on panel cells
(t = 2..4, not data) and a dry run of five short ladders in the scratchpad gave
0 checker exceptions. The frozen run has not started.

## Next steps
1. `cargo build --release --example pdp_charted_ladder --example pdp_charted_check`
2. `research/pdp_charted_complete_20261204/run.sh target/release/examples/pdp_charted_ladder research/pdp_charted_complete_20261204/runs/run-<UTC>`
   (two slots on CPUs 1 and 2, at most 10 h; per process 7 GiB, 3600 s)
3. `target/release/examples/pdp_charted_check <run dir>` (writes `summary.json`)
4. RESULTS.md, report with graph and PDF, session log, workspace results
   record and decomposition outcome, PR updates.

## Runs in flight
None yet.

## Stop and success conditions
Kill (H2): chart G at m = 4 or m = 3, some p, at least four consecutive
completed t with D rising by at least one each step. Continue (H1): D constant
on the last three completed t of the m = 4 or m = 3 G ladder. Otherwise
inconclusive at the sizes reached. Any C1-C3 exception stops the reading of
its ladder.

## Open questions
m = 4 at t >= 4 may exceed this 15 GB host; the isolab-eks route needs an AWS
identity this session lacks. S3 checkpoint push: no AWS profile or upload
token in this session.
