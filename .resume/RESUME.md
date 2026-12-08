# Resume: crypto @ claude/curve25519-index-calculus-i674j4 (wave-7 follow-up: the E' engine check, PR #6956)

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Decide whether the one positive left by wave 7 of the Curve25519 index-calculus programme survives at
engine cost: x-frames on the 2-isogenous curve E' = E/<T0> covered 1.21-1.24x the E x-frames at t = 4
(coverage census only, L3, PR #4900) [pcc:unverified]. Measure F4 cost per target, engine hit rate and
derived cost per relation on E' against E, with the isogeny transport charged.

## Lead / hypothesis
From `research/curve25519_wave7_untried_20261122/L3_translated_involution/README.md` (P2, P7) and its
DESK.md (Theorem 4: within-fibre relations on 4 of 8 cosets on E' against 2 of 8 on E). Confirmed if P2,
P3, P4 of the protocol hold; killed if the F4 cost on E' exceeds E by more than the coverage gain, or the
engine does not find the census relations on E'.

## Spec
`research/curve25519_eprime_engine_20261205/PROTOCOL.md` (freeze commit in `FREEZE.md` once written);
instrument `target/release/curve25519_family` built from this branch (engine addition: `w=<p>,<a>,<b>`
input and `twoisog`); seeds and frames derived by the rules in PROTOCOL.md; controls: recorded flat-study
cells (`control_check.py`), L3 baselines (`l3_baselines.json`).

## State
2026-12-05 23:05Z: ACTIVE line, draft PR #6956, engine addition committed (2de7c113d3; binary sha256
a7d8ee6a...aead4), protocol frozen at dc7ebbfb49 (FREEZE.md), instrument control P7 passed (target
sequences exact; field_ops unit changed upstream, disclosed), smoke done; the run is launched as three
processes (census, cost, yield), outputs in research/curve25519_eprime_engine_20261205/cells/, log run.log.
S3 checkpoint push is blocked (upload token expired 2026-11-12; no AWS CLI in this container).

## Next steps
1. If the run died: rerun `python3 research/curve25519_eprime_engine_20261205/run_cells.py research/curve25519_eprime_engine_20261205 target/release/curve25519_family <census|cost|yield>` (resumable; skips existing cells); the binary must hash to a7d8ee6a...aead4 (rebuild at 2de7c113d3 if missing).
2. Commit cells/ and run.log as they land.
3. `analyse.py`, README, figure, REPORT.pdf, independent validator, errata, session log, mark PR #6956 ready.
