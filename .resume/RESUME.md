# Resume: PDP-gate 2 phase 2 — union-of-charts equality and quotient dimension

## Goal

PDP-gate 2, phase 2, of the workspace goal "PDP admission gate" (`ecdlp-ic`
subproblem `solver.completeness.charted-complete-bounded`). Phase 1 established,
per chart of the one-sided signed pair lift (G generic, C collision, I
identity): C1 every rational relation is a chart solution, C2 a refuted chart
has no rational relation, C3 planted targets are found. Phase 2 establishes the
union-of-charts equality by count and the bounded-read-out question: extract
the quotient dimension `D_quot = dim_{F_p}(R/I)` of each chart's complete
Gröbner basis (the solution-set size with multiplicity) alongside the
exhaustive rational relation count `N_ref`, and read how both grow with the
tower height t. [pcc:unverified]

## Lead / hypothesis

H-bounded: D_quot(t) bounded on an m = 3 / m = 4 G ladder (a complete read-out
can then be p^(o(1))-compatible; point-level extraction is the remaining
acceptance piece). H-grow (the decomposition's kill): N_ref(t) or D_quot(t)
grows with t, so a complete charted solver recovering the whole union
enumerates a set growing with t ("complete per attempt" = 2^(Θ(t))).
Group-law prediction: N_ref ~ (2|V|)^(m-1)/r = 2^((m-1)(t+1))/r, so N_ref grows
for m = 3, 4.

## Spec

- Branch: `aburan28/gallant-ptolemy-3yd9uu`
- Draft PR: crypto#6777
- Protocol: `research/pdp_charted_union_extract_20261204/PROTOCOL.md`, frozen
  2026-12-04 at commit `22fcb85034e` before any code or data.
- Harness: `union_extract.rs` (example `pdp_union_extract`: `case` one complete
  f4_tower call + D_quot + exported leading monomials; `grow` the exhaustive
  N_ref(t) table with no f4). Checker: `union_check.rs` (example
  `pdp_union_check`: P1=C1, P2=C2, C3, P3 D_quot >= N_ref, P4 planted, P5
  independent standard-monomial recount from the exported leads, verdicts
  Q-COMPL / Q-GROW / Q-SND). Drivers: `run.sh` (case ladders), `grow.sh`
  (N_ref table).
- Library accessor: `TowerF4Report::quotient_dimension(ring, bound)` in
  `src/cryptanalysis/f4_fp_tower.rs`, a thin wrapper over the tested
  `staircase_at_most`.

## State

Harness, accessor, checker and drivers written and compiled (debug green;
release building at write time). Smoke cases p = 769 m = 3 G plantG at t = 2, 3
gave D_quot = 26, 58 with N_ref = 9, 17; the checker reproduced both D_quot by
its own independent standard-monomial recount (P5), 0 exceptions, P3 held. The
frozen run has not started.

## Checks completed before the run

- `cargo build --example pdp_union_extract --example pdp_union_check`: green.
- Checker end-to-end on a two-case assembled run dir: P1/P3/P4/P5 clean, P5
  independent recount == accessor on both cases, Q-SND slack reported.

## Next steps

1. `cargo build --release --example pdp_union_extract --example pdp_union_check`
2. `grow.sh target/release/examples/pdp_union_extract <run dir>` (N_ref table)
3. `run.sh target/release/examples/pdp_union_extract <run dir>` (case ladders,
   two slots on CPUs 1 and 2, at most 10 h; per process 7 GiB, 3600 s)
4. `pdp_union_check <case run dir>` (writes summary.json)
5. RESULTS.md, report with graph and PDF, session log, workspace results record
   and decomposition outcome, PR updates.

## Runs in flight

None yet (release build in progress at write time).

## Stop and success conditions

Q-GROW kill (H-grow): on an m = 3 or m = 4 G ladder, N_ref(t) or D_quot(t)
rising over at least four consecutive completed t. H-bounded: D_quot constant
on the last three completed t. Q-SND: union equality by count on cells where
D_quot == N_ref; else report the slack and leave point-level soundness to a
successor extractor. Q-COMPL: P1 holds everywhere. Any P1/P3/P5 exception stops
the reading of its ladder. Point-level extraction is out of scope and named as
the remaining acceptance piece.

## Blockers

S3 checkpoint push: this session has no AWS profile, no CHECKPOINT_UPLOAD_TOKEN
and no token file, so `scripts/checkpoint.sh push` cannot upload (recorded).
The run is a local deterministic development check on public toy curves, not an
isolab benchmark, so there is no leaderboard row and no bench.record. m = 4 at
larger t may exceed this host; the isolab-eks route needs an AWS identity this
session lacks.
