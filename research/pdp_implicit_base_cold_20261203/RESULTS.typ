#set page(paper: "a4", margin: (x: 1.5cm, y: 1.5cm))
#set text(size: 9pt)
#set table(inset: 3pt)
#show table: set text(size: 7.5pt)
= Results: implicit Kummer factor base in the cold pkm-semaev PDP path
<results-implicit-kummer-factor-base-in-the-cold-pkm-semaev-pdp-path>
Run `run-20261204T0013Z`, 2026-12-04. Protocol:
#link("PROTOCOL.md")[`PROTOCOL.md`] (frozen at `8a9a3e8fef`, post-data
amendment A1\' appended and labelled). Workspace goal \"PDP admission
gate\", item PDP-gate 1 (`implicit-kummer-labels` in
`docs/decompositions/ecdlp-ic`). Every number below is read from the
native checker\'s output; the whole result is `[pcc:unverified]`
(producer-run, local, no independent validator yet).

== Answer
<answer>
- #strong[Cold set-up no longer builds the base] `[pcc:unverified]`.
  With `base=implicit` the attempt builds no V list, no V rank map and
  no base points: every list and map entry is 0 in all 32 implicit
  set-up cells. The counted set-up products are 95 to 108 at p \= 65537
  for t \= 2..15 (root trials 2, table 2..15 entries), against 7 to
  293,984 for the explicit arm, which also spends 4 to 32,768 Legendre
  symbols and 1 to 16,326 square roots on its base. Least-squares slope
  of log2(set-up products) per unit t: explicit 1.122 / 1.131 / 1.179,
  implicit 0.014 / 0.007 / 0.014 (p \= 769 / 12289 / 65537).
- #strong[Same attempts, same relations] `[pcc:unverified]`. Over 325
  paired attempts (panels P1–P4 and S) the implicit arm returned the
  same class as the explicit arm on every target, the same leaf
  abscissas and signed points on all 61 relations, labels equal to an
  independent linear search in the explicit list, and witnesses that
  re-add to the target under the group law. No relation is outside the
  exhaustive reachable set (A2), and every F4-decided \"none\" agrees
  with it.
- #strong[Kill criterion not met.] No cold step other than the grid
  fallback (E7) needed the list: the implicit arm ran every cell with an
  empty stub base and the grid refused 0 times.
- #strong[Not answered here:] relation rate, rank, a bounded solver, or
  any p^(o(1)) per-attempt statement. The censoring the goal names is
  still there, and this run shows where (below).

== Acceptance
<acceptance>
#align(center)[#table(
  columns: 3,
  align: (col, row) => (auto,auto,auto,).at(col),
  inset: 6pt,
  [criterion], [frozen checker (`summary.json`)], [amended A1\'
  (`summary_amended_a1.json`)],
  [A1 parity],
  [#strong[fail]: 61 exceptions, all `grid_assisted → grid_assisted`],
  [#strong[pass]: 0 exceptions],
  [A2 truth],
  [pass, 0 exceptions],
  [pass, 0 exceptions],
  [A3 no 2^t term],
  [pass, lists and maps 0],
  [pass, lists and maps 0],
)
]

The frozen A1 failure is a checker misclassification, not a parity
failure, and is reported as the frozen result. The frozen checker read
`pkm_grid_fp_mults_uncharged > 0` as grid use, but that counter also
carries the basis-descent extraction products, so 61 attempts that
returned a relation by descent from a censored F4 run were called
`grid_assisted` in #strong[both] arms. The implicit arm refuses the grid
and counts each refusal; the count is 0 in all 325 implicit attempts,
and both arms run the same path up to that call, so neither arm entered
the grid. A1\' (labelled post-data amendment, checker flag `--amended`)
reads grid use from that refusal counter and names these attempts
`censored_relation`. Running the current checker without the flag
reproduces `summary.json` exactly.

== Set-up ladder (panel S, m \= 4 balanced projective, p \= 65537)
<set-up-ladder-panel-s-m--4-balanced-projective-p--65537>
#align(center)[#table(
  columns: 8,
  align: (col, row) => (right,right,right,right,right,right,right,right,).at(col),
  inset: 6pt,
  [t], [explicit set-up products], [explicit base points], [explicit
  Legendre / sqrt], [implicit set-up products], [implicit root trials /
  table], [implicit list+map entries], [peak RSS KiB E / I],
  [2],
  [7],
  [2],
  [4 / 1],
  [95],
  [2 / 2],
  [0],
  [3372 / 3372],
  [4],
  [36],
  [8],
  [16 / 4],
  [97],
  [2 / 4],
  [0],
  [3408 / 3492],
  [8],
  [1,498],
  [276],
  [256 / 138],
  [101],
  [2 / 8],
  [0],
  [3540 / 3420],
  [12],
  [30,928],
  [4,128],
  [4,096 / 2,064],
  [105],
  [2 / 12],
  [0],
  [4068 / 3444],
  [15],
  [293,984],
  [32,652],
  [32,768 / 16,326],
  [108],
  [2 / 15],
  [0],
  [10164 / 3380],
)
]

t \= 16 errors in both arms with the same message (\"66 tower variables
including projective selectors; the engine takes 1 to 64\"): the m \= 4
tower at t \= 16 exceeds the engine\'s variable limit. That is an engine
bound, not a base bound, and it is recorded, not hidden. Wall time and
RSS are local diagnostics only.

#image("reports/run-20261204T0013Z/setup_ladder.png")

== Parity classes (both arms identical in every group)
<parity-classes-both-arms-identical-in-every-group>
#align(center)[#table(
  columns: 6,
  align: (col, row) => (auto,right,right,right,right,right,).at(col),
  inset: 6pt,
  [group], [targets], [none], [relation], [censored\_relation],
  [censored],
  [p769 t2 m4 balanced],
  [32 + fixed],
  [32],
  [1],
  [0],
  [0],
  [p769 t3 m4 balanced],
  [32 + fixed],
  [0],
  [0],
  [13],
  [20],
  [p12289 t2 m4 balanced],
  [32 + fixed],
  [33],
  [0],
  [0],
  [0],
  [p12289 t3 m4 balanced],
  [32 + fixed],
  [0],
  [0],
  [4],
  [29],
  [p12289 m2 chain t2..5],
  [4 × 16],
  [64],
  [0],
  [0],
  [0],
  [p12289 m2 chain t6],
  [16],
  [14],
  [2],
  [0],
  [0],
  [p12289 m2 chain t7],
  [16],
  [0],
  [0],
  [9],
  [7],
  [p12289 m2 chain t8],
  [16],
  [0],
  [0],
  [15],
  [1],
  [p769 m3 chain t2],
  [16],
  [15],
  [1],
  [0],
  [0],
  [p769 m3 chain t3],
  [16],
  [13],
  [3],
  [0],
  [0],
  [p769 m3 chain t4],
  [16],
  [0],
  [0],
  [13],
  [3],
)
]

== Implicit decoding inside the attempt
<implicit-decoding-inside-the-attempt>
The decoder does no set-up work proportional to 2^t, but each rank query
costs O(t²) products where the explicit arm does one hash lookup.
Largest per-attempt decoder products / largest per-attempt rank queries
over the targets of a group: p769 t3 m4 balanced 256,356 / 29,980;
p12289 t3 m4 balanced 209,950 / 24,676; p12289 m2 chain t8 22,676 / 744;
p769 m3 chain t4 109,547 / 8,446 (`implicit_decoder_per_group` in the
amended summary). The query count comes from the carrier checks of the
balanced tree and the chain, not from the base, so whether the whole
attempt is p^(o(1)) depends on bounding the solver and its branch
enumeration (PDP-gate 2), not on the base.

== Observations for the next item
<observations-for-the-next-item>
- Censoring starts at m \= 4 t \= 3 and, for the m \= 2 chain, at t \= 7
  with max\_nnz 10^6 and the 250 ms budget. 54 of the 61 relations came
  from partial-basis descent on a censored F4 run. A bounded complete
  solver (PDP-gate 2) is the next binding piece; the base is no longer
  on the cold path.
- No relation was found by the explicit arm that the implicit arm
  missed, so removing the list did not cost relations on this panel.
- The censoring reason can differ inside a matched class because the 250
  ms budget is wall time: in p12289 m2 chain t7, k \= 10, the explicit
  attempt stopped on the budget at degree 5 and the implicit one on the
  max\_nnz guard (oversize flags: 113 explicit, 114 implicit attempts).
  A bounded solver should censor on counted work, not wall time, so that
  its outcome is replayable.

== Non-claims and blockers
<non-claims-and-blockers>
- No relation rate, rank, solver, p^(o(1)) or comparison against Pollard
  rho. No benchmark row, no leaderboard row: the validation gate needs a
  replay certificate, a validator report and a matched rho reference,
  none of which this count check produces.
- Local deterministic count check (a local development check, not an
  isolab benchmark); no random streams, seed manifest empty.
- Resume checkpoint: `scripts/checkpoint.sh push` failed (no AWS
  profile, no upload token), so the resume note is
  #link("RESUME.md")[`RESUME.md`] in this directory. Benchmark record:
  not written, because S3 is unreachable from this session and this is
  not a benchmark launcher run.
- research-kb: unavailable in this session (no MCP tool;
  `scripts/research-kb` has no executable). Sources checked are listed
  in the protocol.

== Provenance
<provenance>
Cold code `0b83732145` (unchanged in `src/`, `Cargo.toml`,
`native_cold.rs`, `run.sh` up to the commit that adds this file); cold
binary SHA-256
`598b202a1b3f5afc985cb9a0c7bc60890e6741512223a610eb08122ded7a0f15`;
rustc 1.97.0. The manifest\'s `source_dirty 1` counts the run\'s own
output directory, which did not yet exist in Git. 650 processes, 2
nonzero exits (the two t \= 16 engine-limit errors), `SHA256SUMS` over
all 1300 case files.

Reproduce:

```sh
cargo build --release --example pdp_implicit_base_cold --example pdp_implicit_base_check
research/pdp_implicit_base_cold_20261203/run.sh \
  target/release/examples/pdp_implicit_base_cold \
  research/pdp_implicit_base_cold_20261203/runs/run-<UTC>
target/release/examples/pdp_implicit_base_check <run>             # frozen A1
target/release/examples/pdp_implicit_base_check <run> --amended   # A1'
cargo test --release --lib implicit_kummer_rank_matches_explicit_v_list
```

Run report and its PDF:
#link("reports/run-20261204T0013Z/")[`reports/run-20261204T0013Z/`].
This file as PDF: #link("RESULTS.pdf")[`RESULTS.pdf`] (pandoc to Typst,
`RESULTS.typ`).
