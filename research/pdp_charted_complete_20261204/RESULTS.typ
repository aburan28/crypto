#set page(paper: "a4", margin: (x: 1.5cm, y: 1.5cm))
#set text(size: 9pt)
#set table(inset: 3pt)
#show table: set text(size: 7pt)
= Results: charted signed pair-lift systems under complete,
count-bounded F4
<results-charted-signed-pair-lift-systems-under-complete-count-bounded-f4>
Run `run-20261204T0134Z`, 2026-12-04. Protocol:
#link("PROTOCOL.md")[`PROTOCOL.md`] (frozen at `84bdafa6ff`, before any
code or data). Workspace goal "PDP admission gate", item PDP-gate 2
(`solver.completeness.charted-complete-bounded` in
`docs/decompositions/ecdlp-ic`). Every number below is read from the
native checker’s output; the whole result is `[pcc:unverified]`
(producer-run, local, no independent validator yet).

== Answer
<answer>
- #strong[The generic chart is the binding system; its collision and
  identity siblings stay flat] `[pcc:unverified]`. The solving degree D
  of the two non-generic charts is constant across the whole completed
  ladder: the identity chart I has D \= 2 at m \= 3 (t \= 2..7) and D \=
  4 at m \= 4 (t \= 2..5), and the collision chart C has D \= 4 at m \=
  3 (t \= 2..7) and D \= 4 at m \= 4 (t \= 2..5 at p \= 12289); the
  generic chart G is where D grows (below). The inverse `h(u − x1) = 1`
  and the extra free variables live only on G, which matches the
  geometry.
- #strong[On the generic chart D climbs, sub-linearly at the sizes
  reached] `[pcc:unverified]`. Both primes agree: m \= 3 G has D \= 5,
  5, 6, 6 for t \= 2, 3, 4, 5 (t \= 6 censored); m \= 4 G has D \= 5, 6
  for t \= 2, 3 (t \= 4 censored); m \= 2 G (the one ladder that reaches
  t \= 10) has D \= 3, 4, 4, 4, 4, 5, 5, 5, 5 for t \= 2..10 — a
  staircase, not one step per t.
- #strong[Decision: inconclusive at the sizes reached]
  `[pcc:unverified]`. The kill rule (H2: D up by at least 1 at every
  step over at least four consecutive completed t on an m \= 3 or m \= 4
  G ladder) is not met — m \= 3 G rises twice in four steps, m \= 4 G
  completes only two t. The continue rule (H1: D constant over the last
  three completed t of an m \= 3 or m \= 4 G ladder) is not met either —
  m \= 3 G ends 5, 6, 6. The staircase is consistent with either o(t /
  log t) or Θ(t); the ladder is censored (by counted work, not wall
  time) before it can separate them.
- #strong[Not answered here:] the union-of-charts equality against the
  exhaustive reference by solution extraction (phase 2), any relation
  rate, rank, p^{o(1)} statement, or comparison against Pollard rho.
  Phase 1 measures D(t) and counted work under complete, replayable
  solves; it cannot meet the decomposition’s full acceptance alone.

== Controls (independent brute-force reference, native checker)
<controls-independent-brute-force-reference-native-checker>
#align(center)[#table(
  columns: 3,
  align: (col, row) => (auto,right,right,).at(col),
  inset: 6pt,
  [control], [checked], [exceptions],
  [C1 formulation (every reference relation vanishes on its chart’s
  system, `TowerRing::eval`)],
  [6,637 relation points],
  [#strong[0]],
  [C2 decision soundness (a chart F4 refutes has no rational relation)],
  [525 refutations],
  [#strong[0]],
  [C3 positive controls (each planted target’s chart is consistent and
  found)],
  [51 planted targets],
  [#strong[0]],
  [charts consistent with no rational relation (reported, not a
  failure)],
  [—],
  [0],
)
]

698 F4 cases over 777 manifest rows (79 skipped by the per-target stop
rule). The checker recomputes every target’s rational relations by brute
force over all m-tuples of signed base points, with its own field and
group arithmetic, independent of `f4_tower` and of the harness’s
meet-in-the-middle reference. Total exceptions: #strong[0].

== Solving-degree ladders (max D over a cell’s complete runs; both
primes)
<solving-degree-ladders-max-d-over-a-cells-complete-runs-both-primes>
#align(center)[#table(
  columns: 9,
  align: (col, row) => (auto,auto,auto,auto,auto,auto,auto,auto,auto,).at(col),
  inset: 6pt,
  [chart], [m \= 2 G], [m \= 2 C], [m \= 3 G], [m \= 3 C], [m \= 3 I],
  [m \= 4 G], [m \= 4 C], [m \= 4 I],
  [t \= 2],
  [3],
  [2],
  [5],
  [4],
  [2],
  [5],
  [4],
  [4],
  [t \= 3],
  [4],
  [2],
  [5],
  [4],
  [2],
  [6],
  [4],
  [4],
  [t \= 4],
  [4],
  [2],
  [6],
  [4],
  [2],
  [#strong[cens]],
  [4],
  [4],
  [t \= 5],
  [4],
  [2],
  [6],
  [4],
  [2],
  [—],
  [4/5],
  [4],
  [t \= 6],
  [4],
  [2],
  [#strong[cens]],
  [4],
  [2],
  [—],
  [—],
  [—],
  [t \= 7],
  [5],
  [2],
  [—],
  [4],
  [2],
  [—],
  [—],
  [—],
  [t \= 8],
  [5],
  [3],
  [—],
  [—],
  [—],
  [—],
  [—],
  [—],
  [t \= 9],
  [5],
  [3],
  [—],
  [—],
  [—],
  [—],
  [—],
  [—],
  [t \= 10],
  [5],
  [3],
  [—],
  [—],
  [—],
  [—],
  [—],
  [—],
)
]

m \= 2 is at p \= 12289 only; m \= 3 and m \= 4 ran at p ∈ {769, 12289}
and the two primes gave the same D at every completed cell (m \= 4 C
differs only at t \= 5: D \= 5 at p \= 769, D \= 4 at p \= 12289).
"cens" is the first censored t of a ladder (the higher t are then
skipped). Least-squares slope τ̂ of log2(max muladds) against t over the
completed t (the work exponent in B \= 2^t): m \= 2 G 3.11, m \= 2 C
0.64, m \= 3 G 6.32, m \= 3 C 4.08, m \= 3 I 0.43, m \= 4 G 7.6–8.1, m
\= 4 C 3.2–6.6, m \= 4 I 3.98. These are local fits over t ≤ 10 (m \= 2)
or t ≤ 5 (m \= 3, 4); constants dominate at these sizes, so τ̂ is
reported as distance, not a pass or fail.

#figure([#image("reports/run-20261204T0134Z/ladder.png")],
  caption: [
    D(t) per chart and counted work
  ]
)

== Censoring is by counted work, not wall time
<censoring-is-by-counted-work-not-wall-time>
Both binding-chart ladders stop on the frozen `max_dense` / `max_nnz`
guard, with the deadline unset, so the stop is a function of the system
and the bound alone and replays identically `[pcc:unverified]`:

#align(center)[#table(
  columns: 8,
  align: (col, row) => (auto,auto,right,right,right,right,right,right,).at(col),
  inset: 6pt,
  [cell], [stop], [D], [degree reached], [max nnz], [max dense entries],
  [wall (s)], [peak RSS],
  [m \= 3 G t \= 6 (p \= 769, plantG)],
  [oversize],
  [6],
  [6],
  [54,685,975],
  [807,522,158],
  [304],
  [~4.0 GiB],
  [m \= 4 G t \= 4 (p \= 769, plantG)],
  [oversize],
  [6],
  [7],
  [9,967,072],
  [1,621,176,254],
  [5],
  [~0.27 GiB],
)
]

Peak RSS over the whole run was 4.0 GiB (an m \= 3 G t \= 6 case), under
the 7 GiB per-process address-space limit: the counted guard, not the
host, ended the binding ladders. No case hit the 3600 s wall limit or
was killed. This is the replayable censoring PDP-gate 1 called for
(there the 250 ms wall budget made censored outcomes non-reproducible).

== Observations for the next item
<observations-for-the-next-item>
- The generic chart binds, and its D grows while C and I stay flat. A
  complete solver that treats the three charts separately pays its
  degree on G. Lowering G’s D (a different lift, a complete addition law
  — PDP-gate 3 — or a change of the free-variable set) is where the
  per-attempt exponent is decided.
- m \= 2 G reaches t \= 10 complete with D \= 5; its staircase (D rises
  at t \= 3, 7) and m \= 3 G’s (rises at t \= 4) are slow, but neither
  ladder is long enough past its last rise to call D bounded. A
  higher-memory host (the m \= 3 G t \= 6 case needs more than the 800
  M-entry `max_dense` guard allows under 7 GiB; m \= 4 G t \= 4 plans
  1.62·10^9 dense entries) would extend the binding ladders by one or
  two t and is the cheapest way to sharpen H1 vs H2.
- Phase 2 (solution extraction and union equality of the three charts
  against the exhaustive reference) is required before the
  decomposition’s acceptance can be read; it is a separate frozen
  protocol.

== Non-claims and blockers
<non-claims-and-blockers>
- No relation rate, rank, extraction, p^{o(1)} statement or comparison
  against Pollard rho. No benchmark row, no leaderboard row: the
  validation gate needs a replay certificate, a validator report and a
  matched rho reference, none of which this complete-solve count study
  produces.
- Local deterministic count study (a local development check, not an
  isolab benchmark); no random streams, seed manifest empty
  (`isogeny-labs/experiment-seeds/v1`).
- Resume checkpoint: `scripts/checkpoint.sh push` failed (no AWS
  profile, no upload token), so the resume note is
  #link("RESUME.md")[`RESUME.md`] in this directory. No benchmark record
  (S3 unreachable; this is not a benchmark launcher run).
- m \= 4 at t ≥ 4 and m \= 3 at t ≥ 6 exceed the 7 GiB / 800 M-entry
  bound on this 15 GB host; the ≥ 64 GB isolab-eks route needs an AWS
  identity this session does not have.
- research-kb: unavailable in this session (no MCP tool;
  `scripts/research-kb` has no executable). Sources checked are listed
  in the protocol.

== Provenance
<provenance>
Harness commit `23e6a9691b` (frozen protocol `84bdafa6ff`); checker and
harness binary SHA-256 `c0b4be4826…58ca`; rustc 1.97.0; kernel 6.18.44.
Run started 2026-12-04T01:34:21Z, finished 04:59:31Z; `source_dirty 0`
at launch. 777 manifest rows, 698 case files, `SHA256SUMS` over all of
them.

Reproduce:

```sh
cargo build --release --example pdp_charted_ladder --example pdp_charted_check
research/pdp_charted_complete_20261204/run.sh \
  target/release/examples/pdp_charted_ladder \
  research/pdp_charted_complete_20261204/runs/run-<UTC>
target/release/examples/pdp_charted_check <run dir>      # writes summary.json
```

Figure:
#link("reports/run-20261204T0134Z/")[`reports/run-20261204T0134Z/`].
This file as PDF: #link("RESULTS.pdf")[`RESULTS.pdf`] (pandoc to Typst,
`RESULTS.typ`).
