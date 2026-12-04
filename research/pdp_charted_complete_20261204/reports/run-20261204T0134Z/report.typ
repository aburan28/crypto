#set page(paper: "a4", margin: (x: 1.6cm, y: 1.6cm))
#set text(size: 9.5pt)
#align(center)[#text(size: 14pt, weight: "bold")[Run report: charted signed pair-lift systems under complete count-bounded F4, run-20261204T0134Z]]

*Command.* `research/pdp_charted_complete_20261204/run.sh` (frozen with the protocol `84bdafa6ff`), started 2026-12-04T01:34:21Z UTC, finished 04:59:31Z; checker `pdp_charted_check <run>` writes `summary.json`. Harness commit `23e6a9691b`, binary SHA-256 `c0b4be4826…58ca`, rustc 1.97.0, kernel 6.18.44. Host: one cloud container, 4 vCPU, 15 GB; two slots, each pinned to one CPU with `taskset`, 7 GiB address-space limit (`prlimit`), 3600 s wall each. Isolation: none earned (local development check, not isolab, no A/A arm); wall time and RSS are diagnostics only. `[pcc:unverified]`

*Systems.* Each chart of the one-sided signed pair lift as its own tower system: G (generic, with the inverse `h(u − x1) = 1` and the free variables), C (collision, `u = x1` and the doubling equation), I (identity, `x2 = x1`). One complete `f4_tower` call per chart and target, no deadline, counted bounds only: degree cap 32, `max_nnz` 4·10^8, `max_dense` 8·10^8.

*Workloads.* m = 2 at p = 12289, t = 2..10; m = 3 and m = 4 at p ∈ {769, 12289}, t = 2..7 (m = 3) and 2..5 (m = 4); charts G, C, (I for m ≥ 3). Targets k = 1..8 and planted positive controls per chart. No random streams; seed manifest empty; no rerolls.

*Requested and completed.* 777 manifest rows, 698 F4 cases run (79 skipped by the per-target stop rule: a target that ends oversize, at the degree cap, or killed ends its cell's remaining targets and every higher t of that ladder). 0 wall-limit kills, 0 memory kills. Raw records: `runs/run-20261204T0134Z/cases/` (698 files, `SHA256SUMS`), `manifest.tsv`; summary `summary.json`.

== Controls (measured; producer-run, [pcc:unverified])

#table(columns: (auto, auto, auto), inset: 4pt,
  [*control*], [*checked*], [*exceptions*],
  [C1 formulation (reference relation vanishes on its chart system)], [6,637 relation points], [0],
  [C2 decision soundness (a refuted chart has no rational relation)], [525 refutations], [0],
  [C3 positive controls (planted chart consistent and found)], [51 planted], [0],
)

The checker recomputes every target's rational relations by brute force over all m-tuples of signed base points with its own field and group arithmetic, independent of `f4_tower` and of the harness reference. Total exceptions: 0. Consistent with no rational relation: 0.

== Solving degree D(t) per chart (max over a cell's complete runs; both primes agree)

#table(columns: 10, inset: 3.2pt, align: right,
  [*t*], [*m2 G*], [*m2 C*], [*m3 G*], [*m3 C*], [*m3 I*], [*m4 G*], [*m4 C*], [*m4 I*], [],
  [2], [3], [2], [5], [4], [2], [5], [4], [4], [],
  [3], [4], [2], [5], [4], [2], [6], [4], [4], [],
  [4], [4], [2], [6], [4], [2], [cens], [4], [4], [],
  [5], [4], [2], [6], [4], [2], [—], [4/5], [4], [],
  [6], [4], [2], [cens], [4], [2], [—], [—], [—], [],
  [7], [5], [2], [—], [4], [2], [—], [—], [—], [],
  [8], [5], [3], [—], [—], [—], [—], [—], [—], [],
  [9], [5], [3], [—], [—], [—], [—], [—], [—], [],
  [10], [5], [3], [—], [—], [—], [—], [—], [—], [],
)

Generic charts climb (m = 3 G 5→6, m = 4 G 5→6), their collision and identity siblings stay flat (I: 2 at m = 3, 4 at m = 4; C: 4). "cens" is the first censored t; higher t are skipped.

#figure(image("ladder.svg", width: 100%), caption: [run-20261204T0134Z. Left: max solving degree D against tower height t, one line per (m, chart, p); x marks the first t that did not complete. Right: log2 of the largest F4 multiply-adds over a cell's targets. Exact counts, deterministic (no spread). Source: `plot_ladder.py` reading `summary.json`.])

== Censoring and decision

Both binding ladders stop on the counted `max_dense` guard with the deadline unset (m = 3 G t = 6: 8.1·10^8 dense entries planned at degree 6, 304 s, 4.0 GiB; m = 4 G t = 4: 1.62·10^9 at degree 7, 5 s): the stop is a function of the system and the bound, and replays identically. No case hit the 3600 s wall or the 7 GiB limit. Decision from the frozen rules: *inconclusive at the sizes reached* — kill (H2) not met (m = 3 G rises twice in four steps, not every step; m = 4 G completes only two t), continue (H1) not met (m = 3 G ends 5, 6, 6, not constant). The staircase cannot separate o(t / log t) from Θ(t) at t ≤ 6.

*Missing data.* No S3 resume checkpoint and no benchmark record (no AWS profile or upload token); no independent validator, replay certificate or matched rho reference, so no benchmark or leaderboard row. research-kb unavailable. Interpretation: `RESULTS.md`.
