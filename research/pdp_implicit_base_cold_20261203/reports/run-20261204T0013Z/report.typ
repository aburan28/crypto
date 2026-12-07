#set page(paper: "a4", margin: (x: 1.6cm, y: 1.6cm))
#set text(size: 9.5pt)
#align(center)[#text(size: 14pt, weight: "bold")[Run report: implicit Kummer base in the cold pkm-semaev path, run-20261204T0013Z]]

*Command.* `research/pdp_implicit_base_cold_20261203/run.sh` (frozen with the protocol), started 2026-12-04T00:13Z UTC; checker `pdp_implicit_base_check <run>` (frozen A1) and `pdp_implicit_base_check <run> --amended` (post-data amendment A1', labelled in `PROTOCOL.md`). Cold code commit `0b83732145`, cold binary SHA-256 `598b202a…0f15`, rustc 1.97.0, kernel 6.18.44. Host: one cloud container, 4 vCPU, shared; each process pinned to CPU 0 with `taskset`, 4 GiB address-space limit, 30 s timeout. Isolation: none earned (local development check, not isolab, no A/A arm); wall time and RSS are diagnostics only.

*Arms.* E: explicit V list and V rank map (current cold path). I: `base=implicit`, empty stub base, decoder by membership $(x/g)^n = 1$ and bit-extracted exponent label. Same spec otherwise: F4, max_nnz $10^6$, 250 ms budget, descent 1, grid crossover 0.

*Workloads.* Panel S (set-up only, m = 4 balanced projective): p = 769 t = 2..8, p = 12289 t = 2..12, p = 65537 t = 2..16. P1/P2: m = 4 balanced, p ∈ {769, 12289}, t ∈ {2, 3}, k = 1..32 plus the fixed scalar. P3: m = 2 chain, p = 12289, t = 2..8, k = 1..16. P4: m = 3 chain, p = 769, t = 2..4, k = 1..16. No random streams; seed manifest empty; no rerolls.

*Requested and completed.* 650 processes requested (325 per arm), 650 completed, 0 process timeouts (30 s limit). 2 nonzero exits, both p = 65537 t = 16 set-up, same message in both arms: "66 tower variables including projective selectors; the engine takes 1 to 64". Raw records: `runs/run-20261204T0013Z/cases/` (1300 files, `SHA256SUMS`), `manifest.tsv`, `flow.tsv`; summaries `summary.json` (frozen) and `summary_amended_a1.json`.

== Checks (measured; producer-run, [pcc:unverified])

#table(columns: (auto, 1fr, 1fr), inset: 4pt,
  [*criterion*], [*frozen checker*], [*amended A1'*],
  [A1 parity], [fail: 61 exceptions, all `grid_assisted → grid_assisted`], [pass: 0 exceptions],
  [A2 truth], [pass, 0], [pass, 0],
  [A3 no $2^t$ term], [pass, lists and maps 0], [pass, lists and maps 0],
)

The 61 frozen exceptions are attempts where `pkm_grid_fp_mults_uncharged` was nonzero in both arms; that counter also carries basis-descent extraction products. The implicit arm's grid refusal counter is 0 in all 325 attempts, so neither arm entered the grid. Kill criterion (a cold step other than the grid needs the list): not met.

== Set-up ladder (panel S, p = 65537; counted field products, exact)

#table(columns: 8, inset: 3.5pt, align: right,
  [*t*], [*E products*], [*E base points*], [*E Legendre / sqrt*], [*I products*], [*I trials / table*], [*I list+map*], [*RSS KiB E / I*],
  [2], [7], [2], [4 / 1], [95], [2 / 2], [0], [3372 / 3372],
  [4], [36], [8], [16 / 4], [97], [2 / 4], [0], [3408 / 3492],
  [8], [1,498], [276], [256 / 138], [101], [2 / 8], [0], [3540 / 3420],
  [12], [30,928], [4,128], [4,096 / 2,064], [105], [2 / 12], [0], [4068 / 3444],
  [15], [293,984], [32,652], [32,768 / 16,326], [108], [2 / 15], [0], [10164 / 3380],
)

Least-squares slope of log2(set-up products) per unit t, computed by the native checker over every completed S cell: E 1.122 / 1.131 / 1.179, I 0.014 / 0.007 / 0.014 for p = 769 / 12289 / 65537 (7 / 11 / 14 cells).

#figure(image("setup_ladder.svg", width: 100%), caption: [run-20261204T0013Z. Left: counted cold set-up field products per attempt against tower height t, one process per cell, exact counts (no spread: deterministic). Right: implicit decoder field products per attempt inside the attempt, largest and mean over the targets of each P group (16 or 32 targets); a group whose attempts never queried the decoder is drawn at 1 on the log axis. Source: `plot_setup.py` reading `summary_amended_a1.json`.])

== Parity classes (identical in both arms in every group)

#table(columns: 6, inset: 3.5pt, align: (left, right, right, right, right, right),
  [*group*], [*targets*], [*none*], [*relation*], [*censored relation*], [*censored*],
  [p769 t2 m4 balanced], [33], [32], [1], [0], [0],
  [p769 t3 m4 balanced], [33], [0], [0], [13], [20],
  [p12289 t2 m4 balanced], [33], [33], [0], [0], [0],
  [p12289 t3 m4 balanced], [33], [0], [0], [4], [29],
  [p12289 m2 chain t2..5], [64], [64], [0], [0], [0],
  [p12289 m2 chain t6], [16], [14], [2], [0], [0],
  [p12289 m2 chain t7], [16], [0], [0], [9], [7],
  [p12289 m2 chain t8], [16], [0], [0], [15], [1],
  [p769 m3 chain t2], [16], [15], [1], [0], [0],
  [p769 m3 chain t3], [16], [13], [3], [0], [0],
  [p769 m3 chain t4], [16], [0], [0], [13], [3],
)

Censoring reasons are not part of the class. In one pair (p12289 m2 chain t7, k = 10) E stopped on the 250 ms wall budget at degree 5 and I on the max_nnz guard; both are `censored`. Attempts with the oversize flag: 113 E, 114 I.

All 61 relations: same leaf abscissas and signed points in both arms, implicit labels equal to an independent linear search in the explicit list, witnesses re-add to the target under the group law, and every one lies in the exhaustive reachable set.

*Missing data.* No S3 resume checkpoint and no benchmark record (no AWS profile or upload token in this session); no independent validator, replay certificate or matched rho reference, so no benchmark or leaderboard row. research-kb unavailable. Interpretation: `RESULTS.md`.
