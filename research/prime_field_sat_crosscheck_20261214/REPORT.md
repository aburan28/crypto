# General-purpose SAT solvers on the frozen prime-field decomposition systems

Date 2026-12-14. Branch `opencode/prime-field-sat-crosscheck-20261214`, PR
#8312. Protocol: `PROTOCOL.md` (written before the timed runs, with amendment
1). Every number below is from this run and is the author's own
`[pcc:unverified]`.

## Result in one paragraph

On the 38 frozen systems, the five SAT solvers returned 69 verdicts and no
verdict on 121 runs (killed at the 1800 s limit); every verdict agrees with
the reference, and all 57 SAT witnesses were checked against the original
equations and the factor base `[pcc:unverified]`. The repository's own engine
`f4_fp::solve` decided 20 of the 24 `S₄` interval systems in at most 6.3 s and
did not finish the four `p = 65521` systems within 1800 s
`[pcc:unverified]`. On the `S₃` factor-base-6 systems (`k = 16..24` bits) no
solver except minisat, cryptominisat5 and kissat returned anything within the
limit, and only on the 16-bit cell `[pcc:unverified]`. This is a comparison on
toy systems; it does not rank the solvers against each other (their conflict
counts are not comparable) and draws no algorithmic conclusion.

## Protocol summary

- Systems (frozen public fixtures, no seed drawn): T = the repository's two
  `p = 17` controls; A = `S₃(x_R; X, Y)` with the degree-6 factor base of the
  a = −3 curves, targets `k = 1..4` at 16, 20 and 24 bits (12 systems); B = the
  L2b `S₄` interval-base cells, real arm, 24 systems at `p = 1021, 4093, 16381,
  65521` (`N = 10, 16, 25, 40`).
- Encoding: `examples/prime_field_sat_cnf.rs`; `k = bitlength(p)` bits per
  unknown, `x < p`, bit-level circuits for addition and multiplication mod
  `p`, Tseitin variables, structural hashing; polynomials from
  `semaev_prime_poly`. Sizes are in `manifest.jsonl` (26k clauses for the toy
  controls, 0.39M for the 16-bit `S₃` cell, 1.5M to 6.2M for family B).
- Solvers at default options and default seeds, one thread, one run each:
  cadical 2.1.3, kissat 4.0.3-2, cryptominisat5 5.11.21, minisat (Debian
  build), picosat 965; `timeout -k 10 1800`; at most 52 runs at once on a
  loaded 64-thread host (other sessions were building and running), so the
  wall times are contended and serve only as a practicality note.
- Reference verdicts: exhaustive enumeration of the factor base with the
  library polynomials, cross-checked against the repository records (family
  A: one decomposable target per cell, as recorded; family T: the planted and
  the complete-UNSAT controls; family B: solution counts equal to
  `f4_fp::solve` where it finished).

## Encoder check

`cargo test --release --example prime_field_sat_cnf`: 10 passed
(`encoder_tests.log`). Three defects were found and fixed before the timed
runs (dropped shifted-out bit, accumulator width, XOR-sharing sign); the last
one turned the toy SAT control UNSAT in a smoke run and is covered by a test.
At the SAT level, all five solvers return SAT on `toy_p17_sat` with a checked
witness and UNSAT on `toy_p17_unsat`, as the repository records.

## Table

Cells read `verdict; conflicts / decisions; wall time; correctness`. Conflicts
and decisions are the solver's own final statistics; on runs killed at the
limit they are the last values printed and are marked by the "no finish"
status. `n/a` = the solver printed no such count. The engine column is
`f4_fp::solve` from this run for family B; for families T and A the
repository's recorded result is given in the text below the table.

| system | reference (exhaustive count) | repository engine | cadical | kissat | cryptominisat5 | minisat | picosat |
|---|---|---|---|---|---|---|---|
| T sat | sat (3) | recorded aggregate, see text | SAT; 315 / 982; 0 s; agree | SAT; 170 / 599; 0 s; agree | SAT; 513 / 1065; 0 s; agree | SAT; 373 / 553; 0 s; agree | SAT; 365 / 8; 0 s; agree |
| T unsat | unsat (0) | recorded aggregate, see text | UNSAT; 1 / n/a; 0 s; agree | UNSAT; 1 / 0; 0 s; agree | UNSAT; 0 / 0; 0 s; agree | UNSAT; 0 / 0; 0 s; agree | UNSAT; 1 / 0; 0 s; agree |
| A b16_k01 | unsat (0) | recorded aggregate, see text | no finish (limit); 231339 / 269857; 1800 s; no verdict | no finish (limit); 138179 / 275440; 1800 s; no verdict | UNSAT; 222767 / 259559; 1742 s; agree | UNSAT; 225821 / 263207; 1499 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b16_k02 | sat (1) | recorded aggregate, see text | no finish (limit); 189992 / 227161; 1800 s; no verdict | SAT; 64096 / 159509; 968 s; agree | SAT; 223588 / 264889; 1751 s; agree | SAT; 221415 / 267392; 1545 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b16_k03 | unsat (0) | recorded aggregate, see text | no finish (limit); 152186 / 169007; 1800 s; no verdict | no finish (limit); 130791 / 287468; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | UNSAT; 205017 / 249149; 1618 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b16_k04 | unsat (0) | recorded aggregate, see text | no finish (limit); 208191 / 248283; 1800 s; no verdict | no finish (limit); 144904 / 352006; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | UNSAT; 183676 / 215918; 1596 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b20_k01 | unsat (0) | recorded aggregate, see text | no finish (limit); 89774 / 101435; 1800 s; no verdict | no finish (limit); 82256 / 209900; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b20_k02 | sat (1) | recorded aggregate, see text | no finish (limit); 82410 / 92709; 1800 s; no verdict | no finish (limit); 64158 / 176361; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b20_k03 | unsat (0) | recorded aggregate, see text | no finish (limit); 69467 / 78832; 1800 s; no verdict | no finish (limit); 64244 / 137095; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b20_k04 | unsat (0) | recorded aggregate, see text | no finish (limit); 82453 / 93460; 1800 s; no verdict | no finish (limit); 51664 / 127743; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b24_k01 | unsat (0) | recorded aggregate, see text | no finish (limit); 52908 / 68245; 1800 s; no verdict | no finish (limit); 39041 / 134017; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b24_k02 | sat (1) | recorded aggregate, see text | no finish (limit); 58080 / 83978; 1800 s; no verdict | no finish (limit); 46768 / 161056; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b24_k03 | unsat (0) | recorded aggregate, see text | no finish (limit); 55074 / 72422; 1800 s; no verdict | no finish (limit); 44105 / 157642; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| A b24_k04 | unsat (0) | recorded aggregate, see text | no finish (limit); 53664 / 71230; 1800 s; no verdict | no finish (limit); 35259 / 83127; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p1021_cs1_ts1 | sat (6) | sat (6 solutions, degree reached 18, 22485564 field ops, 0 s) | SAT; 3975 / 15703; 312 s; agree | SAT; 27937 / 142398; 316 s; agree | SAT; 25407 / 72229; 184 s; agree | SAT; 9856 / 26705; 88 s; agree | SAT; 29762 / 37052; 449 s; agree |
| B p1021_cs1_ts2 | sat (6) | sat (6 solutions, degree reached 18, 22482933 field ops, 0 s) | SAT; 12172 / 40240; 345 s; agree | SAT; 24926 / 133519; 366 s; agree | SAT; 15621 / 40974; 139 s; agree | SAT; 16557 / 32384; 92 s; agree | SAT; 26805 / 29153; 632 s; agree |
| B p1021_cs1_ts3 | sat (9) | sat (9 solutions, degree reached 18, 23412225 field ops, 0 s) | SAT; 19943 / 96373; 451 s; agree | SAT; 22801 / 119474; 375 s; agree | SAT; 18520 / 45146; 225 s; agree | SAT; 27985 / 111526; 96 s; agree | SAT; 22309 / 57917; 389 s; agree |
| B p1021_cs1_ts4 | sat (6) | sat (6 solutions, degree reached 18, 22464489 field ops, 0 s) | SAT; 25644 / 126441; 376 s; agree | SAT; 19622 / 61372; 335 s; agree | SAT; 9231 / 13752; 110 s; agree | SAT; 7125 / 11829; 51 s; agree | SAT; 33717 / 96159; 548 s; agree |
| B p1021_cs2_ts1 | sat (9) | sat (9 solutions, degree reached 18, 23238365 field ops, 0 s) | SAT; 9365 / 25060; 344 s; agree | SAT; 18909 / 77097; 451 s; agree | SAT; 17477 / 38993; 195 s; agree | SAT; 10707 / 27325; 126 s; agree | SAT; 20403 / 9604; 358 s; agree |
| B p1021_cs2_ts2 | sat (6) | sat (6 solutions, degree reached 18, 22489601 field ops, 0 s) | SAT; 36350 / 117612; 429 s; agree | SAT; 21597 / 97534; 506 s; agree | SAT; 24163 / 80370; 298 s; agree | SAT; 49086 / 205153; 148 s; agree | SAT; 3640 / 5629; 342 s; agree |
| B p1021_cs2_ts3 | sat (18) | sat (18 solutions, degree reached 18, 25460574 field ops, 0 s) | SAT; 2320 / 8410; 199 s; agree | SAT; 18552 / 90194; 341 s; agree | SAT; 4780 / 8974; 28 s; agree | SAT; 10928 / 27536; 74 s; agree | SAT; 1355 / 1472; 257 s; agree |
| B p1021_cs2_ts4 | sat (18) | sat (18 solutions, degree reached 18, 25487530 field ops, 0 s) | SAT; 2276 / 8474; 223 s; agree | SAT; 10223 / 26838; 204 s; agree | SAT; 12261 / 25754; 118 s; agree | SAT; 21841 / 44040; 81 s; agree | SAT; 1351 / 1468; 253 s; agree |
| B p4093_cs1_ts1 | unsat (0) | unsat (0 solutions, degree reached 24, 273850425 field ops, 0 s) | no finish (limit); 72803 / 240088; 1800 s; no verdict | no finish (limit); 35099 / 136289; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | UNSAT; 60949 / 271287; 1353 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs1_ts2 | sat (6) | sat (6 solutions, degree reached 24, 279282011 field ops, 0 s) | no finish (limit); 41858 / 191976; 1800 s; no verdict | no finish (limit); 32893 / 115404; 1800 s; no verdict | SAT; 92415 / 287339; 1725 s; agree | SAT; 62656 / 181967; 538 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs1_ts3 | unsat (0) | unsat (0 solutions, degree reached 24, 272668695 field ops, 0 s) | no finish (limit); 39137 / 92070; 1800 s; no verdict | no finish (limit); 35608 / 149517; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | UNSAT; 117435 / 603246; 1531 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs1_ts4 | unsat (0) | unsat (0 solutions, degree reached 24, 272710048 field ops, 0 s) | no finish (limit); 24174 / 92362; 1800 s; no verdict | no finish (limit); 60280 / 278912; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | UNSAT; 84381 / 429930; 1507 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs2_ts1 | sat (15) | sat (15 solutions, degree reached 24, 292453545 field ops, 0 s) | no finish (limit); 30506 / 77617; 1800 s; no verdict | no finish (limit); 32756 / 166554; 1800 s; no verdict | SAT; 41144 / 103907; 789 s; agree | SAT; 21101 / 28793; 373 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs2_ts2 | sat (6) | sat (6 solutions, degree reached 24, 279273995 field ops, 0 s) | no finish (limit); 3617 / 11513; 1801 s; no verdict | no finish (limit); 37 / 146; 1801 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | SAT; 25614 / 37378; 631 s; agree | no finish (limit); n/a / n/a; 1800 s; no verdict |
| B p4093_cs2_ts3 | sat (18) | sat (18 solutions, degree reached 24, 295118363 field ops, 0 s) | no finish (limit); 3532 / 11347; 1801 s; no verdict | no finish (limit); 29 / 138; 1801 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | SAT; 34856 / 135356; 263 s; agree | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p4093_cs2_ts4 | sat (3) | sat (3 solutions, degree reached 24, 276999717 field ops, 0 s) | no finish (limit); 3365 / 11188; 1801 s; no verdict | no finish (limit); 0 / 0; 1803 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | SAT; 37418 / 132716; 338 s; agree | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p16381_cs1_ts1 | unsat (0) | unsat (0 solutions, degree reached 33, 3895717109 field ops, 5 s) | no finish (limit); 3366 / 12355; 1801 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p16381_cs1_ts2 | sat (12) | sat (12 solutions, degree reached 33, 3972946540 field ops, 6 s) | no finish (limit); 3365 / 13036; 1801 s; no verdict | no finish (limit); 0 / 0; 1801 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | SAT; 110414 / 212383; 1368 s; agree | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p16381_cs1_ts3 | unsat (0) | unsat (0 solutions, degree reached 33, 3896063757 field ops, 5 s) | no finish (limit); 3365 / 12864; 1802 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p16381_cs1_ts4 | sat (9) | sat (9 solutions, degree reached 33, 3961934426 field ops, 6 s) | no finish (limit); 3365 / 12901; 1801 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | SAT; 132541 / 307514; 1486 s; agree | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p65521_cs1_ts1 | sat (3) | undetermined (1800 s budget; degree 48 reached) | no finish (limit); 2884 / 7971; 1802 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict |
| B p65521_cs1_ts2 | unsat (0) | undetermined (1800 s budget; degree 48 reached) | no finish (limit); 2877 / 7964; 1801 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1802 s; no verdict |
| B p65521_cs1_ts3 | sat (6) | undetermined (1800 s budget; degree 48 reached) | no finish (limit); 2896 / 7983; 1802 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict | no finish (limit); n/a / n/a; 1802 s; no verdict |
| B p65521_cs1_ts4 | sat (3) | undetermined (1800 s budget; degree 48 reached) | no finish (limit); 2821 / 7908; 1801 s; no verdict | no finish (limit); 0 / 0; 1802 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1800 s; no verdict | no finish (limit); n/a / n/a; 1801 s; no verdict |

Recorded results for the other two families, from the repository:

- Family A: `research/semaev_root_vs_groebner_20261012/results.json`
  (`examples/semaev_root_vs_groebner_bench.rs`): per size, 40 targets, 1
  decomposable, 39 refuted by `groebner_f4::buchberger` (basis `{1}`), total
  1.05 s, 1.15 s and 1.23 s for the 16, 20 and 24-bit cells, about 26–31 ms
  per target. The exhaustive reference here finds the same one decomposable
  target per cell (`k = 2`) and refutes the other 11 systems run.
- Family B, as recorded in
  `research/prime_field_leads_20261031/rerun_20261101/L2b/results/cells.csv`
  (msolve 0.6.5 F4, `-g 2 -v 2 -t 1`): all 24 cells `ok`, maximal step degree
  `N + 8` (18, 24, 33, 48), total rows 10 073 to 1 457 067. That file records
  no SAT/UNSAT verdict; the verdicts above come from the enumeration and
  `f4_fp::solve`. `f4_fp::solve` reached the same degree `N + 8` on the 20
  cells it finished (`engine/*.json`).

### Reads per family

| family | systems | runs | verdicts | agree | disagree | no verdict |
|---|---:|---:|---:|---:|---:|---:|
| T (p = 17 controls) | 2 | 10 | 10 | 10 | 0 | 0 |
| B (`S₄`, interval base) | 24 | 120 | 52 | 52 | 0 | 68 |
| A (`S₃`, factor base 6) | 12 | 60 | 7 | 7 | 0 | 53 |
| all | 38 | 190 | 69 | 69 | 0 | 121 |

Per solver (verdicts returned / runs): cadical 10/38, kissat 11/38,
cryptominisat5 14/38, minisat 24/38, picosat 10/38. On family B minisat
returned a verdict on every `p = 1021` and `p = 4093` system and on two of the
four `p = 16381` systems; no solver returned a verdict on any `p = 65521`
system `[pcc:unverified]`.

## What was not attempted

- The PKM Kummer-tower cells of
  `research/notes/index-calculus/PRIME_FIELD_IC_CLOSURE_20261112.md`
  section 4: their systems are not committed as files, only the Python
  generator and an index of hashes.
- The other 108 family-A targets: no solver finished a 16-bit refuted system
  in a 120 s smoke run, so the cell was cut to 12 systems (amendment 1).
- Proof logging (`--proof`) and XOR-aware input for cryptominisat: the
  protocol fixed one plain CNF per system.
- Isolated timing (AGENTS.md §10), an `ecbench` session, a `bench.record/v1`
  record with raw data in S3, a `benchmarks/` entry and a dashboard update:
  `aws sts get-caller-identity` reports "Unable to locate credentials" on
  this host, so nothing can be uploaded, and the host ran other sessions'
  builds throughout. The wall times here are contended practicality notes,
  not measurements. These repository requirements stay open for this study.

## Files

- `PROTOCOL.md`, `run.sh`, `manifest.jsonl` (systems, sizes, CNF SHA-256,
  reference verdicts), `results.tsv` (one row per run), `engine/*.json`
  (`f4_fp::solve` on family B), `encoder_tests.log`.
- Raw solver output: `runs_rest.tar.xz` (families T and A, and family B at
  `p ≥ 4093`), `runs_p1021x.tar.xz` and `runs_p1021y.tar.xz` (family B at
  `p = 1021`, split by solver to stay under the 10 MiB limit); SHA-256 in
  `runs.tar.xz.sha256`. Each extracts to a `runs/` directory holding
  `<system>.<solver>.log`, `.time`, `.rc` and, for SAT runs, the
  checker's output file for that run.
- CNF files are not committed (up to 136 MB each); the two toy ones are
  (`toy_p17_*.cnf`, `toy_cnfs.sha256`). Every CNF is rebuilt by
  `prime_field_sat_cnf cnf <system> <out.cnf>` and hashes to the value in
  `manifest.jsonl`.
- `status_grid.svg`, `.png`, `.pdf`: one cell per run, drawn by
  `prime_field_sat_cnf chart results.tsv status_grid.svg`.

Reproduce: `cargo build --release --example prime_field_sat_cnf`;
`bash run.sh target/release/examples/prime_field_sat_cnf <dir> 52`;
`prime_field_sat_cnf collect <dir>/manifest.jsonl <dir>/runs results.tsv`.

## Next step

Give the encoder the tower systems (parse the committed generator's output
into the same polynomial form) and rerun the five solvers on the `m = 4`,
`t = 1, 2` cells at `p = 40961`, the smallest cells the closure note froze.
