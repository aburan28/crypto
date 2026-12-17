# Prime-field point-decomposition systems in SAT solvers: three multiplication encodings

**Date:** 2026-12-16. Branch `opencode/prime-field-sat-encoding-variants-20261215`, PR #8436.
Protocol: [`PROTOCOL.md`](PROTOCOL.md), written before the timed runs. Every number is
the author's own `[pcc:unverified]`.

## Question

PR #8312 encoded 38 frozen prime-field point-decomposition systems for SAT and
ran five solvers: 69 of 190 runs returned a verdict within 1800 s, all correct.
This run asks whether the way field multiplication is encoded is what limits
the solvers. The same 38 systems were encoded three ways and run on two
solvers, `minisat` and `kissat`, one thread each, 1800 s per run: 228 runs.

## Result

The encoding does not change the picture. [pcc:unverified]

| Encoding | Solver | Runs | SAT | UNSAT | Runs with a verdict | No finish within 1800 s | Total solver wall (s) |
|:--|:--|--:|--:|--:|--:|--:|--:|
| baseline (the PR #8312 encoding) | `kissat` | 38 | 11 | 1 | 12 | 26 | 48145 |
| baseline (the PR #8312 encoding) | `minisat` | 38 | 16 | 7 | 23 | 15 | 31185 |
| full product, then reduction | `kissat` | 38 | 17 | 1 | 18 | 20 | 42474 |
| full product, then reduction | `minisat` | 38 | 16 | 7 | 23 | 15 | 32051 |
| carry-save sum, then reduction | `kissat` | 38 | 12 | 3 | 15 | 23 | 47476 |
| carry-save sum, then reduction | `minisat` | 38 | 15 | 7 | 22 | 16 | 33069 |

- Runs with a verdict, all solvers: **35** with the baseline
  encoding, **41** with the full-product encoding and
  **37** with the carry-save encoding, out of 76 per encoding.
  The differences are a few runs and go in both directions.
- `minisat` returns the same number of verdicts under all three encodings
  (23 of 38). `kissat` changes from 12 to 18 to 15 of 38.
- Every run that returned a verdict agrees with the verdict PR #8312
  established for that system (109 comparisons against its 24 systems with a
  verdict, 0 disagreements), and every satisfying assignment `minisat`
  reported was checked against the system's own equations (87 of 87).
- 115 of the 228 runs did not finish within 1800 s.
- The repository's Gröbner engine `f4_fp::solve` decided 20 of the 24
  four-point interval systems of family B in at most 6.3 s each (PR #8312);
  on the same family the SAT solvers here returned a verdict on 68 of 144 runs.

| Family | Encoding | Solver | Runs with a verdict | No finish |
|:--|:--|:--|--:|--:|
| A | baseline (the PR #8312 encoding) | `kissat` | 1 | 11 |
| A | baseline (the PR #8312 encoding) | `minisat` | 4 | 8 |
| A | full product, then reduction | `kissat` | 3 | 9 |
| A | full product, then reduction | `minisat` | 4 | 8 |
| A | carry-save sum, then reduction | `kissat` | 5 | 7 |
| A | carry-save sum, then reduction | `minisat` | 4 | 8 |
| B | baseline (the PR #8312 encoding) | `kissat` | 9 | 15 |
| B | baseline (the PR #8312 encoding) | `minisat` | 17 | 7 |
| B | full product, then reduction | `kissat` | 13 | 11 |
| B | full product, then reduction | `minisat` | 17 | 7 |
| B | carry-save sum, then reduction | `kissat` | 8 | 16 |
| B | carry-save sum, then reduction | `minisat` | 16 | 8 |
| T | baseline (the PR #8312 encoding) | `kissat` | 2 | 0 |
| T | baseline (the PR #8312 encoding) | `minisat` | 2 | 0 |
| T | full product, then reduction | `kissat` | 2 | 0 |
| T | full product, then reduction | `minisat` | 2 | 0 |
| T | carry-save sum, then reduction | `kissat` | 2 | 0 |
| T | carry-save sum, then reduction | `minisat` | 2 | 0 |

Family T: the two `p = 17` controls. Family A: `S_3`, factor base 6, 16 to 24
bits. Family B: `S_4`, interval base, `p = 1021` to `65521`.

## Reading

The baseline arm's hypothesis was that moving the reduction out of the
accumulation loop, or summing the partial products with a carry-save tree,
would let the solvers finish more systems. Neither does. The solvers'
difficulty on these systems does not come from the way multiplication is
encoded, at least for these three encodings. The median wall time of the runs
that finished is between 2 and 4 minutes, with the slowest near the limit, so
the unfinished runs are not close to finishing.

This is a measurement on 38 small systems with two solvers and three
encodings. It says nothing about other encodings, other solvers, XOR-aware
input formats or larger systems, which the protocol lists as out of scope.

## What changed during the run

- The example committed with the protocol did not compile (three errors); it
  was fixed and its 12 encoder tests pass
  ([`encoder_tests.log`](encoder_tests.log)). Both `p = 17` controls give the
  expected verdict for all three encodings under both solvers.
- The first version of `run.sh` named its output files without the solver, so
  the two solvers on one instance overwrote each other's files. The naming was
  fixed and every timed run was repeated; no result from the first version is
  used here.
- The runs were made as a durable job on the host after several server
  restarts had killed earlier attempts.

## Files

- `examples/prime_field_sat_encoding_variants.rs`: the encodings, the manifest,
  the CNF writer, the witness check and the collector (SHA-256 `8ca7f30e9758ff07`…).
- `manifest.jsonl`: the 114 (system, encoding) pairs with the SHA-256 of each
  CNF. The CNFs themselves (4.3 GB) are not committed.
- `results.tsv`: one row per run (status, conflicts, decisions, wall time,
  witness check).
- `runs_part_a.tar.xz`, `runs_part_b1.tar.xz`, `runs_part_b2.tar.xz`: the run
  records (solver logs, exit codes, wall times, witness checks), with
  `runs.tar.xz.sha256`. Logs longer than 8 KiB in part b1 are truncated to
  their last 8 KiB, which keeps the solver's final statistics and verdict.

## Not done

- No isolated timing and no benchmark record: the host was shared and loaded,
  and it has no cloud credentials for the raw data.
- No run of the full library test suite; the library is unchanged.
