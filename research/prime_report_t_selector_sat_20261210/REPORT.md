# `Report_T` two-selector SAT experiment report

Status: **bounded negative — `KILL_REPORT_T_TWO_SELECTOR_REPRESENTATION`**.
All measurements are `[pcc:unverified]`.

## Result

The exact two-selector support query did not pass its frozen discriminator.
Native finite-field cvc5 modes all timed out at the first F8191 `4 x 4` rung.
Exact 13-bit Mersenne `QF_BV` encodings completed every development rung, but
their fully charged growth was superquadratic and neither completed the
untouched `24 x 24`/50-occurrence holdout in 300 seconds.

| Representation | 4 | 8 | 12 | 16 | held-out 24 |
|---|---:|---:|---:|---:|---:|
| QF_FF GB, SSA | timeout | stopped | stopped | stopped | stopped |
| QF_FF split, SSA | timeout | stopped | stopped | stopped | stopped |
| QF_FF GB, inline | timeout | stopped | stopped | stopped | stopped |
| QF_FF split, inline | timeout | stopped | stopped | stopped | stopped |
| QF_BV, SSA | 2.489 s | 12.010 s | 32.598 s | 82.709 s | timeout |
| QF_BV, inline | 2.620 s | 12.240 s | 31.908 s | 85.425 s | timeout |

The completed truth counts were 0, 0, 10 and 20. Every reported model was
decoded, independently replayed with exact curve arithmetic, blocked only by
its two public indices, and followed by final `unsat`. Candidate-side pair,
half-table, truth-label, planted-index and complete-assignment counters were
zero.

## Scaling discriminator

The QF_BV bit-blast conflict counts were identical for inline and SSA:
861, 3,257, 6,621 and 11,965. Their Theil--Sen log-log slope is 1.887765,
which passes the solver-native below-2 threshold.

That did not translate into complete work. Charged CPU slopes are 2.468095
for SSA and 2.421645 for inline; charged wall slopes are 2.466310 and
2.420435. Both fail the strict complete-work threshold on the four frozen
development rungs. The holdout then timed out at 24,665 and 25,141 bit-blast
conflicts respectively, without a final model set or UNSAT certificate.

## Controls and custody

- The canonical homogeneous predicate matches independent affine truth on all
  finite F31 and F127 point pairs.
- QF_FF GB, QF_FF split and QF_BV exactly enumerate the committed F31/4 and
  F127/8 controls.
- Tangent coefficient, mux swap, range omission, cancellation omission,
  Dickson-round omission and copied-blocker mutants all have committed
  rejecting witnesses.
- All 24 rewrites were structurally scored. Only balanced muxes with a shared
  Dickson denominator square survived; inline and SSA remained as a genuine
  variable/AST-size tradeoff.
- The solver binary and compressed census are hash-pinned. Artifacts are in
  Git; S3 was not used.

`DEVIATIONS.md` records that toy solver controls preceded structural scoring.
`RUNNER_TIMEOUT_AMENDMENT.md` records the post-timeout SIGTERM/reaping fix.
These make the performance evidence exploratory even though every formula,
truth comparison and stop outcome remains reproducible.

## Exact scope

This is not a SAT lower bound. It closes the tested homogeneous
secant/tangent plus power-of-two Dickson circuit, binary public-list muxes,
cvc5 1.4.2 finite-field strategies and exact Mersenne bit-blast under the
registered caps. It does not refute another output-sensitive incidence
algorithm, a learned clause theory for finite fields, or a different
coordinate-specific locator.

No full `E2 x E2` p8191/B32 expansion, Prime31/M61 oracle substitution, rank
pipeline or complete ECDLP run is authorized by this result.

## Next ranked falsifier

The next lead in the reviewed prime-field ranking is the coordinate-specific
six-term multi-output locator. Its useful discriminator is not another generic
3+3 table: it must read only public residual coordinates, emit enough
independent sign/residual structure for rank, and beat cubic table/miss scaling
on held-out growing cells. If no such coordinate-visible compression survives
tiny exact and mutation controls, the next distinct representation is the
Frobenius--Stickelberger/Wronskian prescribed-element sparse-circuit decoder.

Primary evidence:

- `evidence/toy_controls.json`
- `evidence/rewrite_score_summary.json`
- `evidence/mutation_controls.json`
- `evidence/ladder_results.json`
- `evidence/qfbv_development_ladder.json`
- `evidence/heldout_results.json`
