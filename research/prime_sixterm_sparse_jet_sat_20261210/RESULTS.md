# Six-term sparse-jet locator: negative result

Verdict: **`KILL_SIXTERM_SPARSE_JET_LOCATOR`**. `[pcc:unverified]`

This rejects the frozen support-mask and ordered-selector representations,
their retained rewrites and the pinned cvc5 QF_FF/QF_BV backends. It does not
reject the classical Frobenius--Stickelberger identity, SAT/SMT as a broad
research direction, or a different locator representation.

## Outcome

The best complete candidate, support-mask/QF_FF-GB, made exactly
`binomial(B,6)` finite-field GB calls on both positive and miss queries:

| B | GB calls | generic 3-subsets | GB calls / triples |
|---:|---:|---:|---:|
| 8 | 28 | 56 | 0.5 |
| 12 | 924 | 220 | 4.2 |
| 16 | 8,008 | 560 | 14.3 |
| 20 | 38,760 | 1,140 | 34.0 |

The preregistered Theil--Sen slope of the exact GB-call series is `7.700106`
on both classes. Because complete charged work is at least this nonnegative
solver work, its lower-bound slope is also `7.700106`, above the `< 3.0`
advance gate. The finite-size slope exceeds the asymptotic degree six because
`binomial(B,6)` is still far from its leading monomial on this ladder.

At B20 the exact generic 3+3 control used 1,140 triples and 3,420 group
additions, completing in 3.6--4.3 ms. The candidate took 103--105 s, a wall
ratio of 28,715x on the positive and 24,660x on the miss. Wall is exploratory
on this host; the exact `binomial(B,6)` identity is the primary result.

QF_FF split completed through B16 but both B20 classes timed out. Ordered
QF_FF-GB completed both B8 classes in 26--28 s and timed out before its first
B12 model. Ordered QF_FF-split timed out on the F31 two-output control. All
four exact Mersenne QF_BV arms timed out before their first B8 model. Censored
rows were not fitted.

## Correctness and controls

- The four retained finite-field support-mask rewrites completed 564/564
  exhaustive toy solver queries: every eligible residual on F31/B8 and
  F127/B10. Every decoded support replayed independently, every support set
  matched exhaustive EC truth, every query ended UNSAT and every forbidden
  input counter was zero.
- Balanced and left-fold contractions produced identical exact solver counters
  within each backend. QF_FF split was slower than GB and did not expose a new
  search regime.
- A deterministic random-matroid panel reproduced exactly 28, 924, 8,008 and
  38,760 GB calls. The enumeration is generic sparse-decoding behavior, not an
  elliptic-jet advantage.
- Six mutations have concrete tiny or random-matroid counterexamples. The
  frozen `5 -> 4` last-jet mutation is honestly `INDETERMINATE`: it is an
  invertible basis change, with mutated column
  `(4/5) C_last + (a/5) C_y`, so no semantic mismatch exists on these fields.
- The amended blocking mutation was detected live. After two unique supports,
  copying the first block left the second support available; replay three
  decoded the duplicate and the runner rejected it.

The indeterminate mutation independently prevents an advancement claim under
the frozen protocol. The supercubic exact work and timeout results already
reject every arm.

## Promotion boundary

The rewrite corpus and formula hashes were frozen before solver feedback.
B24/B31 truth sets were never opened, and no heldout solver run, relation
matrix, rank experiment, descent, scalar recovery or rho comparison was run.
Those stages were forbidden after the development slope gate failed.

Evidence is under `evidence/`; `evidence/verdict.json` binds the candidate and
generic artifacts by SHA-256. All artifacts are in Git and no S3 path was
used.
