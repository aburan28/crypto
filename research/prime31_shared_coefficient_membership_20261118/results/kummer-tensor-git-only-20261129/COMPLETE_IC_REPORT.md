# Complete Prime31 Kummer tensor result

## Outcome

The explicit sparse-Kummer/ordered-MTDD lead is exhausted under the registered
Prime31 protocols. Its held-out structural exponents remain essentially four,
and the surviving one-half stage constant does **not** become a complete
discrete-log speed lead.

The strongest complete implementation was tested: one immutable B31 index,
multiple relations from one known target, rank-31 modular elimination, and
first-hit online stopping. It recovered and independently replayed all 31
factor-base logs and all 1,024 unknown target logs. It nevertheless loses to a
cohort-tuned shared signed BSGS table at every registered cohort:

| Targets | Kummer point-add calls | Best BSGS (`m`) | Work ratio | Kummer wall A–B | BSGS wall | RSS ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14,823,818 | 37,030 (`32,768`) | 400.32× | 6.881–9.002 s | 0.030 s | 110.76× |
| 64 | 14,902,397 | 399,107 (`262,144`) | 37.34× | 6.916–9.057 s | 0.154 s | 24.37× |
| 1,024 | 16,063,720 | 1,664,685 (`1,048,576`) | 9.65× | 7.389–9.810 s | 0.674 s | 6.61× |

Point-add calls and RSS are the primary matched metrics. Wall values are shown
descriptively: candidate A/B bracket the baseline panel, but each BSGS table
has one timing row and candidate wall spread is substantial. There is no wall
speed claim.

## What survived—and why it was not enough

- B31 tensor construction uses 14,784,024 `Curve::point_add` calls and retains
  353,251,056 payload bytes. That is about one half of the exact signed-affine
  B31 4+4 stage, as the held-out protocol predicted.
- One known target produced 31 independent rows after 2,061 compatibility
  probes. All 31 first decoded rows were independent. Linear algebra used only
  18,763 modular multiplications, 16,376 additions/subtractions, and 31
  inversions.
- The 1,024 online solves used 75,023 compatibility probes, no shifted retry,
  and 0.509 / 0.810 seconds in candidate A/B. Relation yield and online
  stopping are therefore not the failure.
- Setup is the failure: it consumes more than 92% of the candidate's 1,024-
  target point-add ledger and 6.86 / 8.97 seconds before online recovery.
  BSGS can choose 32,768, 262,144, or 1,048,576 retained baby steps according
  to cohort, rather than materializing roughly 14.7 million four-slot Kummer
  states.

The complete tensor uses 16,063,720 charged point-add calls for 1,024 logs,
which improves the historical W8 generic-grader control's 44,516,323 group
additions by about 2.77×. This is a useful generic-control improvement, not a
cryptanalytic breakthrough: the matched BSGS winner uses only 1,664,685 calls.

## Correctness and controls

- Candidate A and B are identical after timing fields are removed.
- Separate Python/BigInt arithmetic replayed 62 accepted relations, solved both
  31×31 systems, checked 62 factor logs, replayed 2,048 candidate target logs,
  and replayed 3,072 BSGS target logs.
- Six deleted-row, corrupted-log, and sign mutations were rejected.
- All five complete solvers return the identical frozen 1,024-scalar stream.
- All rows ran from the source-bound binary under Git-only custody; no S3
  checkpoint or result was used.

## Lead disposition

| Mechanism | Evidence | Disposition |
|---|---|---|
| Explicit sparse Kummer messages | B12→16 and B16→31 support/work exponents ≈4 below 1/32 occupancy | Structural lead rejected |
| Ordered MTDD | Frozen-order transition exponents 3.96–3.98; only tiny B31 prefix collisions | Structural lead rejected |
| Direct Kummer quotient | ≤0.5 construction-add and RSS ratios versus B31 affine MITM | Stage constant retained |
| Reusable B31 complete IC | Full rank and 1,024/1,024 logs, but 9.65× best BSGS work and ≥6.62× RSS at 1,024 | Complete speed lead rejected |
| Full-coordinate and Kummer SAT encodings | Frozen B2 solver rows timed out; no decoded model | Exhausted under caps, mathematically inconclusive |
| RR9/F4 and prior RR5/B677 lanes | Registered timeout/memory/cap outcomes, no relation extractor | Exhausted under tested resources, not universal lower bounds |

## Baseline context

The repository's independently replayed historical 1,024-target rows are
cross-run context only: optimized shared BSGS 0.170 s, mixed IC 2.221 s, and
unfolded rho 2.246 s. Both candidate rows (7.389 / 9.810 s internally;
7.43 / 9.86 s externally) are slower even before treating those historical
numbers as matched measurements. The new local BSGS panel is sufficient for
the formal rejection and avoids cross-host inference.

## What a next tensor/Boolean lead must change

Do not continue tuning the materialized B31 support or its merge order. Merely
matching the local frontier requires at least a 9.65× reduction in complete
point-add work and a 6.62× RSS reduction at 1,024 targets; cold one requires
about 400× less work. Another factor-of-two quotient cannot cross that gap.

A credible successor must avoid compiling the Θ(B⁴) half support. It should
produce rank rows through an implicit batch contraction, algebraic certificate,
or SAT/XOR learned representation whose total reusable setup stays below the
cohort-tuned BSGS ledger. It must first pass exact toy equivalence, mutation
controls, held-out scaling, independent witness replay, and this same full
rank/1,024-log gate. This result is not a lower bound against such implicit
methods, unrestricted SAT, or prime-field index calculus generally.

All claims remain producer-side `[pcc:unverified]`; no signed PCC certificate
was obtained.
