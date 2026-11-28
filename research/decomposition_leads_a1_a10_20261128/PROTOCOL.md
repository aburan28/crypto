# A1–A10 decomposition-lead sweep protocol

Date frozen: 2026-11-28. All conclusions produced by this branch are
`[pcc:unverified]` unless a PCC standing is cited explicitly.

## Question

Discriminate all ten prime-field elliptic-curve decomposition leads supplied by
the owner, without replacing their tests, treating a resource kill as a
negative result, or turning a presentation-level saving into an exponent claim.

## Shared rules

- The requested row is the unit of completion. Each row is reported as
  complete, partial, blocked, or not attempted, with its exact evidence.
- Existing evidence may satisfy a requested test only when its parameters and
  decision rule match. Replayed calculations are separated from cited results.
- A timeout, OOM, host-memory-floor kill, or missing cloud identity is
  `INCOMPLETE`, never evidence that a degree grows or a construction does not
  exist.
- New randomized experiments use frozen seeds and paired inputs. New solver
  comparisons retain every failure and raw output.
- A2, A3, and A5 use typed-map accounting: map construction, correctness,
  subgroup/log preservation, destination work, recovery, verification, and
  scaling are separate obligations.
- No A10 solver engineering is launched before A3/A4 provide the requested
  degree law.

## Frozen requested tests

| ID | Test or kill criterion |
|:--|:--|
| A1 | Inherit A8 only at the scope actually proved for the small-root solver. |
| A2 | Use the A4 degree ladder; separately require an explicit map, subgroup/log-transport certificate, recovery, and charged transfer costs. |
| A3 | Measure finished solving degree at m=4 and m=5 on a host with at least 64 GiB. Kill if degree rises by at least one per tower level. |
| A4 | Run m=4 at N=16,32,64 and m=5 at N=8,16,32, one process at a time, kill-on-OOM, under the lead-sweep resource semantics. Kill bounded-degree only from finished degrees rising at least one per doubling. |
| A5 | First construct an implicit joint oracle with `s' + t < m - 1`, `m >= 5`. No experiment is admitted without the construction. |
| A6 | Apply the frozen 2026-11-21 decider to finished m=3, t=3..5 solves. |
| A7 | Determine the certified character-design degree at c=5. A linear degree slope settles the m=2 negative. |
| A8 | Compare the Coppersmith reach from the fixed-target S5 Newton polytope with the required product `X_1...X_4 ~= p` (equal coordinate bound `X_i ~= p^(1/4)`). |
| A9 | Compute the BKK mixed volume and total-degree Bezout number of the S3 chain for m=3..6. Do not infer fewer solutions than actual decompositions. |
| A10 | Revisit SAT/XL/MinRank only after A3/A4 determine a degree law. |

## Desk calculations

`verify_desk.py` is a standard-library checker for the calculations introduced
in this sweep. It:

1. reads the already committed S5 support summary (`6561 = 9^4` monomials,
   coordinate degrees 8), derives the box Newton-polytope volume, and computes
   the equal-bound Coppersmith reach;
2. computes the permanent of the projected S3-chain box-incidence matrix for
   m=3..6 and compares BKK with total-degree Bezout; and
3. enumerates the integer Theorem-20 windows for m=5..9 without asserting an
   oracle exists.

Run from the crypto repository root:

```bash
python3 research/decomposition_leads_a1_a10_20261128/verify_desk.py
```

The checker is deterministic and reports counts only; it is not timing or
benchmark evidence.

## High-memory admission

The A3/A4/A7 jobs may start only after all of the following are frozen and
published at one Git commit:

- source and input/certificate hashes;
- exact command and watchdog limits;
- one-process concurrency;
- 64 GiB or larger memory allocation with a distinct process-RSS ceiling and
  host floor;
- an absolute UTC deadline and finite retry/cost allowance;
- output and recovery locations; and
- controls proving that a finished solver result is being parsed correctly.

The current runtime has no AWS CLI or AWS identity, no checkpoint-upload route,
and no Rust/Cargo toolchain. A4's frozen Python harness is also not a full
lead-sweep plug-in. These facts block submission but do not change the standing
of any high-memory cell. Exact source hashes and resume commands are in
`HIGHMEM_JOBS.md`.
