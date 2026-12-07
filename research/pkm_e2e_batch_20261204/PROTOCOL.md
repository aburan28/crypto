# Protocol: batched row additions in the complete PKM Kummer pipeline

Registered 2026-12-04 before this directory's first build or run. Results are
`[pcc:unverified]` until an independent signed verdict is attached.

## Question and claim boundary

Does the existing prime batched-addition implementation reduce cold wall time
for a **complete solve** using the Petit–Kosters–Messeng Kummer factor base,
without changing the curve, target, base, relation search, charged group work,
linear algebra, or verification?

The only candidate claim is constant-factor engineering on authorized toy
prime curves. It is not an asymptotic improvement, a P-192 result, an
isogeny transfer, or evidence that PKM beats Pollard rho.

## Prior art and lead provenance

- Petit–Kosters–Messeng, *Algebraic Approaches for the Elliptic Curve
  Discrete Logarithm Problem over Prime Fields*, PKC 2016, §3.3, defines the
  Kummer-tower factor-base construction used by `prime-kummer`.
- Semaev, *Summation Polynomials and the Discrete Logarithm Problem on
  Elliptic Curves*, IACR 2004/031, supplies the decomposition setting.
- `research/pkm_tower_ecbench_20261013/` is the committed complete-solve PKM
  cohort. Its `rootfind-mitm:m=3` arms recover and verify target logarithms,
  but use scalar row additions.
- `docs/perf/20261112-rust-deep-audit.md` reports that
  `rootfind-mitm-prime-batch:m=3` preserves witnesses and charged additions
  while reducing inversions and wall time on ordinary `prime-abscissa` bases.
  It does not measure a `prime-kummer` complete solve.
- `research/rootfind_kmitm_20261119/` is not the lead: it says to prefer the
  existing table method when memory permits, and its end-to-end number is
  against `rootfind-subtract`, not this PKM incumbent.

The mandatory research-KB wrapper was queried for four PKM variants before
registration. It returned `research-kb: no executable found; set
RESEARCH_KB_BIN or put research-kb on PATH` for every query; the repository
and primary-source fallback above is therefore explicit.

## Frozen workloads

The curves and Kummer heights are copied byte-for-byte from the registered
2026-10-13 PKM cohort. They are public toy instances.

| cell | curve | base | target seed | targets |
|:--|:--|:--|--:|--:|
| development | `SPEC-p24.json` explicit 24-bit prime curve | `prime-kummer:t=9` | 202610132024 | 8 |
| held-out decision | `SPEC-p28.json` explicit 28-bit prime curve | `prime-kummer:t=11` | 202610132028 | 8 |

The target seed generates the same planted-log workload for all arms. A run
is admissible only if each complete output recovers `k` and the verifier
independently confirms `[k]G = Q` on the explicit target curve.

## Arms

| arm | role | method |
|:--|:--|:--|
| `scalar` | incumbent | `ic.pipeline`, `prime-kummer:t=T`, `rootfind-mitm:m=3`, `max_trials=200000` |
| `batch` | candidate | identical, except `rootfind-mitm-prime-batch:m=3` |
| `scalar-aa` | A/A control | byte-identical to `scalar` |
| `mitm-sanity` | historical comparator | `ic.pipeline`, same base, `mitm:m=3,negation_folded=1`, `max_trials=200000` |

`scalar` and `batch` must emit the same charged group-addition count for each
target and recover the same scalar. The candidate may differ only in its
field-operation implementation: blocks of row additions share one inversion.
The `mitm-sanity` arm cannot establish the claim and is not part of its ratio.

## Measurement and custody

- Build the exact pushed commit in release mode. Record the source commit,
  executable hash, rustc version, host CPU, governor, affinity and memory.
- Before any warmup, complete and push `.resume/RESUME.md`, pass
  `scripts/checkpoint.sh gate`, initialize a `bench.record/v1`, and publish
  the frozen commit/spec check.
- Default backend: native Iso Lab EKS Spot L2 on `cpu-l2-spot`, one pod,
  2 vCPU, 8 GiB RAM, 30-minute deadline. Dollar ceiling: USD 1.50 including
  build, idle, failed and interrupted attempts. At most one retry, and only
  after reconciling the first receipt. Do not route around a budget or access
  stop.
- Per cell: one unmeasured warmup, then seven measured rounds in alternating
  order. `scalar`, `batch`, and `scalar-aa` run in fresh child processes so
  factor-base construction and oracle setup are charged. Preserve stdout,
  stderr, exit status and the ecbench records for every attempt.
- Replay every record and verify payload hashes after download. Report phase
  wall times for factor-base/setup, relations, linear algebra, descent/target,
  verification, and total wherever the existing record exposes them. Missing
  phase telemetry is reported as missing, never reconstructed from total time.

## Decision rule

The held-out p28 cell establishes the narrow speed improvement only if all of
the following hold:

1. all 8 targets in all 7 measured rounds complete in both paired arms and
   independently verify the same scalar;
2. paired charged group additions are exactly equal, with no omitted setup,
   failed relation attempt, linear algebra, descent, or verification work;
3. `median(total_wall_batch / total_wall_scalar) < 1` and its paired 95%
   bootstrap upper bound is below 1;
4. the reciprocal improvement also clears wall noise: its 95% lower bound is
   above the `scalar`/`scalar-aa` A/A interval's upper deviation from 1; and
5. replay, benchmark-record, native-L2 and payload-hash gates all pass.

The p24 cell is a mechanism check and cannot rescue a failed held-out p28
decision. Report medians, intervals and every target; do not select a subset.

## Falsifiers and stops

- Any scalar mismatch, verification failure, charged-addition mismatch or
  changed target stream falsifies parity and stops promotion.
- Failure to clear A/A noise is inconclusive, not a speed improvement.
- Candidate total wall at or above the incumbent is a measured negative.
- A checkpoint, publication, budget, image, native-L2, replay or custody gate
  failure stops measurement. Local compilation and unit tests remain
  development work and cannot be reported as the result.
- No parameter, curve, seed, target count, round count, retry ceiling or
  decision threshold changes after results are observed.

