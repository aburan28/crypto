# Prime31 reusable Kummer oracle: complete rank-31 and 1/64/1024-log gate

Frozen 2026-11-30 before implementing a reusable oracle, multi-relation
decoding, rank collection, or cohort benchmark. This is a local, Git-only
continuation of `PROTOCOL_KUMMER_TENSOR_20261129.md`; S3/AWS storage is not
used. All producer evidence remains `[pcc:unverified]`.

## Question and scope

The held-out tensor ladder rejected a structural exponent lead but retained a
stage-level factor of about one half in construction point additions and peak
memory relative to the exact signed-affine B31 4+4 control. This experiment
asks the mandatory next question:

> Does that constant factor survive reusable setup, relation yield, rank-31
> linear algebra, target descent, witness recovery, and verification strongly
> enough to beat generic Prime31 solvers for cold one, 64, or 1,024 logs?

The strongest version is tested. A B31 root scan may decode multiple distinct
relations for one known target and stop as soon as rank 31 is reached. Online
queries stop at the first verified witness. The two half supports are compiled
once and shared by relation collection and every target. Charging a fresh
tensor build per query is forbidden.

A negative result retires only this explicit materialized sparse-Kummer oracle
and its ordered lookup implementation on Prime31. It is not a lower bound on
SAT, implicit tensor contraction, algebraic extraction, branching programs,
or prime-field index calculus generally.

## Frozen source evidence

- Curve: `p=2^31-1`, `a=847514846`, `b=2087444724`, prime subgroup order
  `n=2147446831`, cofactor one, generator
  `(625037715,2100627251)`.
- Factor base: the first 31 canonical rational-x points already frozen by the
  selector relation IR.
- Weights: `(1,3,5,7,11,13,17,19)`.
- Tensor topology: `(((0,1),(2,7)),((3,4),(5,6)))`.
- Held-out replay receipt SHA-256:
  `dede17fed177f1aa67b971bb13d1012af9a7ef162b30a49c53d6b3aed38097fd`.
- Held-out analysis SHA-256:
  `9d74e10e101c7fb765ef01bec89436a35ccb14360579f3800927883d0546cf4c`.
- The explicit tensor supports contain 7,362,538 and 7,356,256 Kummer states
  at B31 and cost 14,784,024 affine `Curve::point_add` calls to construct.

## Complete candidate

### Reusable index

Compile the selected B31 left and right messages once. Their sorted key,
canonical ordinate, and first selector predecessor are immutable and
target-independent. Record all construction messages, probes, additions,
bytes, elapsed time, and process peak RSS. The reusable index must have the
same support digests and cardinalities as the frozen held-out natural and
planted rows.

### Relation collection and rank

Known-target scalars use the existing SplitMix64 seed
`0x7738423442383231 ^ 0x57494e444f575338`. For each scalar `k`, query the
public point `[k]G`. Every Kummer root hit is decoded by exhaustive signs and
independently replayed before it can enter linear algebra.

For witness selectors `i_j` and signs `s_j`, emit the row

```text
sum_j (-1)^s_j w_j log_G(P[i_j]) = k mod n.
```

Combine repeated columns and insert rows into deterministic incremental
Gauss-Jordan elimination over `Z/nZ`. Continue decoding the current query
until rank 31, then stop. If one target is insufficient, consume another
known scalar, up to 32 total queries. Charge dependent rows, failed Kummer
hits, all sign masks, modular additions/multiplications/inversions, and every
root probe. Verify all 31 recovered factor-base logs by `[d_i]G=P_i`.

### Target recovery

Use exactly the 1,024 public target stream from the historical W8 pipeline:

```text
seed ^ 0x5441524745545338
     ^ t*0xa0761d6478bd642f
     ^ 0x7365637265740001.
```

The secret scalar is fixture-only. Query each public `Q` directly. On a miss,
try deterministic public shifts `[o]G+Q` using the historical per-target,
per-attempt offset stream and cycle through the same four window labels only
as labels; the B31 support itself does not change. Cap at 32 attempts.
Recover `log(Q)` from the learned base logs and subtract the public offset.
Final `[d]G=Q` replay and fixture-only equality are mandatory. Record prefix
totals at 1, 64, and 1,024 targets from one ordered run.

## Exact accounting

Primary counters are:

- setup child-pair probes, local outputs, point-add calls, retained bytes and
  peak live entries;
- per-query compatibility probes, two-output point-add calls, binary searches,
  lookup hits inspected, sign vectors and replay point-add calls;
- relation attempts, decoded/dependent/accepted rows and rank trajectory;
- modular row additions, multiplications and inversions;
- factor-log and target scalar-multiplication doublings/additions;
- failed shifted queries, all successful witnesses, and final checks;
- setup, relation, online-prefix, verification, total wall/CPU, and peak RSS.

Fixture generation is performed before solver timing and reported separately.
Integer work and complete correctness are primary. Wall comparisons require
two candidate and two baseline processes in ABBA order; otherwise wall is
descriptive only.

## Generic controls

### Cohort-tuned shared signed BSGS

On the identical 1,024 public targets and the same affine implementation, run
signed shared-table BSGS with `m` in `{32768,262144,1048576}`. Each table is
target-independent. Charge baby-table insertion, stride construction, online
giant additions/lookups, hit recovery, and final scalar replay. For each
cohort select the lowest fully charged total among the three preregistered
sizes; do not choose from unregistered values.

### Existing complete controls

Recompute comparisons to the repository's independently replayed 1,024-target
records without treating cross-host wall time as matched evidence:

- shared BSGS `m=1048576`: 170.113434 ms;
- mixed 4+4 IC: 2,221.473761 ms;
- native unfolded rho: 2,246.126471 ms;
- same-runner W8 signed shared BSGS: 3,342.793443 ms;
- same-runner old/ternary W8 generic IC: 9,122.588538 / 7,834.933493 ms.

The new same-arithmetic BSGS panel is the decision baseline. Historical rho
and IC rows are context and correctness-checked comparators, not matched wall
claims. A new rho implementation is not introduced after seeing candidate
data.

## Correctness and mutation gates

Before measurement:

1. Existing 28 native tests, clippy, and release build pass.
2. Reusable support cardinalities and digests equal both held-out targets.
3. Development B2 exhaustive tensor/generic equivalence still passes.
4. At least one synthetic full-rank toy system recovers every known base log.
5. Deleting a decoded relation, changing an RHS, flipping a sign, changing a
   target, and corrupting one learned log are rejected.
6. An independent Python/BigInt verifier replays every accepted training row,
   all 31 factor logs, and all 1,024 recovered targets from raw output.
7. BSGS answers independently replay on the same target corpus.

Any failed gate is an implementation failure, not a cryptanalytic negative.

## Decision

The complete candidate advances only if all 1,024 targets and factor logs
verify and, at each of 1, 64, and 1,024 targets, it is no worse than the best
frozen BSGS table in both:

- fully charged affine point-add/inversion-equivalent work; and
- measured peak RSS.

An interleaved wall advantage may be reported only if ABBA is complete and
both candidate rows beat both matched baselines. Failing any cohort retires
the stage constant factor as a complete Prime31 speed lead. A win would still
require a growing-prime family before an asymptotic index-calculus claim.

If a fully charged candidate prefix already exceeds the completed 1,024-target
best BSGS total in both exact work and wall time, later candidate prefixes may
be censored as dominated, but their exact minimum costs must still be derived
from retained setup and per-query lower bounds. Resource failures remain
inconclusive.

## Resources and custody

- One thread, 600 seconds wall and 8 GiB virtual memory per process.
- No retries, seed changes, topology changes, hidden witness inputs, or
  uncharged half tables.
- Commit and push protocol, source, each execution row, independent replay,
  analysis, and final report to Git before advancing. No S3 checkpoint exists.
