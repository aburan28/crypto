# BTMS1 width-four payload-aware relocation rescue

Frozen: 2026-12-08T13:15:25Z, after the disclosed width-four stop and before
implementation or any relocation-search call

Status: outcome-free successor protocol; no command named below exists at
freeze time

## Question and status of the prior result

Is the width-four peak-payload regression intrinsic to the transferred Boolean
network inside a declared local schedule neighborhood, or is it caused by
choosing the order that minimizes graph width and table operations without
considering exact coefficient payload?

This is an explicitly post-hoc training experiment on the disclosed width-four
network. It cannot change the frozen `RESOURCE_REGRESSION_STOP`, restore width
four's holdout status, or authorize width five. A positive result would show
only that a newly declared order-selection rule rescues this finite instance;
it would admit a separate protocol with width five still untouched.
`[pcc:unverified]`

## Why the registered order corpus is already exhausted

The primary width-four report is SHA-256
`cf6a811e40af6f0284361d9dd45c817dec829f9e36af5f072c6a31c82ba2d647`.
Its two deep candidate histograms account for all 4,096 minimum-fill and all
4,096 minimum-degree restarts, and every generated order is distinct within
its heuristic arm.

The frozen baseline champion has width 12 and 72,542 exact table operations.
No candidate order has width below 12. Minimum degree produces no width-12
order. Minimum fill produces exactly 17 width-12 orders, with operation counts:

```text
57,640; 74,872; 77,448; 80,296; 82,328; 82,760; 84,808; 86,088;
86,824; 88,680; 91,016; 95,592; 97,384; 98,504; 101,384; 102,648;
103,240
```

Consequently, exactly one of the 8,192 registered orders is structurally
better than the baseline under the frozen lexicographic score: the 57,640-op
pooled champion. Its exact resource audit is already the failed width-four
candidate audit, with 6,143 peak live payload bits against the 4,680-bit
ceiling. Merely re-ranking that registered corpus cannot rescue the result.
This is a finite corollary of committed evidence, not a new empirical call.

## Frozen identities and ceilings

The implementation must reconstruct the registered width-four baseline and
semantic-role candidate from the typed builder and reject any mismatch in the
following anchors:

| Item | Baseline | Candidate anchor |
|---|---|---|
| candidate JSON SHA-256 | `94cddcd879b338e8a44b155a0b35e622ed188792fc69fca7a619b44104f96b80` | `337e4976d58ff6eb7853984c7b6a3942c29f1293624f90ef36e6e18897b1b34d` |
| canonical SHA-256 | `9dc0990e1f4df529ed7be45a879bc80c0145985321365ff65e38f341d5e7f4b0` | `a303877348eb80f1501a48462f2c761787c632353157f92cf35b748e6807c2f2` |
| pooled order SHA-256 | `3e552d505453f86451046446c825e94e8b6ee4db03010a9a52ec3ebd20c3ef51` | `f25265b93e6597a31f8cf2e65a93d018ed94d13ca9595c953f6a48b8fd3fb4fd` |
| width / exact operations | 12 / 72,542 | 12 / 57,640 |
| strict edges / maximum degree / live gates | 168 / 4 / 40 | 168 / 4 / 41 |

The baseline is an immutable comparator. It is not reranked. Every candidate
order must retain the final count 256 and be componentwise no worse than these
exact baseline ceilings:

| Resource | Ceiling |
|---|---:|
| scalar additions | 71,582 |
| scalar multiplications | 117,815 |
| maximum coefficient bits | 9 |
| peak live table entries | 6,920 |
| peak live payload bits | 4,680 |
| maximum canonical separator rank | 18 |
| maximum width-attaining best-balanced rank | 2 |

The candidate anchor must reproduce 56,684 additions, 91,618 multiplications,
9 maximum coefficient bits, 6,343 peak entries, 6,143 peak payload bits,
canonical rank 13, and best-balanced rank 2. It must fail only the payload
ceiling. An anchor mismatch is `INVALID`.

## Finite relocation neighborhood

Let `O` be the 168-edge candidate anchor order. For every ordered pair
`(from,to)` with `0 <= from,to < 168` and `from != to`:

1. remove `O[from]`;
2. insert that edge so its index in the resulting 168-edge order is `to`; and
3. retain the lexicographically smallest `(from,to)` that generates each
   duplicate order.

The 28,056 raw moves must yield exactly 27,889 unique non-anchor orders. The
implementation enumerates all of them in `(from,to)` order after de-duplication;
there is no random seed, beam, early success exit, payload-guided mutation, or
second relocation. Every order must be a permutation of the canonical free
edges and must differ from `O`.

For every unique order, independently recompute induced width and exact table
operations from the candidate primal graph. An order is structurally eligible
exactly when

```text
width < 12  OR  (width == 12 AND exact_operations < 72,542).
```

This is equivalent to beating the complete frozen structural score here:
strict edges and maximum degree are fixed by the network, while an exact tie
would lose because the candidate has one additional live gate. Orders wider
than 12 are never resource-screened. The report retains score histograms,
counts, and a SHA-256 stream commitment over every move, explicit order, width,
and exact operation count.

## Exact resource screen and rank certification

Execute exact `BigUint` bucket elimination for every structurally eligible
order. The screening engine may omit separator ranks for speed, but it must use
the same typed canonical factors, allocation lifetime, exact arithmetic and
bit-length definitions as the full width-four audit. Retain a stream digest
and exact histograms; do not emit every intermediate table.

The lightweight screen must equal the full audit on all shared fields for the
frozen candidate anchor and for exhaustive tiny fixtures. A malformed-order
mutation must be rejected, and an exact-factor mutation must be detected by
the tiny final-count control. Any divergence is `INVALID`.

An order survives screening only if its final count is 256 and additions,
multiplications, maximum coefficient bits, peak entries, and peak payload are
all at or below the immutable baseline ceilings. Fully audit every survivor,
including every separator-factor rank and determinant certificate. It
qualifies only if the rank audit is uncensored and both rank ceilings also
hold.

If more than one order qualifies, select the reported champion by:

1. induced width;
2. exact table operations;
3. peak live payload bits;
4. peak live table entries;
5. maximum coefficient bits;
6. scalar multiplications;
7. scalar additions; and
8. explicit order lexicographically.

Resource limits are gates, not a replacement score. The report includes the
full exact trace and rank certificates for the selected champion, plus rows
and digests sufficient to account for every screened and certified order.

## Controls, custody, and calls

Before interpreting any search result, require:

- byte-identical reconstruction of both registered normalized candidates;
- all 256 baseline and candidate multiplication assignments correct;
- the frozen outer-`AND2` semantic mutation detected at its first witness;
- exact replay of both 4,096-restart histograms, distinct-order counts and
  stream digests from the merged width-four report;
- exact reconstruction of both pooled orders and resource audits;
- 28,056 raw and 27,889 unique relocation counts;
- complete structural accounting with no duplicate or malformed order; and
- screen/full-audit equality on the anchor and tiny controls.

Implementation, runner custody, and outcomes remain separate successor
commits/PRs. The source PR must not invoke the new command. After source merge,
a release runner is built and hash-bound in a remotely visible pre-call
receipt to exactly two fresh output directories. Both complete calls must exit
zero, produce byte-identical artifacts and stdout, and leave stderr empty.
The pre-existing runner independently replays the frozen circuit and W4 anchor
artifacts; it is not claimed to implement the new search.

The eventual command shape is:

```text
tensor-multiplier-synth payload-relocation-rescue <output-dir>
```

Runs are local at the user's request and all retained evidence is stored in
Git. S3 is not used or verified. `[pcc:unverified]`

## Decisions and claim boundary

- **ADVANCE_ORDER_RESCUE:** at least one structurally eligible order passes
  every exact resource and rank ceiling. This is a finite disclosed-width
  training result and only admits a separately frozen family-rule/held-out
  protocol.
- **STRUCTURAL_NEIGHBORHOOD_EXHAUSTED:** no relocation is structurally
  eligible.
- **RESOURCE_NEIGHBORHOOD_EXHAUSTED:** eligible relocations exist but none
  passes the non-rank exact-resource screen.
- **RANK_NEIGHBORHOOD_EXHAUSTED:** screen survivors exist but all fail or
  censor the full rank gate.
- **INVALID:** any identity, semantics, mutation, permutation, count, digest,
  arithmetic, replay, or determinism control fails.
- **CENSORED:** an explicitly reported arithmetic/meter/resource limit stops
  complete enumeration. This is not negative evidence.

A negative result closes only this finite single-relocation neighborhood, not
all elimination orders or Boolean multiplier representations. A positive
result proves neither an asymptotic width bound nor an index-calculus speedup.
Any promoted family still requires a width-independent construction and proof,
untouched scaling, and insertion into the complete modular-arithmetic,
relation-collection, filtering, sparse-linear-algebra, witness-recovery and
target-descent cost model against matched index calculus and rho.
