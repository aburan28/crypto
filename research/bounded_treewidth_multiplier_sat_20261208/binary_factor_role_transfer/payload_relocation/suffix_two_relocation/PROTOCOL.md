# BTMS1 late-suffix two-relocation payload rescue

Frozen: 2026-12-08T14:53:30Z, after the complete single-relocation result and
before implementation or any graph/resource scoring of the new orders

Status: outcome-free successor protocol; no command named below exists at
freeze time

## Question and disclosed training status

Can two interacting schedule changes inside the exact late suffix that carries
the width-four precision peak meet every original structural and exact resource
ceiling, where every single-edge relocation failed?

Width four is disclosed training data. This experiment cannot revise either
the original `RESOURCE_REGRESSION_STOP` or the single-relocation
`RESOURCE_NEIGHBORHOOD_EXHAUSTED` verdict, cannot restore holdout status, and
does not authorize width five. A finite positive result would admit only a
separate family-rule/held-out protocol. `[pcc:unverified]`

## Frozen evidence and suffix boundary

The primary single-relocation report is SHA-256
`835be5c6c4a62c9431ede2b40ccf5f999b938e3fcc1eef99ccc9298cb786afc6`;
its compact summary is SHA-256
`9378b3858c10f33781476e33b47b57352f2c58851a42316d51a2aad725ee7303`.
All 27,889 unique one-edge relocations were scored, 22,551 were structurally
eligible, and none met the 4,680-bit payload ceiling.

In the frozen W4 anchor trace, only elimination sequences 154 and 155 exceed
that ceiling: edge 25 allocates 6,143 payload bits and edge 18 allocates 4,767.
The immediate predecessor is edge 121 at sequence 153. Moving that predecessor
later is exactly the mechanism shared by all thirteen 5,823-bit minimum-payload
single relocations.

Therefore the new active suffix is defined by evidence, not by a numeric slot
chosen after implementation:

```text
global order indices 153..167 inclusive
edges [121, 25, 18, 124, 131, 4, 115, 7, 46, 83, 109, 14, 11, 80, 134]
```

The 153-edge prefix at indices `0..152` is immutable. The candidate Boolean
network, canonical IR, baseline comparator, exact arithmetic and every resource
ceiling remain byte-for-byte those of the merged predecessor studies.

## Exact two-relocation corpus

Use local suffix coordinates `0..14`. A relocation `(from,to)` removes the
edge at `from` and inserts it so its index in the resulting 15-edge suffix is
`to`. For every ordered nonidentity first relocation, apply every ordered
nonidentity second relocation to the evolving suffix.

The frozen combinatorial accounting is:

| Set | Count |
|---|---:|
| raw first/second move tuples | `(15*14)^2 = 44,100` |
| unique one-relocation suffixes | 196 |
| unique suffixes reachable in at most two relocations | 16,578 |
| anchor | 1 |
| new exact-distance-two suffixes | **16,381** |

De-duplicate by explicit suffix value and retain the lexicographically smallest
`(from1,to1,from2,to2)` witness. Exclude the anchor and every suffix reachable
by one relocation; those 197 orders are already accounted for. Concatenate
each surviving suffix to the immutable prefix and require a permutation of all
168 canonical free edges.

Enumerate all 16,381 orders in retained witness-tuple order. There is no random
seed, beam, early-success exit, adaptive suffix, payload-guided mutation, third
relocation, or order imported from a secret relation. A domain-separated
stream digest commits to every witness tuple, suffix and full order before
resource interpretation.

## Structural and exact resource gates

Independently recompute width and integer table operations for every full
order. Structural eligibility is unchanged:

```text
width < 12  OR  (width == 12 AND exact_operations < 72,542).
```

Every eligible order receives the existing exact `BigUint` rank-off screen.
The final count must be 256, and the immutable non-rank ceilings are:

| Resource | Ceiling |
|---|---:|
| scalar additions | 71,582 |
| scalar multiplications | 117,815 |
| maximum coefficient bits | 9 |
| peak live table entries | 6,920 |
| peak live payload bits | 4,680 |

Fully audit every non-rank survivor. It qualifies only when the rank audit is
uncensored, maximum canonical separator rank is at most 18, and maximum exact
best-balanced rank at width-attaining steps is at most 2. Rank-off and full
shared fields must agree exactly.

Select among qualified orders by width, exact operations, payload, entries,
coefficient bits, multiplications, additions and explicit order. Resource
limits remain binary gates around the structural score. Retain complete score
and resource histograms, stream digests, all survivor certification rows and
the selected champion's full exact trace.

## Controls

Before interpreting the new corpus, require:

- byte-identical reconstruction of the W4 baseline, candidate and mutation;
- all 256 multiplication assignments and the packed-assignment-20 mutation;
- exact replay of frozen canonical, deep-order and full resource hashes;
- exact replay of the single-relocation report/summary hashes and its counts,
  stream digests, universal payload failure and 5,823-bit minimum;
- immutable prefix and exact 15-edge suffix values;
- 44,100 raw tuples, 196 one-relocation suffixes, 16,578 at-most-two suffixes
  and exactly 16,381 admitted distance-two orders;
- smallest-witness de-duplication, permutation validity and no overlap with the
  anchor or one-relocation corpus;
- complete structural and resource accounting; and
- the predecessor screen/full, malformed-order and exact-factor mutation
  controls.

Any failure is `INVALID`, not a search result.

## Custody and calls

Protocol, source, runner receipt and outcomes remain separate successor
commits/PRs. The source PR must not invoke the new command or score a W4
distance-two order. After source merge, a release runner is clean-rebuilt and
hash-bound in a remotely visible receipt to exactly two fresh output paths.
Both complete calls must exit zero, produce byte-identical artifacts/stdout and
leave stderr empty.

The eventual command shape is:

```text
tensor-multiplier-synth payload-suffix-two-relocation-rescue <out-dir>
```

Runs are local and retained evidence is stored in Git. S3 is not used or
verified. `[pcc:unverified]`

## Decisions and claim boundary

- **ADVANCE_SUFFIX_TWO_RELOCATION:** at least one structurally eligible order
  passes every exact resource and rank ceiling.
- **STRUCTURAL_SUFFIX_EXHAUSTED:** no new distance-two suffix order is
  structurally eligible.
- **RESOURCE_SUFFIX_EXHAUSTED:** eligible orders exist but none passes the
  non-rank resource screen.
- **RANK_SUFFIX_EXHAUSTED:** non-rank survivors exist but all fail or censor
  the full rank gate.
- **INVALID:** any identity, semantics, mutation, combinatorial, permutation,
  digest, arithmetic, replay or determinism control fails.
- **CENSORED:** a declared arithmetic/meter/resource limit prevents complete
  enumeration; this is not negative evidence.

A negative result closes only the exact-distance-two late-suffix corpus, not
all 168-edge orders. A positive result is still a disclosed-width schedule
discovery, not an asymptotic theorem or index-calculus advantage. Promotion
still requires a width-independent order rule and proof, untouched held-out
scaling, and complete relation-collection, filtering, sparse-linear-algebra,
witness-recovery and target-descent costs against matched index calculus and
rho.
