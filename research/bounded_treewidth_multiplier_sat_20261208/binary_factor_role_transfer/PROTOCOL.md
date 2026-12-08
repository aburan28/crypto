# BTMS1 binary-factor semantic-role transfer

Frozen: 2026-12-08T11:03:41Z, before implementation, deep-order audit, or any
width-four/width-five candidate construction

Status: outcome-free successor protocol; no command named below exists at
freeze time

## Question

Does the unique finite winner of the repaired width-three binary-factor panel
survive semantic-role transfer and stronger contraction-order controls at
untouched widths four and five?

The discovered rewrite groups the partial product and incoming carry before
the accumulated bit at the first live full-adder sum. The experiment tests one
fixed family rule, not a slot number:

```text
cell (row = 1, column = 1)
sum = accumulated XOR partial XOR incoming_carry

inner = partial XOR incoming_carry
sum   = accumulated XOR inner
```

The Boolean function is unchanged and one binary gate is added. The positive
hypothesis is that the different exact factor topology lowers contraction
work without increasing width, separator rank, coefficient growth, or logical
memory. The null is that the width-three gain is order-search noise or a tiny
instance effect. This is not yet an index-calculus claim. `[pcc:unverified]`

## Frozen evidence and separation

The repaired 163-network panel is already open evidence. Under its registered
64-restart minimum-fill/minimum-degree search, configuration 48 (`X0=BC_A`)
was the unique winner: strict width stayed 8 and exact table operations fell
from 6,482 to 6,268. All 64 multiplier inputs, three mutation controls, a sole
repeat, and an independent old-runner replay passed. Widths four and five have
not been constructed or scored for this rewrite.

This successor does not rerank the 163 candidates, add another rewrite, tile
the winner over several cells, change the slot cap, invoke SAT, or use a secret
relation. The existing exact boundary-rank and BigUint elimination engines are
the measurement sources. Their existence is not evidence that this transfer
will pass or that the idea is novel.

## Canonical construction

For each admitted width `w in {3,4,5}`:

1. Build the registered typed `w x w` schoolbook multiplier.
2. In the candidate arm only, replace the sum at semantic carry cell `(1,1)`
   by the two `XOR2` gates written above. Select the cell from builder row and
   column metadata before slot padding; a numeric normalized slot is forbidden.
3. Emit every other sum, carry, partial product, output, and padding slot
   exactly as the baseline builder does. Keep the existing
   `3*w*w - 2` slot cap. Require exactly one added live gate.
4. Apply the same committed semantic normalizer independently to both arms.
5. Recompute every shared and strict order. No baseline order may be reused by
   the candidate or vice versa.

At width three, the normalized baseline and candidate JSON bytes, canonical
digests, strict reports, and explicit 64-restart orders must equal the sealed
panel baseline and winner. A mismatch is `INVALID`, not a new result.

The local identity is checked on all eight triples. Both arms are then
exhausted on all `2^(2w)` operand assignments and must agree with each other
and integer multiplication. Changing the outer replacement `XOR2` to `AND2`
at the same semantic cell is the frozen mutation; it must yield a recorded
first multiplication counterexample at every opened width.

## Two frozen order searches

### Compatibility search

Replay the existing search exactly: deterministic order plus seeds `1..63`
for both minimum fill and minimum degree. Select by `(strict width, exact table
operations, heuristic, order)` after recomputing the integer operation count
from each explicit order. Width three must reproduce 6,482 versus 6,268.

### Deep audit

For each arm and heuristic, enumerate the deterministic order plus seeds
`1..4095`. Recompute integer table operations for every order; floating-point
`log2` never chooses a champion. Retain:

- the per-heuristic and pooled champion orders;
- width and exact-operation histograms;
- number and digest of distinct orders; and
- the complete seed-to-score digest in deterministic seed order.

The pooled champion is selected by `(width, exact table operations, heuristic,
order)`. This is a stronger deterministic heuristic audit, not an optimal
treewidth proof. The strict clique/MMD lower bound remains separately recorded.

An arm is order-robust only when the candidate is no worse under each
heuristic's deep champion and is strictly better under the pooled deep
champion. A mixed per-heuristic result is `ORDER_SENSITIVE_STOP` even if the
pooled score improves.

## Exact contraction-resource audit

Execute ordinary exact bucket elimination on the typed strict network using
the pooled deep champion order. Initial predicate tables contain exact zeros
and ones; every intermediate is a `BigUint` table. Require the final unpinned
count to equal `2^(2w)`.

Record at every initial and elimination step:

- factor scopes and table entries;
- exact scalar additions and multiplications;
- maximum coefficient bit length;
- live table entries; and
- logical live coefficient payload bits, the sum of exact bit lengths of all
  live entries. This excludes allocator headers and is not an RSS claim.

`peak_live_table_entries` is the exact peak of simultaneous input, untouched,
and newly allocated output tables under this implementation.
`peak_live_payload_bits` is its precision-aware logical-memory companion.
The full coefficient-bit profile is the precision-growth record.

For every generated factor of scope at least two, compute the exact
fraction-free rank of the fixed alternating balanced flattening of the sorted
scope. At every width-attaining elimination step, also enumerate every
balanced flattening and retain the minimum rank and determinant certificate,
provided the separator has at most 12 bits. A larger width is
`RANK_AUDIT_CENSORED` and cannot promote. Thus "cut rank" here means the exact
intermediate separator-factor flattening rank, not graph adjacency rank.

The resource gate requires the candidate to be componentwise no worse in:

- exact scalar additions and multiplications;
- maximum coefficient bits;
- peak live table entries and peak live payload bits;
- maximum canonical separator rank; and
- maximum exact best-balanced rank over width-attaining steps.

These quantities do not silently replace the registered structural score;
they are non-regression gates around it.

## Sequential cells and held-outs

1. Width three is a disclosed training replay plus the previously unopened
   deep-order and contraction-resource audits.
2. Width four is an untouched holdout. It opens only after width three passes
   all controls, order robustness, strict improvement, and every resource
   non-regression gate.
3. Width five is an untouched holdout. It opens only after width four passes
   the same gates.

Each opened width is run once and then exactly once more into a fresh
directory. Reports and candidate artifacts must be byte-identical and stderr
empty. Before each width's first call, a remotely visible Git receipt must bind
the protocol, source commit and file hash, release runner and toolchain, old
replay runner, allowed width, and exactly two output paths. No later width may
appear in an earlier receipt.

The command shape will be:

```text
tensor-multiplier-synth binary-factor-role-transfer-audit <w> <output-dir>
```

## Score, scaling gate, and decisions

The unchanged structural score is lexicographic:

1. strict width;
2. exact strict table operations;
3. strict edges;
4. strict maximum degree; and
5. live nonconstant gates.

Canonical digest is only a deterministic identity key. Shared width, vertices,
interface edges, lower bound, all orders, ranks, precision and memory are
reported; the explicit non-regression gate above prevents a structural win
from hiding a resource regression.

For width `w`, let `D_w = baseline_operations - candidate_operations` and
`R_w = candidate_operations / baseline_operations`, using pooled deep
champions.

- **ADVANCE:** every control passes, the candidate is order-robust, strictly
  better under the structural score, and passes the resource gate.
- **HELDOUT_SCALING_PASS:** widths three through five all advance,
  `D_3 <= D_4 <= D_5`, and `R_3 >= R_4 >= R_5`, with at least one strict
  held-out inequality. This admits a separate family-proof protocol only.
- **FINITE_TRANSFER_ONLY:** all three widths advance but the scaling
  inequalities do not. Record the component win; do not promote a family.
- **EQUAL_STOP**, **REGRESSION_STOP**, **ORDER_SENSITIVE_STOP**, or
  **RESOURCE_REGRESSION_STOP:** stop before opening the next width.
- **INVALID:** any construction, byte-identity, semantics, multiplication,
  mutation, exact-count, rank-certificate, determinism, custody, or old-runner
  control fails.
- **CENSORED:** a declared cap, timeout, memory limit, or rank-width limit is
  reached. This is not evidence for or against the topology.

No heuristic outcome proves an asymptotic width bound. Even
`HELDOUT_SCALING_PASS` requires a written arbitrary-width construction,
correctness and unique-witness proof, structural width/work bound, and then
insertion into complete modular arithmetic, relation collection, filtering,
witness recovery, sparse linear algebra, and target descent before comparison
with matched index calculus and rho.

## Artifact contract

For each opened width the eventual command writes only inside a caller-supplied
empty directory:

- `report.json` with both constructions, correctness controls, 64-restart and
  4,096-restart order audits, exact resource profiles, ranks and decision;
- `baseline-candidate.json` and `candidate.json` named internally by SHA-256;
- `mutation.json` with the first counterexample; and
- rank certificates and deterministic order-score digests sufficient for
  independent replay.

Source implementation, runner custody and outcomes remain separate successor
commits/PRs. Runs are local at the user's request; S3 is neither used nor
verified. `[pcc:unverified]`
