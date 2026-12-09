# BTMS1 payload-relocation rescue implementation

Implemented: 2026-12-08T13:45:46Z, after protocol PR #7368 merged at
`e17ed30e02`

Status: source and tests only. The registered rescue command has not been
invoked, so no width-four relocation score, resource screen, rank result or
verdict exists.

## Source binding

- Protocol SHA-256:
  `e243ef4e0b0a49a1767a3f0600a56319298711e1d949ac774b19b4f944bf6d4e`
- Implemented source:
  `crates/hashed-ecdl-tensor/src/bin/tensor-multiplier-synth.rs`
- Source-file SHA-256:
  `55fdde4d96aea9abde718beb01d187fc64276d9a4dcf30157d25a4c9e6ba8661`
- Command shape:

  ```text
  tensor-multiplier-synth payload-relocation-rescue <out-dir>
  ```

The command refuses a nonempty output directory. Compiling or testing the
source does not invoke it.

## Frozen-anchor replay

The command reconstructs the normalized width-four baseline, transferred
candidate and outer-`AND2` mutation from the typed builder. Before generating
one relocation it requires the committed candidate and canonical hashes,
complete 4,096-restart order-audit hashes, pooled-order hashes, strict graph
scores, exact resource-audit hashes and every frozen W4 resource value.

The candidate anchor must again be structurally better and fail only
`PEAK_LIVE_PAYLOAD_BITS`. All 256 multiplication assignments and the mutation
witness at packed assignment 20 are replayed. Any mismatch stops before the
new neighborhood is interpreted.

## Complete finite neighborhood

For each ordered nonidentity `(from,to)` pair, the implementation removes one
edge from the 168-edge anchor order and reinserts it at final index `to`.
Orders are de-duplicated by value while retaining the smallest generating
pair, then sorted by that pair. Runtime assertions require 28,056 raw moves
and exactly 27,889 unique non-anchor permutations.

Every order receives independently recomputed induced width and integer table
operations. A domain-separated stream digest commits to each generating pair,
explicit order and score; a complete score histogram accounts for the finite
set. Only orders strictly beating the immutable baseline `(12,72,542)` score
enter exact resource screening.

## Shared exact engine

The existing exact `BigUint` elimination engine now has one internal execution
path with rank-on and rank-off modes. Both modes construct the same canonical
initial factors, perform the same arithmetic, and measure the same allocation
lifetime, entries, coefficient bits and payload. The rank-off screen merely
omits separator flattening and certificates. Existing full-audit callers still
use rank-on mode.

Each structurally eligible relocation is screened against the frozen final
count, additions, multiplications, coefficient-bit, entry and payload ceilings.
Every non-rank survivor is rerun through the full rank engine; shared fields
must agree exactly, and both rank ceilings must pass without censoring. The
report retains all screen rows, all certification rows and digests, and the
complete trace for the frozen deterministic champion.

The full selection tuple is width, exact operations, payload, entries,
coefficient bits, multiplications, additions and explicit order. Enumeration
never exits on the first success.

## Source-only controls

The scoped suite passes 37/37 tests. New tests and runtime controls establish:

- complete de-duplication and smallest-pair custody on a tiny relocation set;
- exact structural-boundary behavior at width/operation ties;
- byte-identical shared fields between rank-off screening and full audit on a
  strict two-bit multiplier;
- rejection of a duplicate/missing-edge order; and
- detection of one mutated exact initial-factor coefficient through a changed
  final count; and
- exact replay of the already-committed width-four candidate bytes, complete
  4,096-restart audit hashes and full exact resource-audit hashes.

Scoped Clippy passes with `-D warnings -A dead_code`; the two printed warnings
are inherited library `BitSampleIndex` dead-code warnings and are not emitted
by this binary. A broader `--tests` Clippy attempt reaches seven inherited
`factor_base_lsh` integration-test errors because this sparse checkout lacks
the tracked LSH APIs; the changed binary and all 37 of its tests compile and
pass. The W4 rescue command was not called during these checks.
`[pcc:unverified]`

## Next custody boundary

Publish and merge this source without outcome artifacts. Only then build the
release runner from the exact merged source and bind its hash, the protocol,
toolchain, prior replay runner and exactly two fresh local output paths in a
separate remotely visible receipt. S3 remains outside this Git-only lane.
