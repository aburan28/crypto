# BTMS1 late-suffix two-relocation implementation

Implemented: 2026-12-08T15:28:15Z, after protocol PR #7372 merged at
`1c82e77f7a`

Status: source and tests only. The command described below has not been
invoked, so no new width-four structural score, resource screen, rank result
or verdict exists.

## Source binding

- Protocol SHA-256:
  `490923579753956bd2e9422797c5969b31edef887817a8074fbfbefa7cd9bec3`
- Implemented source:
  `crates/hashed-ecdl-tensor/src/bin/tensor-multiplier-synth.rs`
- Source-file SHA-256:
  `5816dcfaa9283936dbbefef3b393a6db1886aa7ed81e75d0e29ec3a56095dfb9`
- Cargo lock SHA-256:
  `192c1d7e8bf2c3bbfb084721d192a6ab08d86d67adbb452cc3f79cff70ccfec0`
- Command shape:

  ```text
  tensor-multiplier-synth payload-suffix-two-relocation-rescue <out-dir>
  ```

The command refuses a nonempty output directory. Compiling and testing this
source does not invoke it.

## Shared typed anchor and predecessor replay

Both relocation commands now call one anchor constructor. It rebuilds the
typed width-four baseline, transferred candidate and outer-`AND2` mutation;
exhausts all 256 multiplication assignments; and requires every frozen
candidate, canonical, 4,096-restart order, graph-score, exact-resource and
mutation identity before returning the active canonical IR.

The new command also reads the committed first/repeat predecessor stdout and
compact summary. It requires byte identity and the exact hashes below before
constructing the new corpus:

| Artifact | SHA-256 |
|---|---|
| predecessor report bytes | `835be5c6c4a62c9431ede2b40ccf5f999b938e3fcc1eef99ccc9298cb786afc6` |
| each predecessor stdout | `61488d90fc5b2944a18d9863d90b03e1207040663b187cdaa2cfea6ff05960b6` |
| predecessor `SUMMARY.json` | `9378b3858c10f33781476e33b47b57352f2c58851a42316d51a2aad725ee7303` |

The parser independently requires 28,056 raw and 27,889 unique moves, 22,551
eligible records, both predecessor stream hashes, zero non-rank/rank/qualified
survivors, universal payload failure, the 5,823..7,103-bit range and exactly
thirteen minimum-payload orders. A changed artifact or inconsistent compact
summary stops before new scoring.

## Complete finite corpus

The active order must have 168 edges and the exact frozen suffix at indices
153..167. The generator applies every ordered pair of nonidentity moves to the
evolving 15-edge suffix. It retains the lexicographically smallest
`(from1,to1,from2,to2)` witness for each explicit suffix and then excludes the
anchor and every one-relocation suffix.

Runtime controls require:

- 44,100 raw two-move tuples;
- 196 unique one-relocation suffixes;
- 16,578 unique suffixes reachable within two moves; and
- exactly 16,381 new exact-distance-two suffixes.

Every full order must preserve the immutable 153-edge prefix and the complete
anchor permutation. A domain-separated digest binds every witness, suffix and
full order before structural/resource interpretation. The source-only frozen
test vector is
`2da6f2a95e084f5bb6f9b21f825982a093f84a74b0a458d9a71e6fde353f2ccb`.

## Exact scoring and certification

Every order receives an independently recomputed induced width and integer
table-operation count. Only orders satisfying the unchanged structural gate

```text
width < 12 OR (width == 12 AND exact_operations < 72,542)
```

reach the shared exact `BigUint` rank-off engine. The report retains the full
structural histogram and digest, every eligible resource row, an exact
resource histogram and resource-stream digest. All non-rank survivors are
rerun with the full rank/certificate engine; shared fields must agree exactly.
Selection uses the frozen width, operations, payload, entries, coefficient
bits, multiplications, additions and explicit-order tuple. Enumeration never
stops at the first survivor.

## Source-only controls

- 40/40 scoped release tests pass.
- 221/221 package library release tests pass.
- Binary-scoped release Clippy passes with `-D warnings -A dead_code`; the two
  printed `BitSampleIndex` warnings are inherited library warnings.
- Corpus controls reject a changed immutable prefix, a malformed/nonminimal
  witness, overlap with the anchor and a duplicate-edge anchor.
- The frozen W4 anchor test requires the exact 15-edge suffix as well as the
  existing candidate/order/resource hashes.
- The predecessor test reparses and rehashes both complete stdout captures and
  `SUMMARY.json` without invoking either experiment command.

These are producer checks, not independent verification. `[pcc:unverified]`

## Next custody boundary

Publish and merge this source without outcome artifacts. Only then build a
release runner from the exact merged source and bind its hash, this protocol,
implementation note, predecessor evidence and exactly two fresh local output
paths in a separate remotely visible receipt. Width five remains closed and
S3 remains outside this Git-only lane.
