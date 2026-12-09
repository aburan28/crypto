# BTMS1 joint full-adder SAT rank-rewrite implementation

Implemented: 2026-12-08T18:03:43Z, after outcome-free protocol PR #7376
merged at `33c2b0f77c6a2f3e67fd767a6628b0e2eee60da3`

Status at implementation freeze: source and hard-coded controls only; the
complete command had not been invoked. It was subsequently invoked exactly
twice under merged receipt PR #7378 and stopped `INVALID_CONTROL` at `K=1`
because the self-certifying input CNF makes an empty DRAT proof valid. No
`JFA5` cell, SAT/native corpus or candidate score was admitted. See
[`ATTEMPT1_FAILURE.md`](ATTEMPT1_FAILURE.md); this document remains the
historical source-only binding.

## Source binding

- Protocol SHA-256:
  `4bf37aeae413a26f7ac96fc14ae6adea14521a147bf0e97b4d642ef793085830`
- Registered builder and command dispatch:
  `crates/hashed-ecdl-tensor/src/bin/tensor-multiplier-synth.rs`
- Builder/dispatch SHA-256:
  `0574d2d9c8330515c2637149ccb06fe7a3247ec6749258183398f8e806e67312`
- Frozen census/scoring module:
  `crates/hashed-ecdl-tensor/src/bin/tensor_multiplier_synth/joint_full_adder.rs`
- Census/scoring-module SHA-256:
  `7a5f64e72c6ffa70027538abe1a5592a590560bd69d9c5b3e91d9b93c230d3dd`
- Cargo lock SHA-256:
  `192c1d7e8bf2c3bbfb084721d192a6ab08d86d67adbb452cc3f79cff70ccfec0`
- Source-only PR: #7377.
- Command shape:

  ```text
  tensor-multiplier-synth joint-full-adder-rank-rewrite <toolchain-dir> <out-dir>
  ```

The command rejects a nonempty output directory and requires the frozen
CaDiCaL and `drat-trim` executable hashes. Compiling and testing this source
does not invoke it.

## Strict `JFA5` SAT census

For every exact gate count `K=1..5`, the implementation emits a deterministic
CNF with one-hot operation, ordered distinct-source and ordered-output
selectors. Eight complete local simulations enforce parity and majority,
while separate clauses enforce nonconstant gates and transitive liveness.
Decoded models must satisfy every emitted clause, replay the local truth table
and liveness natively, and pass the frozen canonical serializer.

Every discovered isomorphism class contributes exact selector blockers for
all valid topological numberings. Simulation variables do not enter blockers.
Each blocker artifact records selected variable names, its clause hash and a
cumulative domain-separated digest; runtime checks reconstruct the expected
clause and require the exact `3K+2` negative selector set. Enumeration
continues to a final UNSAT result for every K. The exact cumulative CNF/proof
pair must pass the full, empty and first-accepted-prefix `drat-trim` boundary
control.

Every process has the frozen 2 GiB address-space and 120-second wall limits.
CaDiCaL receives a nonzero formula-derived seed and quiet textual-DRAT mode.
Process records use a zero diagnostic wall field and stable logical path
labels. The checker capture replaces exactly one syntactically valid decimal
verification-time line, preserving every other byte and line ending; zero,
duplicate or malformed timing lines are invalid.

## Independent native census

The native path has separate gate/gadget types, signature evaluation,
liveness validation, permutation generation, partial/full canonicalization,
serialization and corpus hashing. It does not call the SAT decoder,
canonicalizer, blocker builder, CNF code or proof path. The only Boolean
semantics shared with the SAT side are the registered `GateOp` truth tables.

Canonical augmentation extends each operation/source pair through five gates
and de-duplicates only independently canonicalized partial DAG bytes. At every
K it tests all ordered output pairs for exact parity/majority and full
liveness. Runtime admission requires identical sorted bytes, per-K counts and
aggregate digest from the SAT and native paths, plus independent presence of
the planted five-gate full adder. Changing its final `OR2` to `AND2` must fail
both local implementations.

The final K=5 formula is also rebuilt with one planted selector blocker
mutated to an unselected operation literal. A new CaDiCaL call must become SAT
and decode to the planted canonical class. This detects a blocker that merely
appears exhaustive.

## Typed multiplier application and scoring

The registered schoolbook builder now accepts one validated two-output gadget
only at semantic cell `(row=1,column=1)`. Its ordered sum and carry outputs are
routed to the original consumers before final slot padding. All older builder
paths call the same function with no gadget and retain byte-identical behavior.

Every canonical gadget is built, semantically normalized and exhaustively
replayed on all 64 width-three and 256 width-four inputs. Byte-identical
normalized width pairs are scored once while retaining every gadget label.
The command separately reconstructs and fully audits the immutable baseline,
the sum-only predecessor, its outer-`AND2` mutation and the planted
final-`AND2` mutation at both widths. Baseline and predecessor deep structural
and exact resource/rank values must match the committed frozen numbers before
candidate scoring starts.

All unique candidates receive both deterministic 64-restart heuristic arms at
both widths. Only candidates passing both width gates receive all 4,096 deep
restarts for both arms; there is no early success exit. Deep survivors receive
the exact rank-off screen at both widths. Only candidates passing every
non-rank ceiling at both widths receive full rank audits, and screen/full
shared fields must agree exactly. Qualification preserves all original w3/w4
structural, arithmetic, memory and separator-rank ceilings. Width five remains
closed.

## Deterministic artifacts and source-only controls

The complete command is designed to write SAT formulas/models/proofs,
proof-boundary captures, blocker records, both sorted corpora, anchors,
normalized candidates, all score/resource rows, `report.json`, `summary.json`
and a recursive SHA-256 manifest under the supplied directory. Absolute output
paths and wall readings do not enter retained process records. No S3 or secret
relation material is used.

Source-only checks completed without invoking the command:

- 6/6 new hard-coded controls pass in debug and release;
- 46/46 release binary tests pass, including every predecessor relocation and
  exact width-four anchor test;
- 221/221 package library release tests pass; and
- binary-scoped Clippy passes with `-D warnings --no-deps`; the two printed
  `BitSampleIndex` warnings are inherited library warnings.

The new controls freeze planted canonical bytes, quotient an alternate
topological numbering, compare independently implemented native bytes, check
deterministic K=5 CNF/blocker construction, exhaustively replay the planted
whole multiplier at w3/w4, detect the final-AND mutation, and reject malformed
checker timing captures. They do not enumerate a cell or score a corpus.
`[pcc:unverified]`

## Next custody boundary

Merge source-only PR #7377 without outcome artifacts. Then produce two
byte-identical clean release builds from the exact merge, publish a separate
pre-call receipt binding those runners, the protocol, pinned tools,
predecessor artifacts and exactly two fresh local output paths, and only then
invoke the complete command twice. Store resulting evidence in Git; S3 stays
out of scope.
