# Validation receipt

Date: 2026-10-31
Scope: E0 canonical-IR implementation, experiment design, and rendered report; no affected E1 data

## Protocol and structured records

Command:

```text
python3 /workspace/crypto-autoresearcher/tools/experiment_protocol.py \
  validate research/tensor_boolean_breakthrough_20261031/protocol.draft.json
```

Result:

```text
OK: experiment.protocol/v1 research/tensor_boolean_breakthrough_20261031/protocol.draft.json (0 finding(s))
```

`jq empty` passed for both `protocol.draft.json` and `experiment-matrix.json`.

The protocol remains intentionally `draft`. Its power record has `passes: false`, and the binary, image, analysis, runtime, memory, final-cut-cap, final-ladder, protocol-hash, commit, and freeze fields remain unset. No production seeds were derived and no affected rows were generated.

The draft now links the canonical implementation and its
[`E0_IMPLEMENTATION.md`](E0_IMPLEMENTATION.md) receipt. This is not a freeze or
an amendment after data: no E1 data exists.

## Canonical-IR and crate checks

The standalone crate was tested with Rust 1.78.0, its documented toolchain.

```text
cargo test --locked --release
```

Result: exit 0. The run passed 63 library tests and 38 binary/integration tests,
101 total, plus zero doctests. The library set includes all six canonical-IR
tests:

- golden bytes/hash, parse/serialize/recapture identity, total and every
  interface-prefix count, least witness, and functional/direct agreement;
- all five registered mutations;
- explicit untagged-fixture policy;
- explicit rejection of an untyped 17-port closure;
- full tiny decomposition capture with a typed 132-port Fourier relation,
  strict parse/rebuild/recapture, corrupt-program rejection, and sampled
  evaluator parity;
- truncated, trailing, and bad-magic parser controls.

The retained test log had SHA-256
`9a4e04ce6835d5e72bceed330bdede95141664fc56f626b1d46a34ef82a13fd8`.
The longest integration suite, `structured`, passed all seven tests in 182.00
seconds.

```text
cargo clippy --locked --all-targets -- -D warnings
cargo fmt -- --check
```

Both exited 0. Cargo 1.78 emitted its pre-existing warning that
`lints.rust.unexpected_cfgs.check-cfg` is an unused manifest key; clippy emitted
no Rust warning. A pre-existing `width.rs` assignment was changed mechanically
to `clone_from` because the required all-target clippy gate otherwise rejected
it.

## Repository-level library gate

The first root attempt under Cargo 1.78 exited 101 before compilation because
locked `blake3 1.8.7` requires Cargo's Edition 2024 support. The exact gate was
rerun under temporary stable Rust 1.99.1:

```text
cargo +stable test --locked --release --lib
```

Result: exit 101 after 1,675.52 seconds: 5,789 passed, 2 failed, 125 ignored.
The two failures were:

```text
cryptanalysis::ecbench::runner::diagnostic_reap_publication_regression_tests::ok_without_observed_reap_cannot_mark_or_read_sidecars
cryptanalysis::ecbench::runner::diagnostic_reap_publication_regression_tests::publication_collision_preserves_previous_bytes_and_pending_failure
```

Both fail at `DiagnosticSessionClock::begin()` before their test assertions with
`No such file or directory (os error 2)`. This execution host does not expose
`/proc/self/ns/time` or `/proc/self/timens_offsets`, which that constructor
requires. Each failure reproduced under an exact one-test rerun; the first also
reproduced outside the filesystem/network sandbox. The retained root log had
SHA-256
`5d6fb8a62d6b3bf0982f58ece26c17af0ece7eacc9b71acf76521418e6ab3b35`.
The broad root gate is therefore reported as failed, not passed. No failure was
in the changed tensor crate or its tests.

## Figures and PDF

- Graphviz rendered `figures/experiment-funnel.dot` to SVG and PNG successfully.
- Pandoc with pdfLaTeX rendered `REPORT.md` to `report.pdf` successfully.
- `pdftotext` recovered the required Recommendation, first-test, SAT-falsifier, claim-boundary, and evidence sections.
- PDF metadata: 2 US-letter pages, 314,858 bytes.
- SHA-256 of `report.pdf`: `1d312fbda0c4963e0c9ed792c10690f0d1ec81bfb9da0bc9386e717ae61aea24`.
- Both PDF pages and the source PNG were opened. Text, table, labels, arrows, caption, and page boundaries were present without clipping. The wide graph is intended for page-width display and remains zoomable in the PDF.

## Other repository checks

`git diff --check`, JSON parsing, protocol-schema validation, PDF text recovery,
and final two-page visual inspection passed. The required pre-work `conductor
check` was attempted for the crate, study, and session-log scopes and returned
exit 127 because `conductor` is absent. The repository's warn-and-allow path was
used; no reservation was claimed.

This was implementation correctness work, not an authorized performance run,
so no EKS benchmark job was submitted. No benchmark row or experiment export
was generated.

## Evidence status

| Item | Status |
|---|---|
| Experiment portfolio and dependencies | Complete at design scope |
| E1 controlled protocol | Draft, schema-valid |
| A/A, positive, negative and sham controls | Specified |
| SAT/BDD triangulation | Experiment card specified; separate protocol not yet frozen |
| Canonical IR core implementation | Implemented |
| Tiny round-trip/count/prefix/witness controls | Passed |
| Representative typed high-arity capture | Passed on the full tiny decomposition construction |
| Final E1 ladder and fresh-process A/A coverage | Open; generator and ladder are not frozen |
| Optional high-arity selector/custom predicates | Open; strict export rejects them without typed programs |
| Runtime/power preflight | Not started |
| E1 measurements | None |
| Breakthrough or speedup claim | Not established |

## 2026-11-01 exact boundary-census implementation

Scope: native E1 arithmetic instrument and lead-reconciliation report; no
affected E1 data.

### Native validation

Rust 1.78.0 focused release validation passed:

```text
cargo fmt --manifest-path crates/hashed-ecdl-tensor/Cargo.toml -- --check
cargo test --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --release census --lib
cargo check --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --release --bin tensor-census
```

The focused suite passed 4/4 tests. Its randomized property control compared
1,152 deterministic rectangular integer matrices with independent rational
Gaussian elimination. Exact rank-one, rank-two and rank-four controls, a
canonical equality-network contraction, pin rejection and cap exhaustion also
passed.

The complete standalone crate suite then passed under Rust 1.78.0: 117 tests,
0 failures, including 67 library tests, every binary/integration suite and
doc-tests. The existing `structured` integration suite took 181.08 seconds;
no timeout or retry was hidden.

Current stable Rust 1.99.1 passed:

```text
cargo clippy --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --all-targets -- -D warnings
```

Rust 1.78 all-target Clippy stopped on the pre-existing `format_collect`
diagnostic at `panel_driver.rs:238`; no suppression or unrelated edit was
made. The current-stable gate is the same toolchain class used for the prior
E0 all-target lint receipt.

Source SHA-256 values before the final commit were:

```text
9d13c2e1d240190a0be0340fbe6b2bbd83588b05f035731f8c6fbe63b2f34a82  crates/hashed-ecdl-tensor/src/census.rs
215f1255bded298c136388fc7fef311a1aa4cbfee6086e50abd8c4f37e3eed68  crates/hashed-ecdl-tensor/src/bin/tensor-census.rs
```

These identify the locally checked source files, not a frozen experiment
binary or image. The protocol's binary/image fields remain unset.

### Report and visual validation

Graphviz rendered `figures/lead-reconciliation.dot` to SVG. Typst 0.15.0
rendered `search-20261101.typ` to a one-page tagged A4 PDF. `pdftotext`
recovered the outcome, evidence table, implementation checks, requirement
status and sources. The page was rendered to PNG and visually inspected at
original detail: the graph, tables, labels and footer are legible and not
clipped.

```text
e199fac3776beff0cc8901bda25f5b2f7ae44522f72977b5b4bc02352a7ac698  figures/lead-reconciliation.svg
5d4afe4aff86d8239f6d40a39c6b92fb079639974519a80d8cd7ec506a558d54  search-20261101.pdf
```

This is a search/implementation report, not a performance result, so no
`benchmarks/` copy or canonical numeric dashboard point applies.

### Repository-level library gate

The required root command was run under stable Rust 1.99.1:

```text
cargo +stable test --locked --release --lib
```

It exited 101 after 1,774.74 seconds: 5,817 passed, 9 failed and 128 were
ignored. None of the failures is in `hashed-ecdl-tensor` or the files changed
by this slice.

Six failures were caused by the sparse checkout omitting tracked fixtures:
five `cryptanalysis::certicom_dlp::device_tests` stopped at
`tracked gpu/certicom source must be materialized`, and
`committed_version_1_bounds_re_derive_under_their_recorded_version` could not
open its tracked session JSON. After materializing exactly `gpu/certicom` and
`research/ecbench_bounds_challenges_20261006`, their targeted reruns passed
6/6 and 1/1 respectively.

Two diagnostic publication tests failed at clock setup because this execution
host lacks both `/proc/self/ns/time` and `/proc/self/timens_offsets`. An exact
four-test namespace rerun passed the two independent controls and reproduced
these two host-limited failures.

The remaining unrelated failure reproduced in isolation:

```text
cryptanalysis::ic_wide::tests::run_f2m4_is_the_one_word_pipeline
assertion failed: left 13130, right 3757
```

Its exact rerun exited 101 after 157.07 seconds with 0 passed and 1 failed.
The broad root gate is therefore reported as failed, not passed. The complete
changed-crate suite and final focused source gates above pass.

### Remaining evidence gates

No production semantic cut, matched natural/null pair, rank ladder or timing
was generated. The E1 protocol remains draft. The production cut generator,
rewired-null constructor, fresh-process A/A runner, disjoint preflight, power
record, final ladder, source commit and image digest remain open.

## 2026-11-01 semantic-cut and quotient follow-up

Later work implemented the production semantic cut, exact equality-signal
quotient, symmetry-reduced raw rank, typed functional rewiring, and create-once
development runners. The retained result and artifact hashes are in
[`../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md`](../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md).

Focused controls include 48 synthetic quotient tensors checked against every
raw balanced split, direct raw contraction of a fanout fixture, metadata-
absence rejection, semantic-tag mutation, rewired graph replay, draw repeats
and seed mutations. The four held-out natural constructions reproduce exactly.

The full E1 protocol is still not frozen: the arbitrary interior-rewired null,
projected model counter, fresh-process final runner, power record, final ladder,
source commit and image digest remain open. No follow-up timing or speed claim
was admitted.
## 2026-11-01 rigorous boundary-rank bounds

Scope: exact finite lower-bound certificates, architecture-level formal
theorems and a named asymptotic family obstruction. No affected E1 data.

### Formal verification

The standalone Lean project pins Lean 4.35.0, `crypto-lean`
`148f5dc389b341401e06d76abe7783c4ccf42f2e`, and Mathlib
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`.

```text
lake build
tools/lean/proof-gate.sh --out /tmp/tensor-bound-proof-receipts \
  research/tensor_boolean_breakthrough_20261031/lean
lake env leanchecker --fresh TensorBoundaryBounds
```

All commands exited 0. The repository proof gate audited eight theorems: eight
passed, zero failed, and zero used trusted native evaluation. The only
transitive axioms were Mathlib's permitted `propext`, `Classical.choice`, and
`Quot.sound`; the three elementary family transitivity theorems require only
`propext`. Fresh `leanchecker` replay exited 0 with no diagnostic. The proof
gate initially returned `FAIL_no_sources` while the new files were untracked;
after staging those exact sources, the same target passed. This was a discovery
rule issue, not a proof retry or theorem change.

The proof map and exposed hypotheses are in
[`RIGOROUS_BOUNDS.md`](RIGOROUS_BOUNDS.md). No `sorry`, project axiom, or
`native_decide` appears in the project.

### Native certificate verification

Rust 1.78.0 passed formatting, the focused release suite, and the census CLI
build. Current stable Rust passed all-target Clippy with warnings denied.

```text
cargo +1.78.0 fmt --manifest-path crates/hashed-ecdl-tensor/Cargo.toml -- --check
cargo +1.78.0 test --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --release census --lib
cargo +1.78.0 check --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --release --bin tensor-census
cargo +stable clippy --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --locked --all-targets -- -D warnings
```

The focused suite passed 4/4 tests. Its deterministic property control checks
1,152 integer matrices of every shape from 1-by-1 through 6-by-6: exact rank
agrees with independent rational Gaussian elimination and the rank-profile
minor's independently recomputed determinant is nonzero. The equality-network
test independently checks its order-two certificate and rejects a changed
determinant. Cap and pin failures still fail closed.

The complete standalone crate release suite passed 117 tests with zero
failures: 67 library tests, 50 binary/integration tests and zero doc-tests. The
pre-existing exact `structured` integration suite took 183.40 seconds; no
timeout or retry was hidden.

Source hashes for the locally checked files are:

```text
00d91c5e7663a11cbfc37fe15778cd2fab37f949c5aeac9b87144c06ae4a0e80  crates/hashed-ecdl-tensor/src/census.rs
08d9f262662167ee8f8d350a750c457167430b6924b2b55f0e00171a381841ad  crates/hashed-ecdl-tensor/src/bin/tensor-census.rs
e2e21c9ab3dd071fa7af952d8ecfdd32de13e0251df8db377bc487cfe804d3e5  research/tensor_boolean_breakthrough_20261031/lean/TensorBoundaryBounds.lean
```

These identify checked source, not a frozen E1 binary or experiment image.

### Bound diagram and PDF

Graphviz rendered `figures/rigorous-bound-chain.dot` to SVG and PNG. Pandoc
with pdfLaTeX rendered `BOUNDS_REPORT.md` to a one-page US-letter PDF.
`pdftotext` recovered the finite bound, family condition, claim boundary and
reproducibility sections. The page was rendered to PNG and visually inspected:
the graph, formulas, caption and footer are legible and unclipped.

```text
b441c7407f059ac6ead03992837c389bee3460d70ca2c74d678507e8d6aa8282  figures/rigorous-bound-chain.svg
5e6776ef6ba6616c032285422478a6bb509ca9dbc5032c843201b696543320a5  bounds-20261101.pdf
```

### Repository and evidence boundary

`git diff --check` passed. The required pre-edit `conductor check` returned
exit 127 because `conductor` is not installed; the documented warn-and-allow
path was used and no reservation was claimed.

The finite theorem and verifier do not supply the uniform family hypothesis.
No production semantic cut, rank ladder, natural/null comparison, timing, or
benchmark row was generated. The precise open lemma is tracked in
[`problems/hashed-ecdl-boundary-rank-family-lower-bound.md`](../../problems/hashed-ecdl-boundary-rank-family-lower-bound.md).

### Current-head repository-level library gate

The required current-head root command was run under stable Rust:

```text
cargo +stable test --locked --release --lib
```

It exited 101 after 1,856.71 seconds: 5,903 passed, 5 failed and 128 were
ignored. No failure is in `hashed-ecdl-tensor`, the certificate code, or the
formal project. The five failures were:

```text
cryptanalysis::ecbench::optimization::tests::every_live_method_and_parameter_has_an_optimization_policy
cryptanalysis::ecbench::runner::diagnostic_reap_publication_regression_tests::ok_without_observed_reap_cannot_mark_or_read_sidecars
cryptanalysis::ecbench::runner::diagnostic_reap_publication_regression_tests::publication_collision_preserves_previous_bytes_and_pending_failure
cryptanalysis::ic_framework::residual::tests::fused_residual_collector_recovers_and_halves_the_additions_per_step
cryptanalysis::ic_wide::tests::run_f2m4_is_the_one_word_pipeline
```

The two diagnostic publication failures reproduce the documented host limit:
this environment has neither `/proc/self/ns/time` nor
`/proc/self/timens_offsets`. The `ic_wide` mismatch also reproduces the prior
baseline (`13130` versus `3757`). The two additional current-main failures
were rerun exactly and reproduced independently: the optimization registry is
missing `ic.prime_orbit_relations_v1`, and the residual test reports fused
per-step cost `4.900233826968043`. These failures are retained as failures;
the passing standalone and focused gates are not substituted for the required
root result.

## 2026-11-18 semantic relation-rank follow-up

### Scope and source receipt

This follow-up addresses the encoding-independent hashed factor-base slot
relation from Bochum technical report v0.2, Definition 4, Lemmas 9--13,
Theorem 4 and Remark 2. The pinned PDF has SHA-256
`82e273629b437660607117d5e99f400141ed7aa78b25c6749b03651f42deaa11`.
The repository research-KB wrapper was attempted first, but no KB executable
is installed in this environment. The result therefore cites the pinned
primary text and records the unavailable-KB receipt; it does not claim a KB
update.

### Lean and independent checker

The pinned Lean 4.35.0 project was built after adding the semantic relation
matrix, its decomposition set, and the rank/count obstruction:

```text
ELAN_HOME=/tmp/semantic-rank-elan \
PATH=/tmp/semantic-rank-elan/bin:$PATH lake build
```

Result: exit 0, 1,891 jobs. The repository proof gate reported `PASS 14 thm 0
trusted`. An explicit axiom audit of all five new declarations found only
`propext`, `Classical.choice`, and `Quot.sound`. A focused scan found no
`sorry`, `admit`, user `axiom`, or `native_decide` in
`TensorBoundaryBounds.lean`. The independent fresh checker command
`leanchecker --fresh TensorBoundaryBounds` exited 0.

Two theorem claim records were locally checked through the PCC verifier:

```text
PCC-20261118-4717cb: pass (Lean proof gate)
PCC-20261118-e6722e: pass (Lean proof gate)
```

Their signed PCC standing is still `unverified`; local kernel checks are not
reported as signed verification. [pcc:unverified]

### Rendered evidence

Graphviz rendered the matrix-scope split and updated implication graph. Typst
rendered `semantic-rank-20261118.pdf`; Pandoc with pdfLaTeX rerendered the
one-page `bounds-20261101.pdf`. Text extraction recovered the stated
inequalities and scope exclusions. Both PDFs and the updated implication graph
were rendered to images and visually inspected; they are legible and
unclipped.

```text
5fa58116aeb4b3efca8089ef411f560526cde5d7f3671af54dc449e25aec0d8d  semantic-rank-20261118.pdf
5e6776ef6ba6616c032285422478a6bb509ca9dbc5032c843201b696543320a5  bounds-20261101.pdf
b441c7407f059ac6ead03992837c389bee3460d70ca2c74d678507e8d6aa8282  figures/rigorous-bound-chain.svg
```

### Evidence boundary

The checked finite theorem is `rank_Q(A_S) <= #decompositions`; the source
threshold calculation gives expected rank below two in the specified regime.
This excludes an all-seed or nonnegligible-probability exponential lower bound
for a uniformly sampled source seed, but not an exceptional selected seed
sequence. [pcc:unverified] No equivalence with the frozen low-level BTNIR edge matrix is
assumed, and no conclusion is drawn for nonlinear, randomized, approximate,
or separator-avoiding algorithms. No benchmark or performance result was
generated.

### Repository-wide gates in the replacement sparse checkout

`benchrec.py gate` reported the pre-existing stale generated progress report;
this research-only change did not regenerate or cite benchmark records. The
required `cargo test --release --lib` was attempted with a temporary stable
Rust 1.100.0 toolchain after materializing the root source and path
dependencies. It failed during test compilation with 79 diagnostics: the
sparse checkout omits many `include_str!`/`include_bytes!` fixtures, and the
current branch also contains a duplicate test function named
`the_trace_coset_base_on_an_a1_curve_is_affine_and_in_two_e`. No diagnostic
points to the changed Lean or report files. These failures remain failures;
the focused proof gates above are not substituted for the repository-wide
gate.

## 2026-11-18 no-subexponential-ECDLP goal follow-up

### Requested scope and formal boundary

The request was to disprove subexponential ECDLP through a Lean goal.  The
implemented goal takes `SolvesECDLP : (Nat -> Nat) -> Prop` as a parameter and
defines subexponential binary work by eventual domination at every positive
rational exponential rate.  Lean checks the sufficient implication from an
ECDLP-wide positive exponential work floor, and checks the registered
rank/message/work endpoint for a named exact-linear backend.  It also supplies
a countermodel showing that the semantic rank/count premises alone cannot
establish the universal goal. [pcc:unverified]

This does not define a complete real-ECDLP machine semantics or establish the
universal lower bound.  That broader requested conclusion remains open; the
missing hypothesis is a theorem giving every correct admitted ECDLP solver a
positive exponential work floor.

### Kernel checks

The final pinned project build completed successfully with 1,891 jobs.  The
repository proof gate reported:

```text
PASS 20 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The focused hole scan found no `sorry`, `admit`, user `axiom`, or
`native_decide`.  Explicit axiom output for the six new theorems contains only
`propext`, with `Classical.choice` and `Quot.sound` additionally present in the
finite `PUnit` countermodel through standard finite-sum infrastructure.  The
independent command `lake env leanchecker --fresh TensorBoundaryBounds`
exited 0.

Three theorem claims pass the local PCC Lean verifier and retain unverified
signed standing:

```text
PCC-20261118-63eb26  sufficient ECDLP-wide exponential-work bridge
PCC-20261118-ed3d35  registered linear-rank architecture endpoint
PCC-20261118-06e657  semantic-premise countermodel
```

[pcc:unverified]

## 2026-11-30 schedule-specific ECDLP adapter composition

`ECDLPScheduledAdapter.lean` proves that three phase costs which are each
subexponential on the same schedule remain subexponential after their exact
sum and the two-retry charge. It then instantiates the engine phase with
`ConcreteExplicitEngineCost` on `ProductionGrowingSchedule`.

The resulting certificate retains four fields rather than silently claiming
them: semantic correctness, seed-independent round cost, scheduled
relation/linear-algebra cost, and scheduled arity/value-bound setup plus
recovery/verification cost. The `engFullH` theorem receives the selected arity
as a parameter, so it does not charge evaluation of the bounded-search
schedule; that work belongs in the remaining overhead field.
Repository/source search found no checked natural-number operation-count
theorem for `primeHowell`/`fieldHowell`; those files currently establish
correctness specifications. The pinned paper's Section 6 cost discussion is
therefore a source for the intended estimates, not a Lean instantiation.

Validation command and result:

```text
lake build ECDLPScheduledAdapter
Build completed successfully (9700 jobs).
```

The complete staged proof gate reports:

```text
PASS 727 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary axiom audit reported `[propext]` for
`along_schedule_three_phase_two_retry` and
`[propext, Classical.choice, Quot.sound]` for the concrete scheduled adapter
theorem. The temporary file was removed.

[pcc:unverified]

## 2026-11-30 scheduled relation and polynomial-overhead bridges

`ECDLPScheduledPhaseBounds.lean` proves that eventual unboundedness of
`ProductionGrowingSchedule` implies domination of every fixed denominator.
Consequently the exact dense exponent `c*(L/m)` is sublinear on that schedule.
The file separately imports the checked upstream `poly_subexp` theorem and
proves closure under products, yielding a relation envelope

```text
polyCoefficient * (L+1)^degree * 2^(relationCoefficient * (L/m)).
```

It also proves that any fixed polynomial overhead is subexponential on every
schedule. The final adapter theorem consumes pointwise inequalities from the
actual relation and overhead costs to these envelopes, plus semantic
correctness and seed-independent round charging. Those inputs remain
premises: this result does not turn the paper's `p^(3/m+o(1))` notation into
an executable operation-count theorem.

Validation command and result:

```text
lake build ECDLPScheduledPhaseBounds
Build completed successfully (9701 jobs).
```

The complete staged proof gate reports:

```text
PASS 737 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary axiom audit found no project-specific axiom. The unboundedness to
denominator theorem is axiom-free; product closure uses `[propext,
Quot.sound]`; the dense, polynomial, and final composition theorems use the
standard `[propext, Classical.choice, Quot.sound]` set. The temporary audit
file was removed.

[pcc:unverified]

## 2026-11-30 counted prime-order Howell recovery

`MachinePrimeHowellCost.lean` refines the concrete
`PrimeHowell.primeHowell` implementation with an executable natural-number
counter. A pivot scan charges each evaluated row entry plus one zero test. A
successful clearing call charges one inverse, two multiplications and one
subtraction; final recovery charges one negation, one inverse and one
multiplication; the residue-to-integer conversion is charged only on the
successful branch.

The checked value theorem erases this accounting and returns exactly
`PrimeHowell.primeHowell`. Therefore `countedPrimeHowell_spec` obtains the
same exact `ECDLP.L114.HowellSpec`, including both the sound `some` branch and
complete `none` branch. The recursive evaluator bounds close to

```text
PrimeHowellCostBound s = s^3 + 11*s^2 + 39*s + 44
PrimeHowellCostBound s <= 64*(s+1)^3.
```

The counter is path-sensitive; these formulas are conservative worst-case
envelopes because a pivot can be found early and a failed final scan performs
no conversion. They describe the existing function-valued implementation,
whose nested row evaluators can be recomputed on demand. The source-level
linear estimate for an eagerly materialized pair of four-coordinate clearing
passes is therefore a stronger implementation idea, not silently substituted
for this checked bound. The units are algebraic field operations, equality
tests, and one successful conversion—not bit operations for `ZMod`, memory
traffic, or a bound on relation generation.

Validation command and result:

```text
lake build MachinePrimeHowellCost
Build completed successfully (9690 jobs).
```

The complete staged proof gate reports:

```text
PASS 768 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary `#print axioms` audit reported `[propext]` for the exact closed
form and `[propext, Classical.choice, Quot.sound]` for the value,
specification, recursive-cost, and polynomial-envelope theorems. The audit
file was removed.

Sources checked: the repository knowledge-base wrapper was unavailable in
this runtime. Direct primary-source review used Lemma 6.5 and the Section 6.4
cost accounting in the pinned `ECDLPv2/v2/paper.pdf`, plus
`ECDLPv2/L114_Main.lean`, `ECDLPv2/L114_Crt.lean`, and
`MachinePrimeHowell.lean`. Lemma 6.5 supplies the two-coordinate elimination
and final unit-coordinate readout; the paper's dense-elimination estimate is
context, not a substitute for this executable theorem.

[pcc:unverified]

## 2026-11-30 eager prime-order Howell linear bound

`MachinePrimeHowellEagerCost.lean` implements each row as `Vector K 4` and
the complete matrix as `Vector (Vector K 4) s`. Lean 4's `Vector` wraps an
`Array`; `Vector.ofFn` invokes recursive `Array.ofFn`, which evaluates each
indexed entry and pushes it into the output array before returning. The second
pivot scan therefore reads a fully materialized first clearing stage, and the
final scan reads a fully materialized second stage.

The successful clearing branch computes the pivot inverse once. Per row it
computes one multiplier, performs four multiply/subtract coordinate updates,
writes four coordinates, and writes the completed row. Including the pivot
scan, the checked stage envelope is `15*s+1`. Initial materialization costs
`5*s`; final scan/readout costs at most `s+3`; successful residue conversion
costs one. Lean proves

```text
EagerPrimeHowellCostBound s = 36*s+6
(eagerPrimeHowell μ).2 <= 36*s+6.
```

The value proof is independent of the counter: each eager stage projects
exactly to `PrimeHowell.clearStage`, two stages project to
`PrimeHowell.twoStage`, and the final result is exactly
`PrimeHowell.primeHowell`. Consequently `eagerPrimeHowell_spec` proves the
same pinned `ECDLP.L114.HowellSpec` without a new semantic premise.

This unit model charges zero tests, field negation/inversion/multiplication/
subtraction, every outer-row and coordinate array write, and the successful
residue conversion. Array reads and evaluation cost of the supplied input
function are excluded explicitly. No claim is made that one unit is constant
bit time for `ZMod N`; a modular-arithmetic bit-cost bridge remains separate.

Validation command and result:

```text
lake build MachinePrimeHowellEagerCost
Build completed successfully (9691 jobs).
```

The complete staged proof gate, with the eager module present in its explicit
37-module input list, reports:

```text
PASS 791 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary `#print axioms` audit reported `[propext]` for the exact linear
closed form and `[propext, Classical.choice, Quot.sound]` for the stage-value,
final-value, specification, and linear-cost theorems. The audit file was
removed.

Sources checked: the repository KB wrapper was unavailable. Direct review used
Lemma 6.5 and Section 6.4 of the pinned `ECDLPv2/v2/paper.pdf`, the merged
`MachinePrimeHowell.lean` and `MachinePrimeHowellCost.lean`, and Lean 4's
`Init/Data/Vector/Basic.lean` plus `Init/Data/Array/Basic.lean` definitions of
`Vector`, `Vector.ofFn`, and `Array.ofFn`.

[pcc:unverified]

## 2026-11-30 conditional eager Howell bit-work bridge

`MachinePrimeHowellBitCost.lean` converts the checked eager count into an
explicit conditional bit-work theorem without assigning constant bit time to
`ZMod` operations. `HowellUnitBitCost` is the maximum of five supplied prices:
modular ring arithmetic, modular inverse, zero test, array write, and residue
conversion. Thus the concrete solver call obeys

```text
EagerPrimeHowellBitWork <=
  (36*s+6) * max(ring, inverse, zero-test, write, conversion).
```

The theorem `eagerPrimeHowellBitWork_le_scheduled` connects that actual call
to `EagerHowellScheduledBitWork` under the sole shape premise
`s <= rows m L`. Given

```text
rows m L <= C_r * (L+1)^d_r
each supplied unit cost m L <= C_u * (L+1)^d_u,
```

`eagerPrimeHowellBitWork_le_lengthPolynomial` and
`eagerHowellScheduledBitWork_le_lengthPolynomial` prove the common envelope

```text
((36*C_r+6)*C_u) * (L+1)^(d_r+d_u).
```

The scheduled Howell phase is consequently subexponential on
`ProductionGrowingSchedule`. The final adapter theorem fills this component
while preserving the relation bound, other overhead bound, semantic
correctness, and retry seed-independence as explicit premises. The five unit
cost bounds and the polynomial row bound are also premises: the theorem does
not establish a Turing-machine runtime for Mathlib's evaluator. In particular,
the pinned `ZMod.inv` delegates to `Nat.gcdA`, for which the reviewed source
contains correctness but no checked bit-runtime theorem.

Validation command and result:

```text
lake build MachinePrimeHowellBitCost
Build completed successfully (9704 jobs).
```

A temporary `#print axioms` audit reported `[propext]` for the pure scheduled
polynomial envelope and `[propext, Classical.choice, Quot.sound]` for the
fixed-solver, actual-to-scheduled, actual polynomial, scheduled asymptotic, and
adapter theorems. The audit file was removed.

Repository gates on the committed result branch reported:

```text
tools/lean/lean-health.sh --diff origin/main
lean-health: 2 changed file(s), 0 advisory note(s) (never blocking)

python3 tools/prepush_research_gate.py --base origin/main
STATUS: OK (base=origin/main, claims_touched=0, unverified=0, added_md=0)

tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
PASS                    800 thm   0 trusted  research/tensor_boolean_breakthrough_20261031/lean
```

The proof-gate process list explicitly contained `MachinePrimeHowellBitCost`.

Sources checked: the repository KB wrapper was unavailable. Direct pinned
source review used `TensorBoundaryBounds.lean`,
`ECDLPScheduledPhaseBounds.lean`, `MachinePrimeHowellEagerCost.lean`, and
Mathlib's `Data/ZMod/Basic.lean` implementation of `ZMod.inv` via `Nat.gcdA`.

[pcc:unverified]

## 2026-11-30 four-row prime-order Howell specialization

`MachinePrimeHowellRowBound.lean` discharges the scheduled row-count premise
for the pinned formal prime-order machine. The machine parameter `s` is the
cardinality of the local kernel-row family supplied to Howell. The checked
prime-order success theorem accepts every `s >= 4`; specializing it to `s=4`
gives an actual `Fin 4 -> Fin 4 -> ZMod N` eager solver input and preserves the
existing coverage, draw-count, group, and final-verification premises.

The scheduled row function is definitionally constant:

```text
PrimeOrderHowellRows m L = 4
PrimeOrderHowellRows m L <= 4 * (L+1)^0.
```

Consequently, the eager unit envelope is `36*4+6 = 150`. Given the same five
common polynomial unit-cost bounds as the preceding bridge, Lean proves

```text
EagerHowellScheduledBitWork <=
  (150*C_u) * (L+1)^d_u.
```

The schedule theorem and adapter specialization therefore have no row-growth
hypothesis. Modular ring/inverse/test/write/conversion bounds, relation cost,
other overhead, semantic correctness, and retry seed-independence remain
explicit.

This is specifically a specialization of the pinned Lean machine. Direct
review of Section 6.4 and Algorithm H in the pinned paper found the displayed
choice `s >= 12`; no claim is made that the paper itself selects four rows.
The upstream Lean theorem `ECDLP.L116.genBound_primePow` proves the formal
failure envelope `2*l^(3-s)` and the local repository's prime-order schedule
requires only `s >= 4`, which is the checked basis for this specialization.

Validation command and result:

```text
lake build MachinePrimeHowellRowBound
Build completed successfully (9705 jobs).
```

A temporary `#print axioms` audit reported `[propext, Quot.sound]` for the
constant row and scheduled polynomial theorems, and
`[propext, Classical.choice, Quot.sound]` for the fixed eager bit-work,
adapter, and four-row machine-output theorems. The audit file was removed.

Repository gates on the committed result branch reported:

```text
tools/lean/lean-health.sh --diff origin/main
lean-health: 2 changed file(s), 0 advisory note(s) (never blocking)

python3 tools/prepush_research_gate.py --base origin/main
STATUS: OK (base=origin/main, claims_touched=0, unverified=0, added_md=0)

tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
PASS                    808 thm   0 trusted  research/tensor_boolean_breakthrough_20261031/lean
```

The proof-gate process list explicitly contained
`MachinePrimeHowellRowBound` among 38 modules.

Sources checked: the repository KB wrapper was unavailable. Direct review used
the pinned `v2/paper.pdf` Section 6.4 and Lemma 6.5,
`ECDLPv2/L116_Main.lean`, `MachineParameterSchedule.lean`,
`MachinePrimeOrderOutput.lean`, `MachinePrimeHowell.lean`, and
`MachinePrimeHowellBitCost.lean`.

[pcc:unverified]

## 2026-11-30 fixed-width prime-modulus Boolean multiplication

`MachinePrimeModularGates.lean` replaces the modular-multiplication price in
the four-row Fermat Howell bridge with an explicit Boolean circuit. The word
width is `q+1` for a modulus `N<2^q`. One modular addition consists of a
five-gate-per-bit ripple addition, a six-gate-per-bit complement/carry
subtraction, and a three-gate-per-bit mux, for exactly `14*(q+1)` gates.
Double-and-add uses two modular additions and one one-gate-per-bit mask for
each of `q` multiplier bits, hence exactly `29*(q+1)*q` emitted XOR/AND/OR
gates.

The proof map is:

| Claim | Lean declaration | Exact hypotheses / status |
|---|---|---|
| modular-add value | `modAddWord_nat` | `0<N`, `2*N<=2^width`, both inputs `<N`; verified |
| modular-add residue | `modAddWord_nat_lt` | same hypotheses; verified |
| exact modular-add count | `modAddWord_gates` | none; verified equality `14*width` |
| multiplier value | `modMulBits_nat` | `0<N`, capacity, multiplicand `<N`; verified |
| multiplier residue | `modMulBits_nat_lt` | same hypotheses; verified |
| exact multiplier count | `modMulBits_gates` | none; verified equality `29*width*bits.length` |
| canonical `ZMod` value | `canonicalPrimeModMulCircuit_value` | `[NeZero N]`; verified |
| canonical exact count | `canonicalPrimeModMulCircuit_gates` | `[NeZero N]`; verified equality `29*(size N+1)*size N` |
| scheduled price | `canonicalPrimeModMulCircuit_gates_le_scheduled` | `size N<=L`; verified |
| quadratic price envelope | `primeModMulGateCost_le_lengthQuadratic` | none; verified |
| Howell schedule | `fourRowConcretePrimeModHowell_along_production_schedule` | polynomial bounds for add/test/write/conversion only; verified |
| adapter composition | `concretePrimeModHowell_bit_bounds_imply_adapter_subexponential` | relation, overhead, semantics, retry, and four non-multiplication bounds remain; verified |

The count deliberately excludes input bit extraction, representation
conversion, list storage/indexing/allocation, and memory. Those costs and the
other adapter premises above remain visible; this theorem does not equate a
gate count with a complete machine runtime.

Sources checked: the KB MCP and repository wrapper were unavailable. Direct
review used repository-history commit
`d96ab324b559024e40a92cc4e9de5729bc08827d` (the prior five-gate full-adder,
ripple-add, and power-of-two word multiplier), pinned
`Mathlib/Data/Nat/Size.lean`, Lean's `Nat.mod_eq_sub_mod`, and the preceding
`MachinePrimeHowellFermatInverse.lean` bridge.

Validation commands and results on the reconciled result branch:

```text
lake build MachinePrimeModularGates
Build completed successfully (9706 jobs).

lake build
Build completed successfully (9708 jobs).

tools/lean/lean-health.sh --diff origin/main
lean-health: 2 changed file(s), 0 advisory note(s) (never blocking)

python3 tools/prepush_research_gate.py --base origin/main
STATUS: OK (base=origin/main, claims_touched=0, unverified=0, added_md=0)

tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
PASS                    933 thm   0 trusted  research/tensor_boolean_breakthrough_20261031/lean
```

The complete proof-gate root list contained `MachinePrimeModularGates` among
40 modules. A temporary ten-endpoint `#print axioms` audit reported
`[propext, Classical.choice, Quot.sound]` for the circuit semantics/counts,
canonical multiplier, scheduled bridge, and adapter; the pure quadratic price
bound used `[propext]`. No `sorryAx`, custom axiom, or trusted native decision
appeared, and the temporary audit file was removed.

[pcc:unverified]

## 2026-11-30 explicit growing-arity production schedule

Requested scope was a growing-arity upper bound for the production `UniReq`
exponent and a concrete engine-phase instantiation without importing hidden
fixed-arity constants. `GrowingArityDiagonalSchedule.lean` supplies:

| Requirement | Evidence | Status |
|---|---|---|
| Explicit production exponent | `ProductionExplicitExponent r L = 16*(edgeFamily r).Zu L+127` | Verified |
| Production requirement | `productionExplicitExponent_req` | Verified |
| Executable schedule | `ProductionGrowingSchedule` bounded search | Verified definition |
| Schedule grows without bound | `productionGrowingSchedule_eventually_unbounded` | Verified |
| Complete scheduled envelope | `concreteExplicitEngineCost_along_schedule` | Verified |
| Actual complete engine runtime | `concrete_full_engine_explicit_growing_arity_subexponential` | Verified |
| End-to-end prime-field ECDLP runtime | Relation/linear-algebra, recovery/verification, and adapter composition | Open |

Validation command and result:

```text
lake build GrowingArityDiagonalSchedule
Build completed successfully (9699 jobs).
```

The complete staged proof gate reports:

```text
PASS 721 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary axiom audit reported:

```text
ProductionExplicitExponent: [propext, Quot.sound]
ProductionGrowingSchedule: [propext, Quot.sound]
productionExplicitExponent_req: [propext, Classical.choice, Quot.sound]
productionGrowingSchedule_eventually_unbounded: [propext, Classical.choice, Quot.sound]
concreteExplicitEngineCost_along_schedule: [propext, Classical.choice, Quot.sound]
concrete_full_engine_explicit_growing_arity_subexponential:
  [propext, Classical.choice, Quot.sound]
```

Thus the exponent and bounded-search schedule definitions do not select
fixed-row constants. The proofs use the standard Mathlib axiom set through
the upstream asymptotic lemmas. The temporary audit file was removed.

Sources checked were the pinned `L60_Exp2`, `L60_Exp3`, `L60_Main`,
`L65_Fam`, `L65_Spec`, and `ECDLPFullEngineEnvelope` sources. In particular,
`uni_exp_gen` constructs the explicit witness `F.Zu`; the new proof exposes
that witness instead of applying the existential interface opaquely.

[pcc:unverified]

## 2026-11-30 ECDLP adapter phase/retry cost composition

The local sources checked before implementation were
`GrowingArityQuantifierGap.lean`, `UniformScheduleBalance.lean`,
`UniformEngineCertificate.lean`, `MachinePrimeRetry.lean`, and the pinned
external theorem audit in `UNIFORM_ENGINE_SOURCE_AUDIT.md`.  The repository
research-KB wrapper was unavailable, so no KB search result is claimed.

`ECDLPAdapterCost.lean` adds an exact consumer certificate and proves:

- the half-density geometric retry theorem implies fixed-round expected work
  at most `2 * roundCost`;
- three phase bounds `cost_i <= 2^e_i` imply the two-retry envelope is at most
  `2^(3 + e_engine + e_relation + e_overhead)`;
- one uniform threshold for the three phase bounds produces an
  `EventualUniformBinaryExponentBound`;
- the exact balanced phase exponents and the existing schedule hypotheses
  yield `AlongScheduleSubexponential`, paired with the certificate's supplied
  semantic-correctness proof.

Validation command and result:

```text
lake build ECDLPAdapterCost
Build completed successfully (9696 jobs).
```

The complete scoped repository proof gate reports:

```text
PASS 689 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`tools/lean/lean-health.sh --diff origin/main` reports two changed Lean-project
files and zero advisory notes.  The research gate reports `STATUS: OK` with no
touched claims, unverified debt, or new standalone research Markdown file.

A temporary audit module imported the target and ran `#print axioms`:

```text
'TensorBoundaryBounds.half_density_retry_expected_work' depends on axioms:
  [propext, Classical.choice, Quot.sound]
'TensorBoundaryBounds.two_retry_three_phase_bound' depends on axioms:
  [propext, Quot.sound]
'TensorBoundaryBounds.ECDLPAdapterCostCertificate.eventual_uniform_bound'
  depends on axioms: [propext, Quot.sound]
'TensorBoundaryBounds.balanced_adapter_certificate_implies_subexponential'
  depends on axioms: [propext, Classical.choice, Quot.sound]
```

The temporary module was removed after the audit.  The result proves the
generic cost composition.  The concrete ECDLP network semantics, (E)/(N)
instantiation, the three phase bounds, and fixed per-seed round-cost premise
are not supplied by this theorem.  An additional command, `lake env
leanchecker --fresh ECDLPAdapterCost`, remained CPU-active and silent for
approximately 23 minutes and was manually interrupted; it is not credited as
a passing check. [pcc:unverified]

No performance run, ECDLP solve, benchmark record, progress point, or
leaderboard change was produced.

## 2026-11-30 concrete ECDLP network adapter and uniform local costs

Source review corrected an earlier overly broad gap statement. The pinned
`ECDLP` dependency already contains the concrete clamped prime-field edge
network and its fixed-arity semantic proof. The new
`ECDLPConcreteNetworkAdapter.lean` exposes the strongest all-arity facts
without changing their quantifiers:

- `concrete_network_semantics_all_arities` proves `EdgeNetValueF` for the
  actual `edgeCoreFL_real2 r` at every `1 ≤ r`;
- `concrete_network_size_bounds` gives at most
  `828*(r+1)*Xs(n)^2` nodes and total weight at most
  `1544832*(r+1)*Xs(n)^4`;
- `concrete_node_expression_costs` uses `FieldsAt.bnd`, `ExSyn 200`, and
  `cost_le_PBD` to bound each of `sz`, `W`, `c`, `l`, and `r` by
  `PB 200 V`, uniformly in arity;
- `concrete_long_engine_uniform_coefficient` opens the witness constructed
  by `uniCF_cost'` and proves the long command costs at most
  `200*(4*4096^200)^4*(V+1)^4808`, with neither coefficient nor degree
  depending on `r`;
- `concrete_threshold_uniform_bound` proves
  `T1 r ≤ (4*1544832^4+22)*(V+1)^4` under `r ≤ n ≤ V`.

Validation command and result:

```text
lake build ECDLPConcreteNetworkAdapter
Build completed successfully (9697 jobs).
```

The complete staged proof gate reports:

```text
PASS 695 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`tools/lean/lean-health.sh --diff origin/main` reports two changed Lean
project files and zero advisory notes. `prepush_research_gate.py` reports
`STATUS: OK` with no touched claims, unverified debt, or new standalone
research Markdown file.

A temporary audit module printed the axioms of all five public theorems.
Each depends only on:

```text
[propext, Classical.choice, Quot.sound]
```

The audit module was removed. A proposed monolithic theorem combining the
short lookup and long counting branches of `engFullH` was not retained:
although both branch inequalities reduced to the checked bounds above,
kernel checking repeatedly reached the deterministic heartbeat limit and
approximately 10–15 GB resident memory. It is an open proof-engineering
obligation, not a credited theorem.

This component establishes concrete semantics, exact network size, uniform
local expression cost, and an explicit arity-independent long-engine
coefficient. It does not yet instantiate `ECDLPAdapterCostCertificate`: the
scheduled `UniReq` value bound, complete wrapper, relation generation/dense
linear algebra, recovery/verification phase, and paper assumptions (E)/(N)
still require an end-to-end bridge. No ECDLP solve or benchmark is claimed.
[pcc:unverified]

## 2026-11-30 complete concrete wrapper and fixed-arity rate

`ECDLPFullEngineEnvelope.lean` avoids the monolithic kernel expansion above
by proving the lookup and counting branch costs separately. It checks:

- the complete concrete `engFullH` wrapper costs at most
  `ConcreteFullEngineEnvelope V` under `Good`, `FrameIn'`, `r <= inputLength`,
  and the production `(edgeFamily r).UniReq V inputLength`;
- the two envelope terms are absorbed by one arity-independent coefficient
  times `(V+1)^4808`;
- for every fixed `r` and every `k >= 1`, there is a constant `C` such that
  every admitted concrete call costs at most `C*2^(inputLength/k)`; the
  quantifier order is exactly `forall r, forall k, exists C`;
- every production `UniReq (2^Z) n` necessarily has
  `20532*(r+1)*Xs(n)^3 <= Z`; if additionally
  `Z <= c*(n/(r+1))`, then
  `20532*(r+1)^2*Xs(n)^3 <= c*n`.

Validation command and result:

```text
lake build ECDLPFullEngineEnvelope
Build completed successfully (9698 jobs).
```

The complete staged proof gate reports:

```text
PASS 705 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

A temporary axiom audit printed exactly
`[propext, Classical.choice, Quot.sound]` for the complete wrapper, fixed-arity
runtime theorem, requirement lower bound, and balanced-scale consequence; the
temporary file was removed.

The source review used the pinned definitions `NetFamily.UniReq`,
`NetFamily.uniReq_expG`, `EdgeReq`, `Pb`, and `Wm`. The research-KB and
Conductor executables were unavailable in this runtime. The result closes the
complete-wrapper proof-engineering gap and makes the necessary arity scale
kernel-checked. It does not supply the growing-arity `UniReq` upper bound or
the relation/linear-algebra and recovery/verification phase certificates.
[pcc:unverified]

## 2026-11-18 fixed-arity universal-scheduler follow-up

The instance-gate assembly probe type-checked before the module edit. The final
pinned project build completed successfully with 2,153 jobs. The repository
proof gate reported:

```text
PASS 22 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The focused source scan found no `sorry`, `admit`, `sorryAx`, custom `axiom`,
or `native_decide`. Explicit axiom output is:

```text
polynomialUniversalSchedulerIsSubexponential: [propext]
geometricSchedulerTailBound: [propext, Classical.choice, Quot.sound]
```

The independent command `lake env leanchecker --fresh TensorBoundaryBounds`
exited 0. The first invocation from the repository root failed because that
directory has no pinned Lake toolchain; the recorded successful command ran
from `research/tensor_boolean_breakthrough_20261031/lean`.

Two theorem claims pass the local PCC Lean verifier and retain unverified
signed standing:

```text
PCC-20261118-546652  polynomial universal-scheduler asymptotic endpoint
PCC-20261118-ed2042  exact geometric scheduler-tail sum
```

[pcc:unverified] Two earlier append-only claim attempts omitted the required
declaration hashes (`PCC-20261118-d64e6f` and `PCC-20261118-5c631f`); their
local verifiers fail closed and they are not cited as evidence.

## 2026-11-18 corrected finite coverage follow-up

The first-moment and event-intersection assembly probe type-checked before the
module edit. The final pinned project build completed successfully with 2,153
jobs, and the repository proof gate reported:

```text
PASS 24 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

Both new theorems have the standard axiom set `[propext, Classical.choice,
Quot.sound]`. The independent command
`lake env leanchecker --fresh TensorBoundaryBounds` exited 0. Claims
`PCC-20261118-07b50f` and `PCC-20261118-aee405` pass their local Lean
verifiers and retain unverified signed standing. [pcc:unverified]

The checked scope is finite counting only. The character-sum estimate and
energy Markov bound needed for the elliptic dilation family remain external
instance obligations.

## 2026-11-19 energy-composition follow-up

The factor-12 Markov and composed coverage assembly probe type-checked before
the module edit. The pinned project build completed successfully with 2,153
jobs, and the repository proof gate reported:

```text
PASS 26 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

Both new declarations have the standard axiom set `[propext,
Classical.choice, Quot.sound]`. The independent fresh checker exited 0.
Claims `PCC-20261119-1fd609` and `PCC-20261119-5bbc92` pass their local Lean
verifiers and retain unverified signed standing. [pcc:unverified]

The composed theorem leaves exactly two supplied finite-sum hypotheses: the
factor-base first moment and the total energy upper bound. Establishing those
for the dilation family remains outside this generic formalization.

## 2026-11-19 planted-diagonal counting follow-up

The polynomial-root, characteristic-polynomial, injective-encoding,
bounded-residue, finite-union and `7/8` survival assembly probes type-checked
before the module edits. The final pinned project build completed successfully
with 2,186 jobs, and the repository proof gate
reported:

```text
PASS 33 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The root/counting declarations have the standard axiom set `[propext,
Classical.choice, Quot.sound]`; `zmodNatCastInjectiveOnFin` uses only
`[propext, Quot.sound]`. The independent command
`lake env leanchecker --fresh TensorBoundaryBounds` exited 0. Claims
`PCC-20261119-d2e9ce`, `PCC-20261119-b68c62`, `PCC-20261119-698c76`, and
`PCC-20261119-5e863b`, together with residue claims
`PCC-20261119-5adae9`, `PCC-20261119-7817f3`, and
`PCC-20261119-b9e430`, pass their local Lean verifiers and retain unverified
signed standing. [pcc:unverified]

The checked scope is the determinant root count, bounded natural-residue
injection and finite cardinality arithmetic. The paper-specific proof that each
failed planting yields one of the singular residual blocks, and the transcript
independence making those blocks independent of the shift, remain outside this
formalization.

### Pinned upstream v2 planting and round modules

The omitted `v2/lean` tree was materialized from exact source commit
`d1deb5abe008e981206ed58cbd83012b6afc3740`. After fetching the pinned Mathlib
cache, these declared targets built successfully:

```text
lake build ECDLPv2.L114_Plant  # 9,050 jobs
lake build ECDLPv2.L114_Main   # 9,057 jobs
```

An explicit audit imported `ECDLPv2.L114_Main` and printed axioms for
`det_sub_scalar`, `bad_nu_le`, `bad_nu_union`, `block_isUnit`,
`planted_kernel`, `double_count`, `trans_count_indep`, `round_failure_le`, and
`round_output`. Every declaration reports exactly `[propext,
Classical.choice, Quot.sound]`. Source hashes are:

```text
9e98de7e7347505427643dd57dc2be513a58cb1dd11c0a24fbceec3b6c74ac3f  L114_Plant.lean
378057e83147933551ff574be80e485220f867201a1db357f682fccc4b169109  L114_Trans.lean
f247462fc4a23d8e2f4134d768b3e7072e2aba2a263c249c2c9180c173a34b39  L114_Main.lean
```

This closes the previously reported transcript-independence and
failed-planting-to-singular-block formal gaps. The upstream round theorem is
still parameterized by explicit coverage, generation, cap and procedure
interfaces, and the expected sparse Wiedemann--Dixon bit-cost claim is not a
conclusion of these finite theorems. [pcc:unverified]

## 2026-11-19 fixed-numerator dense-route follow-up

An assembly probe first checked the generic conversion from a fixed numerator
divided by arity to the existing vanishing-rate family interface. The final
pinned project build completed successfully with 2,186 jobs, and the repository
proof gate reported:

```text
PASS 34 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`fixedNumeratorCandidateFamilyHasVanishingRate` depends only on `[propext]`.
The independent command
`lake env leanchecker --fresh TensorBoundaryBounds` exited 0. Claim
`PCC-20261119-76300b` passes its local Lean verifier and retains unverified
signed standing. [pcc:unverified]

The theorem chooses `m = numerator * degree * b + 1` for a requested positive
rational exponent `a / b`. It therefore applies to every fixed numerator,
including the numerator `3` in Kaarelson's unrestricted dense Theorem 5. On the
paper's stated scope, that theorem covers every nonsingular prime-field curve,
arbitrary group order and structure, and every valid `P, Q`, using dense
elimination with expected time `p^(3/m+o(1))`. Consequently sparse
Wiedemann--Dixon is not an obligation for the qualitative subexponential
diagonal; it is needed only to retain the sharper planted exponent
`p^(2/m+o(1))`.

The checked local theorem is a quantifier and natural-arithmetic conversion. It
does not verify the paper-to-machine instantiation of Theorem 5, its concrete
bit costs, the curve-specific coverage estimates, or the universal
interpreter's implementation. Those remain explicit external obligations.

## 2026-11-19 pinned concrete dense-round follow-up

The exact pinned v2 tree contains concrete row, adaptive-cap and generation
modules beyond the previously audited abstract round. With the pinned Mathlib
cache, the following targets built together:

```text
lake build ECDLPv2.L116_Alg ECDLPv2.L116_Chernoff ECDLPv2.L116_Main
# Build completed successfully (9,067 jobs).
```

An explicit audit imported those targets and printed axioms for
`algSpec_row_rel`, `cap_bound`, `gen_two_prod`, `gen_two_explicit`,
`evG_surjective_of_closure`, `hsurj_of_pair`, and `genBound_primePow`. Every
declaration reports exactly `[propext, Classical.choice, Quot.sound]`. The
source hashes are:

```text
6fd6e5267b98ff3c730888835c3020528713b75e3db283e74b063a2f422d6667  L116_Alg.lean
d95c55f402b699f3e2a093d24b9d20190117dc458c6dc5567a457c5dc536ec70  L116_Chernoff.lean
e4d970303f43f75701347e50eef9f042dd9a337df7c95d1c2892fb8709f398bf  L116_Main.lean
```

This checks that the actual first-accepted-row collector has the required row
relations, the history-dependent oracle satisfies the finite Chernoff cap once
a coverage fraction is supplied, a generating pair makes tag evaluation
surjective, and the prime-power lattice generation hypothesis is discharged.
It does not supply the curve-specific coverage fraction, bind the decomposition
machine to `hOrc`, implement the `HowellSpec` procedure with bit costs, or
formalize the expected-time outer restart loop. [pcc:unverified]

### Uniform-generator expectation

The additional exact target `ECDLPv2.L118_Tot` built successfully with 9,065
jobs. Axiom output for `prod_ratio_le`, `card_primeFactors_le_log`,
`totient_ge`, `gen_two_log`, and `gen_two_trials` is exactly `[propext,
Classical.choice, Quot.sound]`. Its source hash is:

```text
f7a1c4817f76a5f7a463a0f6f3e84798c05f6132cef53b904d41f0112cead4de  L118_Tot.lean
```

`gen_two_trials` proves that two uniform samples from a rank-two finite abelian
group require at most `(16/5) * (1 + log₂ |G|)` trials in reciprocal-probability
form. The concrete curve algorithm samples affine points with a stated
near-uniform lower bound rather than sampling all of `G` uniformly. A
constant-factor transfer from that sampler to the uniform theorem is still an
external obligation. [pcc:unverified]

### Near-uniform pair-event transfer

An assembly probe for the division-free weighted pair count type-checked before
the module edit. The pinned project build completed with 2,186 jobs, and the
repository proof gate reported:

```text
PASS 36 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`weightedPairEventLower` and `nearUniformPairEventTransfer` have the standard
axiom set `[propext, Classical.choice, Quot.sound]`. The independent command
`lake env leanchecker --fresh TensorBoundaryBounds` exited 0. Claims
`PCC-20261119-da3506` and `PCC-20261119-a2fecb` pass their local Lean verifiers
and retain unverified signed standing. [pcc:unverified]

The endpoint proves the exact natural inequality [pcc:unverified]

```text
total^2 * goodPairs <= distortion^2 * |Output|^2 * weightedGoodPairs
```

from a common fibre floor and
`total <= distortion * |Output| * lower`. It makes no division or positivity
assumptions. The curve sampler still needs a concrete finite seed encoding and
a positive fibre for the identity; adding a separate identity branch preserves
the asymptotic cost but is not instantiated by this generic theorem.

[pcc:unverified] Two claim records created without the required declaration
hashes (`PCC-20261119-fa8515` and `PCC-20261119-8212b4`) fail closed, remain in
the append-only ledger, and are not cited as evidence.

## 2026-11-19 dense cubic exponent follow-up

The natural-power assembly probe type-checked before the module edit. The
pinned project build completed with 2,186 jobs, and the proof gate reported:

```text
PASS 37 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`denseCubicRowBoundAtFixedArity` depends only on `[propext, Quot.sound]`. The
independent fresh checker exited 0. Claim `PCC-20261119-77d40e` passes its local
Lean verifier and retains unverified signed standing. [pcc:unverified]

The theorem proves `rows^(3m) <= 3^(3m) p^3` from `rows <= 3X` and `X^m <= p`.
[pcc:unverified]

This is the exact natural form of the dense `p^(3/m)` exponent. It does not
implement the Howell procedure, count its ring operations, or bound operand
bit lengths.

## 2026-11-19 Bird planted-dense fallback follow-up

The pinned Mathlib dependency is commit
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. Its Bird sources hash to:

```text
fa690f7f31bdb3108c61c7c4aca62f56182732728a8928e793c2a5b743a4ba54  Bird/Defs.lean
e36d1901d2279de39d4cb702625ac1c6defaae30eaaba372260c8a1551369fc1  Bird/Correctness.lean
```

An assembly probe established the concrete `ZMod` inverse statement before it
was added to the module. The pinned project build completed with 2,188 jobs,
and the proof gate reported:

```text
PASS 44 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The axiom readback is `[propext, Classical.choice, Quot.sound]` for
`det_eq_birdMatrixDet`, `birdAdjugate_eq_adjugate`, and
`birdZModInverse_eq_inv`, and `[propext, Quot.sound]` for
`birdSixthPowerRowBoundAtFixedArity`. The independent fresh checker exited 0.
Claims `PCC-20261119-7f673b`, `PCC-20261119-de3426`,
`PCC-20261119-cfa7f9`, and `PCC-20261119-598c61` pass their local Lean
verifiers and retain unverified signed standing. [pcc:unverified]

The checked content is determinant value correctness, cofactor/adjugate
correctness, equality of an executable `ZMod` Bird inverse with the canonical
matrix inverse under `IsUnit A.det`, and the exact numerator-6 natural-power
bound. The advertised `O(n^4)` determinant runtime is not kernel-checked by
Mathlib's function-valued implementation. An eager array refinement and
operation counter are still required before multiplying that cost by `n^2`
cofactors and claiming an executable `O(n^6)` planted inverse. Operand bit
costs and the upstream planted-block binding also remain open. [pcc:unverified]

The first inverse claim record, `PCC-20261119-46d8c7`, omitted the mandatory
declaration hash and fails closed. It remains uncited in the append-only
ledger; corrected hash-bound claim `PCC-20261119-598c61` was issued and
verified. [pcc:unverified]

## 2026-11-19 eager Bird operation-count follow-up

The array-backed value-refinement probe and the instrumented scalar-count probe
both type-checked before integration. The pinned project build again completed
with 2,188 jobs, and the proof gate reported:

```text
PASS 77 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

`eagerBirdDet_eq_det` proves that materializing each recurrence state in a
length-`n^2` vector preserves the determinant. `countedBirdStepEntry_value`
connects the instrumented scalar formula to `BirdDet.stepEntry`, and
`countedBirdStepEntry_ops` proves the exact `3(n-i-1)+3` count. Summation gives
`eagerBirdDetRingOps_le_quartic`; multiplying by all `n^2` cofactors gives
`eagerBirdAdjugateRingOps_le_sixth`. All audited declarations use only
`propext`, `Classical.choice`, and `Quot.sound` (some omit
`Classical.choice`). The independent fresh checker exited 0.
[pcc:unverified]

Claims `PCC-20261119-2b2b04`, `PCC-20261119-8d6681`,
`PCC-20261119-fa515d`, and `PCC-20261119-84b10b` pass their local Lean
verifiers and retain unverified signed standing. The model counts scalar-ring
addition, multiplication, and negation. It deliberately excludes array
allocation, integer indexing, operand bit cost, concrete `ZMod` inversion cost,
and the binding of the upstream planted block. [pcc:unverified]

## 2026-11-19 executable planted-kernel follow-up

The upstream audit showed that `L114_Phase.kerMat` is noncomputable precisely
at the use of the canonical matrix inverse in `(-R B⁻¹ | I)`. The local
replacement `executableBirdPlantedKernel` uses `birdZModInverse B` instead.
Under the same hypothesis `IsUnit B.det`, Lean proves equality with the
canonical construction, annihilation of `Matrix.fromRows B R`, and the
identity right-block law consumed by upstream conditional uniformity.
[pcc:unverified]

The pinned project build completed with 2,189 jobs and the proof gate reported:

```text
PASS 82 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

All four executable-kernel declarations have axiom set `[propext,
Classical.choice, Quot.sound]`; the independent fresh checker exited 0. Claim
`PCC-20261119-d0d20c` passes its local Lean verifier and retains unverified
signed standing. Matrix-multiplication cost, array/indexing overhead, scalar
bit costs, and the direct cross-project import adapter remain outside this
claim. [pcc:unverified]

The follow-up adapter `executableBirdKerMat` uses the exact upstream argument
types: integer `Ttop`, integer `Rint`, integer shift `nu`, and modulus `q`.
`executableBirdKerMat_spec` proves both block laws after the same
`Int.castRingHom (ZMod q)` reduction used in `L114_Phase.kerMat`. The project
gate then reported `PASS 84 thm 0 trusted`; the declaration has standard axiom
output and the fresh checker exited 0. Claim `PCC-20261119-0d4820` passes its
local Lean verifier. Editing and rebuilding the external pinned source tree is
not claimed. [pcc:unverified]

## 2026-11-19 conditional Bird bit-work boundary

The complete inverse budget now includes the determinant used for the scalar
denominator, every adjugate row-update determinant, and the final `n^2` scalar
multiplications. Lean proves the following bound. [pcc:unverified]

```text
eagerBirdZModInverseRingOps n <=
  4 * (n + 1)^6 + 4 * (n + 1)^4 + n * n.
```

`eagerBirdZModInverseBitWork_le` then charges each of those operations a
supplied `C(bits(q)+1)^d` bound and separately charges the single scalar
inverse a supplied `D(bits(q)+1)^e` bound. These are explicit hypotheses, not
claims about evaluator runtime: the pinned `ZMod.inv` reduces to `Nat.gcdA`,
and the pinned library has no proved Turing-machine or other bit-runtime
theorem for that extended-GCD implementation. Array allocation and indexing
also remain outside the model. [pcc:unverified]

The pinned build completed with 2,189 jobs. The repository proof gate reported
`PASS 87 thm 0 trusted`; both new laws use only `propext`,
`Classical.choice`, and `Quot.sound`, and
`lake env leanchecker --fresh TensorBoundaryBounds` exited 0. Hash-bound claim
`PCC-20261119-e1a1a1` passes its local Lean verifier.
[pcc:unverified]

## 2026-11-19 counted rectangular postprocessing

`denseDot` is a structurally recursive finite-vector dot product.
`denseDot_eq_sum` identifies it with the finite sum used by `Matrix.mul`;
`countedDenseDot_value` erases its counter to that value, and
`countedDenseDot_ops` gives exactly `2f` operations for inner dimension `f`.
Summing all entry counters proves the materialized `s` by `f` product costs
exactly `2sf^2` charged operations. Including the `sf` negations gives the
following bound. [pcc:unverified]

```text
eagerBirdPlantedKernelRingOps f s <=
  4(f+1)^6 + 4(f+1)^4 + f^2 + 2sf^2 + sf.
```

The corresponding conditional bit-work theorem charges the same explicit
polynomial scalar costs as the inverse theorem. The pinned build completed
with 2,189 jobs; the proof gate reports `PASS 103 thm 0 trusted`, the seven
audited public laws use only standard Lean axioms, and the fresh checker exits
0. Claim `PCC-20261119-af7e06` passes its local Lean verifier. Memory allocation
and indexing remain outside the model. [pcc:unverified]

## 2026-11-19 identity-inclusive sampler adapter

`identityInclusiveWeight` adds exactly `lower` seeds mapping to a distinguished
identity. From a `lower` fibre floor on every nonidentity output and a base
total bounded by `distortion * (|Output|-1) * lower`, Lean proves a global
fibre floor and total at most `distortion * |Output| * lower`. The composed
endpoint then applies the existing squared-distortion pair-event transfer.
[pcc:unverified]

The pinned build completed with 2,189 jobs; the proof gate reports
`PASS 108 thm 0 trusted`, the four audited laws use only standard Lean axioms,
and the fresh checker exits 0. The concrete affine fibre counts remain an
external curve-specific premise. Claim `PCC-20261119-4e2d4b` passes its local
Lean verifier. [pcc:unverified]

## 2026-11-19 exact finite rejection sampling

The one-trial interface `Seed -> Option Output` now has checked double-counting
and retry laws. `rejectionSamplerWeight_sum` partitions accepted seeds by
output; equal fibres give the exact accepted cardinality and exact pair-event
weight. `uniqueAcceptedSeedWeight_eq_one` reduces singleton fibres to a
successful encoder law and uniqueness of every accepted seed. The geometric
retry tail sums exactly to `total / accepted`, and a `1/cap` success density
bounds this expectation by `cap`. [pcc:unverified]

The pinned build completed with 2,189 jobs; the proof gate reports
`PASS 117 thm 0 trusted`, all six audited public laws use only standard Lean
axioms, and the fresh checker exits 0. The concrete signed-x decoder and Hasse
cardinality specialization are not claimed. Claims `PCC-20261119-d11aae`,
`PCC-20261119-16f188`, and `PCC-20261119-4fe45b` pass their local Lean
verifiers. [pcc:unverified]

## 2026-11-19 concrete full-curve signed-x sampler

The generic rejection interface is now instantiated over Mathlib affine
Weierstrass points. A chosen nonsingular root and its `negY` consume the two
sign seeds; when they coincide, one sign is rejected. Lean proves successful
decoding and uniqueness, hence exactly one accepted seed per affine point.
`Option AffineSamplerCoordinates` is explicitly equivalent to `W.Point`.
Adding one distinguished identity seed therefore gives exactly one accepted
seed per full curve point and exact uniformity for every pair event.
[pcc:unverified]

The full retry series has expectation `(2|K|+1)/|E(K)|`; the checked
four-trial corollary assumes only `2|K|+1 <= 4|E(K)|`. The pinned project now
builds 2,326 jobs. The proof gate reports `PASS 140 thm 0 trusted`, all audited
sampler laws use only standard Lean axioms, and the fresh checker exits 0.
Mathlib supplies no Hasse point-count theorem in this pinned tree, and an
executable square-root bit-cost theorem remains external. Claims
`PCC-20261119-e93da3`, `PCC-20261119-2b8ae7`, and `PCC-20261119-e67bd2` pass
their local Lean verifiers. [pcc:unverified]

## 2026-11-19 Hasse arithmetic and executable three-mod-four roots

The sampler's remaining cardinality premise is now separated from the missing
geometric theorem. `hasseSquareImpliesHalfFieldTrace` proves that, for
`q >= 16`, `t^2 <= 4q` implies `2t <= q`.
`hasseTraceBoundGivesSamplerFour` then combines this with
`q+1 <= #E+t` to obtain `2q+1 <= 4#E`, and the curve-level endpoint composes
that inequality with the exact retry theorem. The pinned dependency audit
found point-count definitions but no Hasse bound, so the curve-specific Hasse
input remains explicit. [pcc:unverified]

For fields with `q % 4 = 3`, `threeModFourSqrt` computes
`a^((q+1)/4)`. Lean proves this squares to every supplied quadratic residue.
The independently defined `countedBinaryPow` erases to ordinary exponentiation
and uses at most two field multiplications per exponent bit; consequently the
root uses at most `2 * Nat.size q` multiplications. Its conditional bit-work
theorem charges only a supplied polynomial cost for one field multiplication.
On elliptic short-form curves with `a1=a3=0`,
`shortThreeModFourRoot_spec` proves the computed root satisfies the exact
nonsingular-root interface used by the sampler. General prime-field square
roots remain separate. [pcc:unverified]

The pinned project builds 2,335 jobs. The repository proof gate reports
`PASS 160 thm 0 trusted`; explicit axiom audits of the Hasse bridge, binary
power, square-root cost, and short-curve root laws contain only `propext`,
`Classical.choice`, and `Quot.sound`. A fresh independent checker replay exits
0. Hash-bound claims `PCC-20261119-c1ad13`, `PCC-20261119-e5e1f9`, and
`PCC-20261119-54ee4b` pass their local Lean verifiers. The first three claim
records (`PCC-20261119-55e0bd`, `PCC-20261119-0b3f70`, and
`PCC-20261119-b73c0b`) omitted mandatory declaration hashes, fail closed, and
remain uncited. [pcc:unverified]

## 2026-11-19 source-pinned Atlas Hasse closure

The project now pins `facebookresearch/atlas-lean` commit
`a4557099d45c620a038e90a9c4b4d9ab08294b81`. The root project keeps its
original Mathlib commit `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`, which
is two days newer than Atlas's v4.35.0 Mathlib tag; no existing dependency was
upgraded. Atlas's `HasseBoundWanted.hasse_bound` builds its Manin degree and
twist proof and states
`((q + 1 - #E : Int)^2 <= 4q)` for every finite-field elliptic Weierstrass
curve. [pcc:unverified]

`integerHasseGivesSamplerFour` converts that integral theorem to
`2q+1 <= 4#E` for `q >= 16`.
`affineFullSignedTrialExpectation_le_four_of_atlasHasse` then proves the exact
full-curve sampler has expected retry count at most four with no curve-count
premise in its statement. The expanded pinned build completes 2,738 jobs; the
proof gate reports `PASS 162 thm 0 trusted`. Axiom audits of the imported Hasse
theorem and both local compositions list only `propext`, `Classical.choice`,
and `Quot.sound`; the seven directly imported Atlas Hasse/Manin source files
contain no `sorry`, `admit`, user `axiom`, or `native_decide`. A fresh checker
replay exits 0. Hash-bound claim `PCC-20261119-c7c015` passes its local Lean
verifier. [pcc:unverified]

## 2026-11-19 fixed-curve character sums and first moment

The concrete dilation analysis now counts the actual quadratic fibres above a
finite set of nonzero abscissas. Lean proves the square-map pushforward
identity, identifies the cubic character sum with an elliptic point-count
trace, and reduces the quartic sum to a second elliptic curve when `B != 0`.
The `B = 0` branch is closed separately by an explicit parametrization of
`Y^2 = X^2 + A`. Atlas Hasse therefore supplies both character-sum bounds
without a generic unproved Weil premise. [pcc:unverified]

`dilationFactorBaseFirstMoment` proves the exact scaled `3/4` mean bound under
integral radius hypotheses. `dilationLargeFactorBaseSeeds_of_card_ge_324`
specializes those hypotheses with radius `2 * (Nat.sqrt q + 1)`: over every
odd finite field with `q >= 324`, at least one sixth of nonzero dilations have
signed factor-base size at least half the abscissa-set size. Hash-bound claim
`PCC-20261119-a5a8e2` passes its local Lean verifier. The earlier radius-form
claim `PCC-20261119-191546` also passes; initial claim
`PCC-20261119-d93617` omitted its declaration hash, fails closed, and remains
uncited. [pcc:unverified]

`dilationAndEnergyGiveOneTwelfthGoodSeeds_of_card_ge_324` composes the clean
first-moment theorem with finite Markov counting. Its only analytic premise is
the displayed total-energy upper bound; corrected Semaev nondegeneracy is
still required to instantiate that premise for the ECDLP collector. This is
not yet an end-to-end subexponential ECDLP theorem. [pcc:unverified]

The pinned project build completes 2,738 jobs. The repository proof gate
reports `PASS 212 thm 0 trusted`; the new clean first-moment theorem, concrete
one-twelfth endpoint, and both Hasse character-sum bounds depend only on
`propext`, `Classical.choice`, and `Quot.sound`. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

## 2026-11-19 corrected Semaev nonvanishing components

`shortCubicPolynomial_scale_eq_iff` expands the scaling identity for
`X^3 + AX + B`, and `shortCubicPolynomial_scale_classification` derives the
two coefficient cases used in Lemma 5.4. In the `A = 0` branch,
`zmodNoFullCubicOrbitInShortInterval` proves that three positive
representatives from one cubic orbit cannot all lie below `X` when `3X < p`.
[pcc:unverified]

`characterProjector_isolates_term` proves the abstract finite character
projector: supplied orthogonality and transformed relations isolate
`|Gamma| * n_i` times the selected point. The corrected final contradiction is
`algebraic_ne_const_mul_transcendental`: an element algebraic over the
constant field cannot equal a nonzero constant multiple of a transcendental
parameter. [pcc:unverified]

`separatingSignCharacters_orthogonality` now proves the finite orthogonality
table from multiplicativity, sign-square-one, and one separating group element
for every distinct character pair. Composing it with the projector gives
`separatingSignCharacterProjector_isolates_term`. Hash-bound claim
`PCC-20261119-1ae928` passes its local Lean verifier. [pcc:unverified]

`unitMulSquare_of_isSquare_algebraMap_fractionRing` proves generically over a
unique-factorization domain that a base element square in its fraction field
is a unit times a square. Its polynomial specialization identifies that unit
as a nonzero constant. `shortCubicPolynomial_squarefree` checks the explicit
Bezout identity for the cubic and its derivative, and
`shortCubicPolynomial_fraction_square_product_classification` composes these
facts with squarefree divisibility and the coefficient classification. Claims
`PCC-20261119-cd776f` and `PCC-20261119-fc17e6` pass their local Lean verifiers.
[pcc:unverified]

`exists_galoisAut_sqrt_ratio_ne_of_not_isSquare_mul` uses the finite-Galois
fixed-field theorem to prove that nonsquare `a*b` forces different Galois
transformation ratios on chosen square roots of `a` and `b`.
`galoisSqrtSign_multiplicative` turns those ratios into integer-valued
multiplicative signs, and `galoisSqrtSigns_separate_of_not_isSquare_mul`
proves pairwise separation. The endpoint
`galoisSignCharacterProjector_isolates_term` composes these facts with the
checked character projector. Hash-bound claim `PCC-20261119-545ba9` records
this endpoint and passes its local Lean verifier. The complete pinned project
build succeeds with 9,086 jobs, and the repository proof gate reports
`PASS 251 thm 0 trusted`. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

## 2026-11-19 canonical quadratic splitting-field projector

`quadraticRadicandPolynomial` is the product of the indexed factors
`X^2 - a_i`. Lean proves each factor and their product nonzero, proves
coprimality for distinct radicands, derives radicand injectivity from the
pairwise nonsquare-product hypothesis, and proves the product separable in
odd characteristic. `quadraticRadicandSplittingField_isGalois` then supplies
the finite-Galois instance for the canonical splitting field. The selected
`quadraticRadicandRoot` is proved to square to its indexed radicand and to be
nonzero whenever that radicand is nonzero. [pcc:unverified]

`affinePointGaloisAddEquiv` defines the additive Galois action on a base-changed
elliptic curve, and `affinePointGaloisAddEquiv_eigenvector` proves that on a
short-form curve each lifted point transforms by its square-root sign.
`transformedRelations_of_addEquiv_eigenvectors` derives every character-twisted
relation from one original zero-sum relation. The endpoint
`quadraticSplittingFieldAffinePointProjector_isolates_term` composes these
facts with the checked Kummer projector. Claim `PCC-20261119-ae2460` binds the
endpoint and passes its local verifier. The complete pinned project build
succeeds with 9,086 jobs, and the proof gate reports
`PASS 268 thm 0 trusted`. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

This does not prove Lemma N' or subexponential ECDLP. The remaining
specialization must construct the Semaev radicands and lifted original point
relation and prove radicand nonvanishing, pairwise nonsquareness and point
nonsingularity. Torsion-to-division-polynomial vanishing, the `A = 0` CM
finite-kernel step, specialized polynomial construction/degree/vanishing, and
collector/runtime assembly remain open. [pcc:unverified]

## 2026-11-19 prime-field interval radicand specialization

`shortCubicPolynomial_scaled_pair_fraction_square_classification` normalizes
the product of `l(left*X)` and `l(right*X)` by the left scale and invokes the
checked rational-function square-product classification. In the `A != 0`
branch a square product forces `right/left = -1`.
`zmodPositivePairRatio_ne_neg_one` proves that positive representatives whose
sum is below the prime modulus cannot have that quotient. [pcc:unverified]

`shortCubicFunctionRadicand` packages the scaled cubic in the rational
function field and its nonzero theorem checks the leading coefficient.
`zmodShortCubicFunctionRadicands_pairwise_not_isSquare_of_A_ne_zero` then
proves the full indexed pairwise-nonsquare premise from positive injective
interval scales. Claim `PCC-20261119-4e1bc6` binds this endpoint and its local
verifier passes. The complete project build succeeds with 9,086 jobs and the
proof gate reports `PASS 277 thm 0 trusted`. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

This closes the radicand nonzero/pairwise-nonsquare premise only for the
`A != 0` branch. At this checkpoint the original lifted Semaev point relation,
its exact nonsingularity composition, the `A = 0` collision/CM argument,
torsion-to-division-polynomial vanishing, and runtime assembly were open. The
later exact-pin scalar-torsion project closes the general division-polynomial
implication, but not the other obligations.
[pcc:unverified]

## 2026-11-19 cubic-CM additive norm endpoint

`shortCM_nonsingular`, `shortCM_slope`, `shortCM_addX`, and `shortCM_addY`
check the coordinate identities for `(x,y) -> (omega*x,y)` on
`Y^2 = X^3 + B`. `shortCMPointMap_add` handles the identity, inverse-point,
secant, and tangent cases and packages the result as `shortCMEndomorphism`.
`shortCM_orbit_sum_eq_zero` then proves the pointwise endomorphism identity
`zeta^2 + zeta + 1 = 0`, including the tangent case at `X = 0`.
[pcc:unverified]

`cubicCMRelation_implies_norm_torsion` carries out the abstract Eisenstein
norm calculation, and `shortCMLinearRelation_implies_norm_torsion`
specializes it: `a*P + b*zeta(P) = 0` forces
`(a^2 - a*b + b^2)*P = 0`. Claim `PCC-20261119-cbf30e` binds that endpoint.
The complete pinned project build succeeds with 9,086 jobs and the proof gate
reports `PASS 293 thm 0 trusted`. [pcc:unverified]

This removes the unproved finite-kernel shortcut from the CM step. At this
checkpoint it did not construct the two-coefficient relation from the `A = 0`
interval collision, prove torsion-to-division-polynomial vanishing, construct
the specialized Semaev polynomial, or establish the final runtime theorem.
The later interval and exact-pin scalar-torsion checkpoints close the first
two items only under their stated hypotheses and dependency pins.
[pcc:unverified]

The complete pinned project build succeeds with 9,086 jobs. The repository
proof gate reports `PASS 244 thm 0 trusted`. [pcc:unverified]

Hash-bound claims `PCC-20261119-603d9c`, `PCC-20261119-0f3ed3`,
`PCC-20261119-31e2b5`, and `PCC-20261119-752c5b` pass their local Lean
verifiers. These statements do not yet prove Lemma N': specialized finite
Galois square-root data and transformed curve relations remain open. Later
checkpoints close the general scalar-torsion-to-`ΨSq` implication and replace
the CM finite-kernel shortcut by an explicit norm calculation.
[pcc:unverified]

The pinned project build completes 2,738 jobs. The repository proof gate
reports `PASS 226 thm 0 trusted`; every new audited declaration uses only
standard Lean axioms. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

## 2026-11-19 inverse-square polynomial root-count bridge

`polynomialPullbackBadSetCardLe` bounds a finite bad set pulled back through a
bounded-fibre parameter map. `inverseSquareFiberCard_le_two` specializes the
fibre bound to `u ↦ u⁻²`, and `inverseSquarePolynomialBadSetCardLe` gives
the exact `2D` root-count conclusion for one polynomial. The uniform
`InverseSquarePolynomialCertificate` interface and
`inverseSquarePolynomialCertificate_card_le` endpoint quantify this over all
tuples. [pcc:unverified]

This verifies the elementary cardinality reduction used by upstream
`DilationNondeg`. It does not construct a Semaev polynomial or prove that its
specialization is nonzero; those remain explicit premises. Hash-bound claim
`PCC-20261119-998f26` passes its local Lean verifier. [pcc:unverified]

The pinned project build completes 2,738 jobs. The repository proof gate
reports `PASS 216 thm 0 trusted`; all four new root-count laws depend only on
`propext`, `Classical.choice`, and `Quot.sound`. A final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0.
[pcc:unverified]

## 2026-11-19 exact upstream dilation and average-energy bridge

The local project now pins `fast-ecdlp` commit
`d1deb5abe008e981206ed58cbd83012b6afc3740` as the `ECDLP` dependency while
retaining Mathlib commit `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`.
Targeted builds of `ECDLP.L49_Dil` and `ECDLP.L49_Main` complete with 9,073
and 9,075 jobs respectively. The package default target is not claimed: it
also reaches unrelated `ECDLP.L35_Challenge`, which fails under this retained
Mathlib revision because its `strings` definition is not marked
noncomputable. [pcc:unverified]

`unitsInverseSquarePolynomialBadSetCardLe` supplies the exact root count over
the upstream unit-group parameter type. `UpstreamDilationPolynomialCertificate`
uses the precise upstream tuple and bad-point predicates.
`upstreamDilationPolynomialFamily_implies_nondeg` proves the actual
`ECDLP.L49.DilationNondeg` proposition from construction, nonvanishing,
degree, and bad-dilation vanishing of one supplied polynomial family.
`upstreamDilationPolynomialCertificate_implies_avg_energy` composes this with
upstream `avg_energy_dil`, preserving its original `Eng` and `Mdil`
definitions. Claims `PCC-20261119-1bad7c` and `PCC-20261119-a2b707` pass their
local Lean verifiers. [pcc:unverified]

`divisionPolynomialRoot_isAlgebraic` uses Mathlib's nonzero leading-term
theorem for the auxiliary `preΨ` polynomials, and claim
`PCC-20261119-a69a2d` binds the resulting transcendence contradiction. A
later parity audit found that `preΨ` is not the correct general torsion
polynomial at even indices: `preΨ 2 = 1`. The parity-correct replacement is
the full univariate squared division polynomial `ΨSq`. The checked theorem
`preDivisionPolynomial_two_aeval_ne_zero` records the obstruction, while
`divisionPolynomialSq_two_vanishes_of_add_self` verifies that `ΨSq 2`
detects affine two-torsion. `divisionPolynomialSqRoot_isAlgebraic` and
`divisionPolynomialSq_ne_zero_at_const_mul_transcendental` provide the
correct algebraicity/contradiction endpoint for every nonzero index. The
standalone exact-pin theorem
`divisionPolynomialSq_eval_eq_zero_of_zsmul_eq_zero` now proves that scalar
torsion forces `ΨSq`, not `preΨ`, to vanish at the x-coordinate. It uses
`WeierstrassCurve.zsmul_eq_smulEval` from open upstream Mathlib PR #41197,
pinned at contributor-fork commit
`f46c499f84960839eac3fdbc517a930f02b3b252`; it is therefore checked but not
yet available under the main project's separate Mathlib pin. [pcc:unverified]
The complete pinned build succeeds with 9,086 jobs and the proof gate reports
`PASS 314 thm 0 trusted`. [pcc:unverified]
Claim `PCC-20261119-487eb4` binds the parity-correct `ΨSq` transcendence
endpoint and passes its local Lean verifier; signed standing remains
unverified. [pcc:unverified]

All three claim verifiers pass. The repository proof gate reports
`PASS 233 thm 0 trusted`; a final-source independent
`lake env leanchecker --fresh TensorBoundaryBounds` replay exits 0. The PCC
ledger contains 1,431 entries and verifies after serializing the three new
tail records. The complete local project build succeeds with 9,086 jobs.
[pcc:unverified]

## 2026-11-19 A-zero pair-collision composition

`twoCollisionSignCharacterProjector_isolates_pair` proves that one duplicated
sign-character class contributes exactly its two point terms while all
characters separated at one group element contribute zero.
`shortCMPoints_signedOrbit_of_sq_eq` derives the signed CM partner directly
from cubic `X` scaling and equality of the two `Y` squares.
`shortCubicPolynomial_scaled_pair_CM_ratio_of_isSquare` constructs the
nonidentity cubic ratio and its quadratic relation from the `A = 0`
square-product collision. [pcc:unverified]

`shortCubicPairCollision_implies_CMNormTorsion` composes those facts with the
checked CM endomorphism and norm calculation. Its conclusion exhibits the
cubic ratio and square-root sign and proves that the corresponding explicit
Eisenstein norm annihilates the chosen point. Claim
`PCC-20261119-d842a3` binds this endpoint. The full 9,086-job build succeeds
and the proof gate reports `PASS 301 thm 0 trusted`. A final-source
`lake env leanchecker --fresh TensorBoundaryBounds` replay returns
`FRESH_CHECKER_EXIT=0`. [pcc:unverified]

The remaining `A = 0` work is the Semaev-specific instantiation of the
duplicated-versus-separated Galois sign characters and the transformed
relations. Torsion-to-division-polynomial vanishing, specialized polynomial
construction/degree/vanishing, and runtime assembly also remain open.
[pcc:unverified]

## 2026-11-19 A-zero interval Galois composition

`galoisSqrtSigns_eq_of_isSquare_mul` proves the exact collision criterion:
when two base-field radicands have square product, all automorphisms give the
selected roots the same sign. The complementary nonsquare theorem supplies a
separating automorphism. [pcc:unverified]

`zmodShortCubicFunctionRadicand_mul_not_isSquare_of_A_eq_zero_outside_partner`
proves the missing interval classification. Starting from one square-product
partner, any further square-product index has the conjugate cubic ratio and
therefore completes a full three-element orbit. This contradicts the checked
`zmodNoFullCubicOrbitInShortInterval` theorem under `3X < p`.
[pcc:unverified]

`zmodShortCubicIntervalGaloisPairCollision_implies_CMNormTorsion` composes
that classification with the actual finite-Galois signs and the checked
short-CM endpoint. Its conclusion exhibits the nonidentity cubic ratio, the
point sign, and the explicit Eisenstein norm annihilating the chosen point.
The complete pinned project build succeeds with 9,086 jobs. [pcc:unverified]
The repository proof gate reports `PASS 310 thm 0 trusted`.
[pcc:unverified]
Claim `PCC-20261119-f444b9` binds the endpoint and passes its local Lean
verifier; signed standing remains unverified. [pcc:unverified]
A committed-source `lake env leanchecker --fresh TensorBoundaryBounds` replay
at `21345614` returns `FRESH_CHECKER_EXIT=0`. [pcc:unverified]

This closes the former duplicated-versus-separated character obligation for
the stated interval model. It still assumes the selected square roots,
lifted-point nonsingularity, point identifications, and all Galois-transformed
relations. The torsion-to-division-polynomial implication is now checked in
the exact-pin standalone project; the Semaev construction, dependency
integration, and final algorithm/runtime theorem remain open.
[pcc:unverified]

## 2026-11-19 canonical dilation-Semaev integration

The local Lake project now imports the exact canonical recursive resultant
family from `research/theorem_census_20261109/lean`. The dependency pins stay
at Lean 4.35.0, Mathlib commit
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`, and upstream `fast-ecdlp`
commit `d1deb5abe008e981206ed58cbd83012b6afc3740`. A first cache-free source
build was intentionally interrupted after 2,192 of 9,100 jobs (exit 130)
because the remaining work was an unrelated full Mathlib rebuild; this is not
recorded as a successful build. `lake exe cache get` then restored 6,867
source-hash-addressed artifacts, and the targeted production build completed.
[pcc:unverified]

`RecursiveSemaevNaturality.lean` proves recursive-resultant base change and
canonical evaluation naturality. `FiniteFieldSemaevVanishing.lean` maps an
actual base-field point tuple to the algebraic closure, applies the checked
geometric zero-sum theorem, and descends the resulting equality through the
injective algebra map. `DilationScaleSpecialization.lean` constructs the
actual univariate polynomial `s ↦ S_r(s t)`. `DilationScaleDegree.lean`
defines a support-wise total-exponent bound for the nested polynomial and
proves that every simultaneous specialization has at most that degree.
`DilationSemaevBridge.lean` transports bad points through the production
dilation isomorphism and proves that every upstream bad unit `u` is a root at
`u⁻²`. It reduces exact upstream `DilationNondeg` to nonzeroness on nontrivial
tuples, using a tuple-independent structural degree. [pcc:unverified]

The bounded coefficient audit `audit_s4_dilation.py` exhausts every ordered
4-tuple on every nonsingular short curve over F5, F7, and F11. It found
1,300, 5,586, and 37,510 identically-zero `S4(s t)` polynomials respectively,
and zero nontrivial examples in every field. The maximum observed degree was
12. The retained JSON is `s4-dilation-audit-20261119.json`; a direct F5 replay
exits zero and reproduces its row. This is experimental evidence only.
[pcc:unverified]

The targeted `lake build +DilationSemaevBridge` completes 9,105 jobs. The
repository proof gate reports `PASS 357 thm 0 trusted` across
`DilationScaleDegree`, `DilationScaleSpecialization`,
`DilationSemaevBridge`, `FiniteFieldSemaevVanishing`,
`RecursiveSemaevNaturality`, and `TensorBoundaryBounds`. An independent
`lake env leanchecker --fresh DilationSemaevBridge` replay exits zero. The
five new source hashes are, in that order, `61cdce216a7d...`,
`d8a63b232e5d...`, `7f0c0c9160fe...`, `af1e32c04069...`, and
`7f0e90d965af...`. [pcc:unverified]

The remaining mathematical obligations are an explicit closed arity-only upper
bound for the structural degree (the expected bound is
`(2m-1) * 2^(2m-2)`) and a uniform nonzeroness theorem for every upstream
nontrivial tuple. No relation-yield, expected-runtime, or subexponential ECDLP
theorem follows from this increment alone. [pcc:unverified]

## 2026-11-19 explicit canonical dilation degree

`DilationScaleExplicitDegree.lean` imports the previously checked full-input
symmetry theorem for the production canonical resultant. It proves that every
input has exact individual degree `2^(r-2)`, bounds total degree by the sum of
the `r` individual degrees, and proves that evaluating every variable at a
linear polynomial cannot increase total degree. A separate tower-evaluation
equivalence checks the variable reversal between the multivariate canonical
form and the existing nested production evaluator. [pcc:unverified]

Consequently Lean proves the closed, curve-, field-, and tuple-independent
bound

`deg S_(2m)(s t) ≤ (2m) * 2^(2m-2)`.

This is one factor `2m/(2m-1)` coarser than the expected sharp total degree,
but it is already an explicit arity-only exponential bound and is sufficient
for the upstream root count. The new endpoint
`canonicalDilationPolynomial_nonzero_implies_nondeg_explicit` supplies this
degree directly to `ECDLP.L49.DilationNondeg`. Therefore uniform nonzeroness
on upstream nontrivial tuples is now the only family-specific hypothesis in
that exact bridge. It does not by itself prove relation yield, expected
runtime, or subexponential ECDLP. [pcc:unverified]

The targeted `lake build +DilationSemaevBridge` completes 9,131 jobs. The
repository proof gate reports `PASS 373 thm 0 trusted` across all seven
tracked project modules, including `DilationScaleExplicitDegree`. The gate
therefore found no forbidden proof dependency or trusted/native declaration.
An independent `lake env leanchecker --fresh DilationSemaevBridge` replay
exits zero on the final Lean source.
[pcc:unverified]

## 2026-11-19 nonzeroness coefficient and CM bounds

`DilationNonzeroBounds.lean` proves the arithmetic layer needed after a
function-field point relation is constructed. `¬TrivL` supplies an
odd-multiplicity value fibre. For arbitrary occurrence signs `±1`, that fibre's
integer coefficient is nonzero and has absolute value at most the tuple arity.
Regrouping the signed point relation by value is proved exactly. Consequently
the selected coefficient remains nonzero in `ZMod p` when the arity is below
`p`, and its Galois-projected multiple remains nonzero under
`|Gamma| * arity < p`. The theorem
`exists_projectedCoefficient_zmod_ne_zero_of_not_triv` packages that chain
directly from `¬TrivL`. [pcc:unverified]

For the `A = 0` collision branch, the same module proves positivity of the
Eisenstein norm `a^2-a*b+b^2`, the explicit absolute bound `3M^2` when both
projected coefficients have absolute value at most `M`, and nonvanishing in
`ZMod p` under `3M^2 < p`. The direct theorem
`projectedEisensteinNorm_zmod_ne_zero` instantiates
`M = |Gamma| * arity` for the two-term cubic-CM projector. These are rigorous
characteristic thresholds; the
module does not construct the original function-field Semaev relation or
complete the torsion-coordinate contradiction. The targeted
`lake build DilationNonzeroBounds` completes 9,132 jobs. The repository proof
gate reports `PASS 389 thm 0 trusted` across all eight tracked modules.
[pcc:unverified]

## 2026-11-19 Semaev relation sign normalization

`SemaevRelationSigns.lean` proves that any zero-sum tuple of elliptic-curve
points can be rewritten on arbitrary chosen points in the same x-coordinate
fibres using occurrence signs `±1`. It then applies the checked converse
`canonical_zero_iff`: canonical Semaev vanishing over an algebraically closed
field produces an exact signed relation on any chosen lifts of the input
x-coordinates. [pcc:unverified]

The finite-image regrouping in `DilationNonzeroBounds.lean` removes the old
`Fintype K` restriction. For a nontrivial tuple, the combined endpoint
`evalCanonical_zero_implies_nontriv_image_certificate` returns an exact
relation indexed by the distinct tuple values and a coefficient that is
nonzero over the integers with absolute value at most the arity.
`signed_point_relation_of_mapped_relation` proves injective descent of any
mapped signed point relation, and
`evalCanonical_zero_implies_signed_relation` uses it to remove the
algebraically-closed hypothesis whenever the chosen lifts exist in the
working field. Thus the combined nontrivial-image endpoint applies directly
over a finite splitting field. The subtype-indexed endpoint returns the
surviving coefficient as an actual member of the finite projector index.
`evalCanonical_zero_implies_canonicalSplittingField_certificate` constructs
one canonical square-root lift per distinct tuple value, and
`evalCanonical_zero_implies_projected_torsion` composes the resulting exact
relation with `quadraticSplittingFieldAffinePointProjector_isolates_term`.
The output coefficient is nonzero, has absolute value at most the arity, and
its Galois-cardinality multiple annihilates the canonical point. The remaining
arithmetic step is also explicit:
`intCast_field_ne_zero_of_zmod_ne_zero` transfers modular nonvanishing into
any field with `CharP K p`, and
`evalCanonical_zero_implies_projected_nonzero_index_torsion` concludes both
`(index : K) ≠ 0` and `index • P = 0` under
`|Gamma| * arity < p`. The remaining ordinary-branch contradiction needs the
parity-correct `zsmul → ΨSq` theorem currently available only in the standalone
exact-pin project.

For the cubic-CM collision branch,
`galoisPairEquivariantRelation_implies_norm_torsion` removes the former
requirement to supply every Galois-sign-twisted relation: a single relation
and the actual equivariant point action generate them internally. The
coordinate-level variant constructs the partner sign from
`pointX(partner) = pointX(zeta(chosen))`. The characteristic lemmas
`projectedEisensteinNorm_field_ne_zero` and
`projectedEisensteinNorm_torsion_index_ne_zero` prove the resulting norm
scalar nonzero in the coefficient field under
`3 * (|Gamma| * arity)^2 < p`. The concrete `A = 0` interval/Semaev
instantiation of these generic endpoints remains open. [pcc:unverified]

`lake build SemaevRelationSigns` completes 9,133 jobs. The repository
proof gate reports `PASS 414 thm 0 trusted` across all nine tracked modules.
[pcc:unverified]

## 2026-11-19 scalar-torsion to `ΨSq` bridge

The standalone project `lean-zsmul-torsion` pins Lean `v4.32.0-rc1` and the
Mathlib PR #41197 contributor fork at exact commit
`f46c499f84960839eac3fdbc517a930f02b3b252`. The pinned upstream
`DivisionPolynomial.ZSMul` target built from source in 1,969 jobs. The new
theorem `divisionPolynomialSq_eval_eq_zero_of_zsmul_eq_zero` then elaborated
directly, and the packaged Lake target built successfully in 1,972 jobs. Its
proof first turns `n • P = 0` into vanishing of the Jacobian `Z` coordinate
`ψ n (P)`, transfers `ψ = Ψ` through the affine coordinate ring, and finally
uses `mk_Ψ_sq` to conclude `ΨSq n (x(P)) = 0`. The proof file SHA-256 is
`dd07b3c7faf95a39f0dd05407a0348c2ddac953443cf47bf3b61fd749c61d56d`.
[pcc:unverified]

The axiom audit reports one theorem, zero failures and zero trusted/native
declarations; its transitive axioms are exactly `propext`,
`Classical.choice`, and `Quot.sound`. An independent
`leanchecker --fresh TorsionDivisionPolynomial` replay exits zero.
[pcc:unverified]

This closes the parity-safe group-law implication, including even indices.
It does not establish Semaev construction or vanishing, relation collection,
runtime, or a subexponential ECDLP theorem. The dependency remains an open
WIP upstream PR, so rebasing or upstream integration is a separate obligation.
[pcc:unverified]

## 2026-11-20 concrete `A = 0` canonical Semaev composition

`SemaevRelationSigns.lean` now constructs the scaled short-cubic curve over
the rational function field, proves that every selected square root gives a
nonsingular affine point, and proves that the canonical point is an
eigenvector for the actual splitting-field Galois action. One ordinary
zero-sum relation therefore generates every sign-twisted relation required by
the projector. [pcc:unverified]

The transported cubic-CM endomorphism is defined on the base-changed point
group. Its x-coordinate action and pointwise `zeta^2 + zeta + 1 = 0` orbit
identity are checked. A square-product collision constructs the nonidentity
cubic root of unity and proves the exact identity
`pointX(partner) = pointX(zeta(chosen))`. The splitting field is now proved
Galois even when the collision duplicates a quadratic factor: although the
displayed product polynomial is then nonseparable, every root lies in a
separable nonzero quadratic factor, and those roots still generate the
splitting field. [pcc:unverified]

`evalCanonical_shortCubicScaledX_zero_implies_canonical_relation` maps
canonical Semaev vanishing into that splitting field and returns occurrence
coefficients `+/-1` and the exact canonical-point relation. The direct
prime-field endpoint
`zmodCanonicalSemaevIntervalPairCollision_implies_nonzero_index_torsion`
composes this relation with the `3X < p` collision separation. Under
`3 * (|Gal| * (n + 3))^2 < p`, it proves both that the resulting Eisenstein
index is nonzero in `ZMod p` and that its integer action annihilates the
selected canonical point. `quadraticRootFixedBits_injective` proves that one
fixed/not-fixed bit per selected root determines every splitting-field
automorphism, including with repeated radicands. Therefore
`quadraticRadicandSplittingField_card_aut_le_two_pow` gives
`|Gal| <= 2^(n + 3)`, and
`quadraticRadicand_norm_threshold_of_arity` proves that the explicit
arity-only condition `3 * (2^(n + 3) * (n + 3))^2 < p` implies the exact
threshold above. [pcc:unverified]

`zmodCanonicalShortCubicPairwiseNonsquare_implies_nonzero_index_torsion`
constructs the ordinary Kummer nonzero-index certificate on the same
canonical point family under `2^m * m < p`. The uniform endpoint
`zmodCanonicalSemaevInterval_implies_exists_nonzero_torsion` uses the stronger
CM arity bound and a complete classical dichotomy: pairwise nonsquare
products enter the ordinary projector, while failure of that premise
supplies a distinct square pair and enters the interval cubic-CM projector.
It returns some canonical point with a nonzero integer torsion index modulo
`p` for every vanishing tuple satisfying the stated interval and
characteristic hypotheses. [pcc:unverified]

This closes the concrete `A = 0` Semaev-to-nonzero-torsion branch. It does not
integrate the open-PR torsion-to-`PsiSq` theorem into the production Mathlib
pin, prove the final torsion-coordinate contradiction, establish relation
yield, assemble expected runtime, or prove a subexponential prime-field ECDLP
algorithm. `lake build DilationNonzeroBounds SemaevRelationSigns` completed
9,133 jobs, and the repository proof gate reported
`PASS 454 thm 0 trusted` across all nine tracked modules. An additional
`leanchecker --fresh SemaevRelationSigns` replay was manually interrupted
after about 25 minutes of sustained compute with no output; it is not counted
as validation evidence. [pcc:unverified]

## 2026-11-20 production `zsmul` integration and canonical nonvanishing

The five division-polynomial sources needed from open Mathlib PR #41197 were
rebased onto the production Mathlib commit
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. The local source overlay retains
the newer production `Mathlib.Data.Nat.DvdSequence` API in
`EllipticDivisibilitySequence.lean`; the other changes are the upstream
division-polynomial `Basic`, `Universal`, `Omega`, and `ZSMul` sources. The
main Lake configuration installs these exact stored sources after dependency
materialization and before each Lake action. The stored files use the
`.lean.overlay` suffix so the repository-wide proof-gate discovery does not
misclassify them as independent standalone Lean projects. A post-install
SHA-256 comparison for `EllipticDivisibilitySequence.lean` was identical at
`4efc9b525041f89e64534027289067ffdd6d2437a3c93867b1082d813e109ffa`.
[pcc:unverified]

`TensorBoundaryBounds.lean` now proves
`divisionPolynomialSq_eval_eq_zero_of_zsmul_eq_zero` from the upstream
integer-multiplication formula and the affine coordinate-ring identities. The
new affine variant transports a scalar relation through the checked
Jacobian/affine additive equivalence. The generic transcendence endpoints then
show that a nonsingular point whose x-coordinate is a nonzero constant
multiple of a transcendental element cannot have a scalar annihilator whose
index remains nonzero in the constant field. These statements use the full
univariate squared division polynomial `ΨSq`, so even torsion is included.
[pcc:unverified]

`zmodCanonicalShortCubicPoint_no_nonzero_torsion` proves that the polynomial
variable remains transcendental after embedding the rational function field
in the canonical quadratic splitting field, rewrites the function-field
short curve as the base change of the constant `ZMod p` curve, and contradicts
the resulting `ΨSq` root. Composing this with the previously checked uniform
ordinary/cubic-CM torsion dichotomy gives
`zmodCanonicalSemaevInterval_ne_zero`: under the interval, smoothness, and
explicit arity hypothesis
`3 * (2^(n + 3) * (n + 3))^2 < p`, the canonical `A = 0` Semaev evaluation on
distinct positive interval scales is nonzero. [pcc:unverified]

The final targeted command `lake build SemaevRelationSigns` completes 9,136
jobs. The repository proof gate on the final project configuration reports
`PASS 461 thm 0 trusted` across the nine tracked modules. The earlier failed
local-shadowing experiment and the interrupted redundant fresh checker are not
validation evidence. This checkpoint proves the bounded canonical
nonvanishing theorem; it does not prove relation yield or energy estimates,
bind an oracle to coverage and restart probabilities, assemble expected
runtime, specialize universal-machine bit costs, or prove a subexponential
prime-field ECDLP algorithm. [pcc:unverified]

## 2026-11-20 repeated tuples, production nondegeneracy, and average energy

`TensorBoundaryBounds.lean` now contains a one-character Kummer projector
that isolates a selected radicand while allowing arbitrary collisions among
the unselected radicands. It also proves the required two-character local
orthogonality and moves the repeated-factor Galois instance to the common
projector layer. In `SemaevRelationSigns.lean`, the theorem
`zmodCanonicalShortCubicInterval_relation_impossible` combines this ordinary
branch with the existing cubic-CM square-pair branch. A bounded relation with
one surviving coefficient is therefore impossible without a pairwise
nonsquare hypothesis on every pair. [pcc:unverified]

`zmodCanonicalSemaevInterval_nontriv_ne_zero` indexes the quadratic splitting
field by the finite image of an arbitrary tuple, maps canonical Semaev
vanishing into that field, regroups equal tuple values, and obtains a nonzero
fibre coefficient of absolute value at most the original arity. Since the
finite image has cardinality at most that arity, the same explicit condition
`3 * (2^r * r)^2 < p` suffices. Repeated tuple entries are thus covered rather
than excluded by an injectivity assumption. [pcc:unverified]

The function-field result is transferred to the actual polynomial through
`evalCanonicalTo_natural` and coefficient extension followed by evaluation
at the embedded polynomial variable.
`zmodCanonicalDilationPolynomial_ne_zero` then handles the production
`Fin (2*m)` reindexing, and `zmodCanonicalDilationNondeg` discharges the exact
upstream `ECDLP.L49.DilationNondeg` premise with degree
`(2*m) * 2^(2*m-2)`. Finally, `zmodCanonical_avg_energy_dil` applies the
upstream checked average-energy theorem to this certificate. The targeted
command `lake build SemaevRelationSigns` completes 9,136 jobs. The full
repository proof gate reports `PASS 470 thm 0 trusted`. [pcc:unverified]

This closes canonical polynomial nonvanishing, production dilation
nondegeneracy, and the curve-specific average-energy estimate for the stated
bounded `A = 0` prime-field family. It does not yet turn that average bound
into a sufficiently probable independent-relation collector, price retries
and verification, assemble expected runtime, or establish bit-level
subexponential ECDLP. [pcc:unverified]

The next checked layer identifies the concrete first-moment fibre count with
`(ECDLP.L43.fb (u^4*A) (u^6*B) T).card` exactly. The proof scales the original
curve equation at `t/u^2` by the square `u^6 = (u^3)^2` and therefore preserves
the quadratic character. `zmodCanonical_oneTwelfth_good_dilations` combines
this identity, the Hasse first moment, and `zmodCanonical_avg_energy_dil` to
prove that at least one twelfth of all nonzero dilations simultaneously have
factor-base cardinality at least `|T|/2` and energy below
`12 * meanBound`. This avoids the stronger upstream `FactorBaseVar`
hypothesis. [pcc:unverified]

For `12*n < |T|`, `zmodCanonical_good_dilation_coverage` applies the checked
generic-sum inequality and the exact `Gen_eq_E` dilation transport theorem.
The capstone `zmodCanonical_oneTwelfth_decomposition_coverage` returns a set
`Good` with `|K^x| <= 12*|Good|`; every `u` in that set has at least
`(f_u^(n+1)/2)^2 / (12 * meanBound)` points on the original curve with a
nonempty generic decomposition in the dilated factor-base box. The targeted
command `lake build SemaevRelationSigns` completes 9,136 jobs. The full
repository proof gate reports `PASS 475 thm 0 trusted` across all nine tracked
modules. [pcc:unverified]

This is a rigorous constant-density coverage theorem, not yet a relation
oracle or an algorithmic runtime theorem. The remaining obligations include
efficiently finding a decomposition for a covered point, proving the sampled
relations are sufficiently independent, pricing failures and restarts, and
specializing every operation to a bit-complexity bound. No subexponential
prime-field ECDLP algorithm follows yet. [pcc:unverified]

The minimal-root arithmetic is now explicit as well.
`zmodCanonical_Mdil_le_linear` proves

```text
Mdil <= (dfac(m) * 8^m + 4 * D * 16^m) * p
```

from `(X-1)^m < p`, `X >= 2`, and `p >= 2`. The proof uses
`X^m <= 2^m p`, `X^(2m)/(p-1) <= 2 * 4^m p`, and the exact identity
`|(ZMod p)^x| = p-1`. With the certified degree
`D_n = 2(n+1) * 2^(2(n+1)-2)`, the definition
`zmodCanonicalEnergyLinearConstant` depends only on fixed arity.
`linearMeanCoverageGivesConstantFraction` then converts the generic-coverage
bound into the field-relative fraction
`1 / (48 * 4^(n+1) * C_n)`. The production theorem
`zmodCanonical_oneTwelfth_linear_decomposition_coverage` proves that at least
one twelfth of all nonzero dilations attain this fraction. The targeted build
again completes 9,136 jobs, and the full repository proof gate reports
`PASS 479 thm 0 trusted` across all nine tracked modules. [pcc:unverified]

This closes the concrete coverage-fraction input expected by the checked v2
adaptive Chernoff collector. The next binding obligation is to decode and
label the fixed-arity decomposition machine's output as the `Fin f` rows used
by that collector, while preserving its machine cost. Independence, outer
restart assembly, and bit complexity remain open. [pcc:unverified]

## 2026-11-20 exact factor-base label and oracle bridge

`factorBase_card_dil` proves that the point dilation is a bijection between
the pulled-back factor base on the original curve and the concrete factor base
on the dilated curve. `factorBase_card_eq_dilated_fb` identifies the resulting
row-label dimension with the production `fb` cardinality exactly.

`decTupleLabels` uses a canonical finite equivalence to encode every checked
`ECDLP.L46.Dec` tuple by `Fin f`. `labeledFactorBasePoint_decTupleLabels` and
`decTupleLabels_sum` prove exact decoding and the required row-sum equation.
The stateless `labeledDecompositionOracle` selects one such tuple when the
finite decomposition set is nonempty;
`labeledDecompositionOracle_isSome_iff`,
`labeledDecompositionOracle_sound`, and
`labeledDecompositionOracle_acceptance_card` prove respectively exact
acceptance, collector soundness, and zero loss between oracle acceptance and
the previously bounded coverage event.

The production theorem
`zmodCanonical_oneTwelfth_labeled_oracle_coverage` packages, for at least one
twelfth of all nonzero dilations, a row-label dimension of at least `|T|/2`,
the explicit acceptance lower bound
`p / (48 * 4^(n+1) * C_n)`, and the exact `hOrc` row equation expected by the
checked v2 collector. The targeted command `lake build SemaevRelationSigns`
completes 9,136 jobs. The full repository proof gate reports:

```text
PASS 493 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This is a semantic existence bridge. The oracle uses finite classical choice,
so it does not preserve or prove the decomposition machine's running time.
Direct composition with the separately packaged v2 `cap_bound`, an executable
oracle realization with bit cost, independent-row success, retries, and the
final expected-time theorem remain open. No subexponential prime-field ECDLP
algorithm follows from this checkpoint alone. [pcc:unverified]

## 2026-11-28 direct pinned-v2 collector composition

The Lean project now pins the upstream `v2/lean` package at the same exact
`d1deb5a...` revision as the existing v1 dependency. `CollectorBinding.lean`
instantiates the actual v2 collector interfaces rather than restating them:

- `labeledHistoryOracle_hOrc` discharges the concrete row collector's exact
  history-dependent `hOrc` premise using the checked factor-base decoder;
- `labeledHistoryOracle_uniform_acceptance` turns the stateless acceptance
  count into the history-uniform `hcG` premise;
- `labeledOracle_normalized_coverage` proves that any nonnegative accepted-
  point lower bound gives `c = lower / |E(F_p)|` with `0 <= c <= 1` and the
  exact acceptance inequality required upstream;
- `labeledDecompositionOracle_cap_bound` applies the pinned
  `ECDLP.L116.cap_bound` theorem directly; and
- `labeledDecompositionOracle_cap_bound_of_lower` packages the raw coverage
  lower bound and draw-budget inequality into the adaptive Chernoff failure
  bound.

On a fresh executor restored from current `main`, `lake build
CollectorBinding` completes 9,151 jobs. An initial proof-gate run reported the
old count because the new source was not yet tracked and the gate correctly
discovers sources through `git ls-files`; that run is not validation evidence
for the new module. After staging the source, the corrected full gate reports:

```text
PASS 498 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This closes direct semantic package-level composition with the adaptive cap
theorem. It does not make the finite-choice oracle executable or preserve the
claimed decomposition-machine bit cost. That executable realization,
independent-row success and retries, dense recovery integration, and the final
expected bit-time theorem remain open. [pcc:unverified]

## 2026-11-28 minimal-root endpoint and machine-language bridge

`MachineOracleBridge.lean` imports the production coverage/collector layer and
the pinned upstream `ECDLP.L46_Final` and `ECDLP.L104_Final` machine results.
It proves the following exact finite bounds:

- deleting one x-coordinate removes at most two factor-base points;
- for full factor-base size `f`, the lost `(n+1)`-tuple space is at most
  `2(n+1)f^n`;
- machine-compatible decomposition coverage is at least full coverage minus
  that quantity, and restricting to nonzero targets costs at most one more;
- the fixed-curve predicate `u^2 x in T` has exactly the same coverage count as
  `x in T` on the dilated curve; and
- once `(T.card-1)^(n+1) < p <= T.card^(n+1)`, removing the positive endpoint
  puts all remaining x-values in the exact half-open interval searched by
  `ECDLP.strings`.

Consequently every surviving target has a nonempty canonical machine language.
`lexLeast_some_mem_strings` and `lexLeast_returns_witness` further prove that
the value computed by the upstream machine is a sound member of that language,
not merely a decision bit.
The real-valued corollary
`endpoint_removed_preserves_half_real_lower_bound` proves that at least half of
any supplied coverage lower bound survives whenever the explicit
`2(n+1)f^n` loss is at most half that bound. This makes the remaining numeric
threshold explicit rather than hiding it in an asymptotic assertion.

The pinned upstream source fails Lean 4.35 elaboration because
`L35_Challenge.strings` uses `sInf` without a `noncomputable` marker. The Lake
configuration now applies exactly that one-token compatibility repair after
dependency materialization and before builds. No proposition or proof body is
changed.

Validation commands:

```text
lake build MachineOracleBridge
tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,669 jobs. The full tracked-source gate reports:

```text
PASS 517 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This closes the coverage-set and endpoint mismatch at the semantic language
boundary and imports the upstream fixed-arity subexponential machine theorem.
It does not yet parse the executed machine witness into collector labels while
preserving the machine cost, prove independent-row success and restart cost, or
assemble the final expected bit-time ECDLP theorem. [pcc:unverified]

## 2026-11-29 executable machine-output labels

`MachineLabelBridge.lean` replaces the semantic oracle's arbitrary
`Fintype.equivFinOfCardEq` row ranking at the machine-output boundary with the
direct numeric label `2*x+sign` in a `Fin (2*B)` row space. Its parser is a
strict Lean definition: it decodes the upstream fixed-width big-endian x bits,
requires one sign bit per point, consumes exactly the declared arity, and
rejects both truncated and trailing input.

The checked chain is:

- `decodeBigEndian_encodeBigEndian` proves exact numeric recovery throughout
  the advertised fixed-width range;
- `decodeMachineLabels_encodeMachineLabels` proves the full flattened-list
  round trip;
- `pointOfCanonicalLabel_canonical` proves direct-label uniqueness for
  nonzero points on short Weierstrass curves;
- `canonicalDecTupleLabels_sum` proves the exact v2 collector row equation;
- `decodeMachineLabels_of_mem_strings` binds every upstream language member to
  such a sound row; and
- `decodeMachineLabels_of_lexLeast` applies that result to the exact bitstring
  returned by the upstream machine.

Validation commands:

```text
lake build MachineLabelBridge
tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,670 jobs. The first gate attempt repeated the
old 517-theorem count because the new source had not yet been staged and the
gate discovers sources through `git ls-files`; that attempt is excluded as
evidence. After staging the module, the corrected gate reports:

```text
PASS 545 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This closes functional parsing and semantic row soundness for actual
`lexLeast` output. It does not yet preserve the upstream Turing-machine time
bound: the pinned Mathlib API exposes `TM2ComputableInTime` but no checked
composition/postprocessing theorem, and the point-valued row map remains
semantic rather than an explicitly costed square-root routine. Machine-time
composition, independent rows and retries, executable recovery, and the final
expected bit-time ECDLP theorem remain open. [pcc:unverified]

## 2026-11-29 zero-overhead structured machine output

`MachineLabelRecode.lean` avoids an unavailable generic
`TM2ComputableInTime` composition theorem. The upstream machine already emits
the canonical flattened coordinate/sign bits, so the new output
specification uses those identical bits as an injective encoding of a strict
parsed witness.

The checked chain is:

- `decodeMachinePoints_encodeMachineLabels` proves exact coordinate/sign
  parsing on fixed-width chunks;
- `decodeSelfDescribingPoints_encode` proves that positive arity and total
  encoded length recover the chunk width and the complete point list;
- `decodeParsedMachineOutput_encode` gives the structured output code an
  executable left inverse, and `encodeParsedMachineOutput_injective` proves
  injectivity directly;
- `decodeSelfDescribingPoints_of_mem_strings` proves that every actual member
  of the upstream witness language passes the strict parser;
- `encodeParsedMachineOutput_parsedLexLeast` proves byte-for-byte equality
  with `ECDLP.encOut`; and
- `parsedLexLeast_row_sound` binds every successful structured result to the
  direct `Fin (2B)` labels whose semantic points sum to the queried target;
  and
- `recodeLexLeastMachine_time` is `rfl`, while
  `parsed_decomposition_machine_subexponential` carries over the complete
  upstream `2^(L/k)`-for-every-`k` bound.

Validation commands:

```text
lake build MachineLabelRecode
tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,671 jobs. The module was staged before the
full gate, which reports:

```text
PASS 576 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This closes exact machine-time preservation for the structured output in the
checked encoding. It does not prove independent relation rows, restart cost,
an explicitly costed point-reconstruction/recovery implementation, or the
final expected bit-time ECDLP theorem. [pcc:unverified]

## 2026-11-29 structured machine collector bridge

`MachineCollectorBridge.lean` instantiates the pinned history-dependent v2
collector with the structured output of `MachineLabelRecode`:

- `machineHistoryOracle` returns the parsed machine witness and rejects the
  identity before coordinate encoding. This guard is required because
  `ECDLP.L30.coord` represents infinity as `(0,0)`, which can collide with the
  coordinates of an affine point;
- `machineAnswerDecoder` strictly decodes the witness bits into an exact
  `Fin (n+1) → Fin (2B)` tuple;
- `machineHistoryOracle_hOrc` proves that every accepted decoded row sums to
  the queried curve point;
- `endpoint_removed_machineAcceptance_lower_bound` proves, for every oracle
  history, that endpoint-removed semantic coverage is contained in actual
  machine-decoder acceptance; and
- `machineDecompositionOracle_cap_bound` applies the pinned
  `ECDLP.L116.cap_bound` to this oracle and decoder, carrying the existing
  exponential collector-failure cap to actual machine outputs.

Validation commands:

```text
lake build MachineCollectorBridge
tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,672 jobs. The new module and Lake root were
staged before the full gate, which reports:

```text
PASS 587 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This closes the semantic-oracle substitution at the collector boundary. It
does not yet assemble the checked round-success and retry theorems with the
machine runtime, price semantic point reconstruction and recovery in bit
operations, or prove the final expected bit-time ECDLP theorem.
[pcc:unverified]

## 2026-11-29 machine collector round-space bound

`MachineRoundBridge.lean` packages the structured machine collector as the
concrete `ECDLP.L114.RoundSpec` consumed by the pinned round-failure and
successful-output theorems:

- `machineRootBase_pos` proves that the minimal prime-field root base is
  positive, and `machineDefaultLabels` uses it to remove an artificial
  default-row inhabitance parameter;
- `machineRoundSpec` instantiates `ECDLP.L116.algSpec` with the actual machine
  oracle, direct decoder, canonical factor-base semantics and checked row
  equation;
- `machineRoundSpec_acceptance` identifies its `Acc` field with the concrete
  first-accepted-row collector event;
- `machineRoundSpec_acceptance_cap_bound` transfers the adaptive cap to the
  round's own acceptance event for each planted shift; and
- `machineRoundSpec_pair_acceptance_cap_bound` sums those bounds over every
  `ν < ν₀`, proving that the nonaccepting subset of `[0,ν₀) × tags`, multiplied
  by `exp((2B+s)/4)`, is at most `ν₀·|A|^draws`.

Validation commands:

```text
lake build MachineRoundBridge
tools/lean/proof-gate.sh research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,674 jobs. The new source and Lake root were
staged before the full gate, which reports:

```text
PASS 592 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This aligns the actual machine acceptance cap with the finite probability
space of the checked round theorem. It does not yet combine the other two
round-failure terms into a positive success fraction, derive retry expected
time, price semantic point/recovery operations, or prove the final
subexponential ECDLP theorem. [pcc:unverified]

## 2026-11-29 actual-machine total round-failure bound

`MachineFailureBound.lean` closes the additive three-event counting step:

- `failure_bound_of_round_and_cap` divides a rejection-count cap by
  `Real.exp`, using its strict positivity;
- `failure_bound_of_rat_round_and_cap` transports the pinned rational round
  budget to the real-valued exponential bound;
- `machineRoundSpec_total_failure_of_round_bound` applies that combination to
  the actual machine round's exact rejection event; and
- `machineRoundSpec_total_failure_bound` specializes
  `ECDLP.L114.round_failure_le`, retaining the exact planted-block and local
  lattice-generation terms.

Validation commands:

```text
lake build MachineFailureBound
tools/lean/proof-gate.sh --out /tmp/machine-failure-gate-attached \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,675 jobs. The source and Lake root were staged
before the gate, which reports:

```text
PASS 602 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

No independence assumption is used. The theorem is an explicit upper bound;
positive success still requires a checked strict inequality placing its
normalized right-hand side below one. Successful-round correctness, retry
expectation, semantic point/recovery costs and the end-to-end complexity
theorem remain open. [pcc:unverified]

## 2026-11-29 actual-machine positive round success

`MachinePositiveSuccess.lean` converts the total failure upper bound into an
explicit successful-round witness:

- `strict_card_bound_of_normalized_failure` converts a dimensionless budget
  below one into a strict natural-number cardinality bound;
- `exists_outside_of_real_card_bound` extracts a finite element outside a
  real-bounded failure finset;
- `normalized_machine_budget` checks cancellation of the exact tag-space
  cardinality; and
- `machineRoundSpec_positive_success` specializes all three steps to the
  actual machine round, returning `ν < ν₀`, tags, acceptance, planted-block
  nonsingularity and every `GoodAt` premise.

Validation commands:

```text
lake build MachinePositiveSuccess
tools/lean/proof-gate.sh --out /tmp/machine-positive-success-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,676 jobs. The new source and Lake root were
staged before the gate, which reports:

```text
PASS 606 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The proof uses the exact normalized condition
`exp(-(2B+s)/4) + |I|*2B/ν₀ + sum_i 1/D_i < 1` and no independence premise.
It has not yet established that condition for a chosen asymptotic parameter
schedule. `round_output` still requires actual Howell/CRT and small-prime
results, and retries plus every bit cost remain open. [pcc:unverified]

## 2026-11-29 explicit prime-power machine parameter schedule

`MachineParameterSchedule.lean` instantiates the normalized success theorem
with the production prime-power generator bound:

- `lattice_budget_quarter` proves that `D_i >= 4*|I|` makes the reciprocal
  generator-budget sum at most `1/4`;
- `explicit_normalized_budget` combines `s >= 4`,
  `4*|I|*(2B) <= nu0`, and that lattice bound into a strict budget below one;
- `prime_power_schedule_data` takes `D_i = ell_i^(s-3)/2`, derives positivity
  from `8*|I| <= ell_i^(s-3)`, and invokes
  `ECDLP.L116.genBound_primePow`; and
- `machineRoundSpec_scheduled_positive_success` applies those facts to the
  actual machine round and returns acceptance, planted-block nonsingularity,
  and every selected `GoodAt` premise.

Validation commands:

```text
lake build MachineParameterSchedule
tools/lean/proof-gate.sh --out /tmp/machine-parameter-schedule-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,685 jobs. The source and Lake root were staged
before the gate, which reports:

```text
PASS 610 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The knowledge-base wrapper `scripts/research-kb` is absent in this checkout;
the exact pinned sources inspected directly were
`.lake/packages/ECDLPv2/v2/lean/ECDLPv2/L116_Main.lean`,
`MachinePositiveSuccess.lean`, and Mathlib's
`Analysis/Complex/ExponentialBounds.lean`. The result does not establish an
asymptotic supply of suitable prime factors, discharge `nu0 <= ell_i`, build
Howell/CRT or small-prime outputs, prove a retry bound, or account for bit
costs. [pcc:unverified]

## 2026-11-29 scheduled successful-round output composition

`MachineRoundOutput.lean` composes the explicit schedule with the pinned
successful-round correctness path. The theorem
`machineRoundSpec_scheduled_output`:

- extracts the successful `nu` and tag function from
  `machineRoundSpec_scheduled_positive_success`;
- preserves actual machine acceptance and selected planted-block
  nonsingularity;
- passes every generated-lattice `GoodAt` witness to
  `ECDLP.L114.round_output`; and
- concludes that `runFinal` returns `some o` with `o • P = Q` whenever the
  supplied local results satisfy the exact Howell and PH specifications.

Validation commands:

```text
lake build MachineRoundOutput
tools/lean/proof-gate.sh --out /tmp/machine-round-output-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,686 jobs. The full gate reports:

```text
PASS 611 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The knowledge-base wrapper `scripts/research-kb` remains absent. The exact
pinned primary interfaces inspected directly were
`.lake/packages/ECDLPv2/v2/lean/ECDLPv2/L114_Main.lean` (`HowellSpec`,
`howell_localSol`, `round_output`) and `L114_Crt.lean` (`localSol_of_ph`,
`runFinal_complete`, `runFinal_sound`). No executable Howell implementation
exists in the pinned source tree. Accordingly, the theorem preserves Howell
and PH specifications as assumptions and makes no runtime claim for them.
[pcc:unverified]

## 2026-11-29 prime-order singleton machine schedule

`MachinePrimeOrderSchedule.lean` specializes the selected prime powers to a
single prime group order. The theorem
`machineRoundSpec_primeOrder_positive_success` fixes `q = ell = N`, exponent
one, selected set `univ : Finset (Fin 1)`, and `nu0 = 8B`. It proves:

- the prime-power, cofactor-one, coprimality, and nonzero conditions;
- pairwise coprimality and `N = product_i q_i` as explicit conclusions;
- the exact sample budget `4*(2B) <= 8B`;
- the generator-size condition `8 <= N^(s-3)` from `8B <= N`, root-base
  positivity, and `s >= 4`; and
- existence of an accepted shift with unique-factor nonsingularity and
  `GoodAt`.

Validation commands:

```text
lake build MachinePrimeOrderSchedule
tools/lean/proof-gate.sh --out \
  /tmp/machine-prime-order-schedule-gate-final \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,686 jobs. The strengthened final gate reports:

```text
PASS 612 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This removes the abstract selected-factor-family hypothesis for prime-order
groups, not the semantic coverage/draw hypotheses or the executable Howell,
retry, and bit-cost obligations. [pcc:unverified]

## 2026-11-29 prime-order final-output composition

`MachinePrimeOrderOutput.lean` composes
`machineRoundSpec_primeOrder_positive_success` with the pinned
`ECDLP.L114.round_output` theorem. The selected set is all of `Fin 1`, so the
complementary Pohlig--Hellman premise is impossible. The remaining local
recovery input is one exact `HowellSpec` result for the unique factor. From
that result the theorem returns `o` satisfying both
`runFinal q P Q res = some o` and `o • P = Q`, while preserving acceptance,
the tags, and unique-block nonsingularity.

Validation commands:

```text
lake build MachinePrimeOrderOutput
tools/lean/proof-gate.sh --out \
  /tmp/machine-prime-order-output-gate-final \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,688 jobs. With the new source and Lake root
staged, the full gate reports:

```text
PASS 613 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The repository KB wrapper was unavailable. Direct primary-source checks used
the pinned `ECDLPv2/L114_Main.lean` and `L114_Crt.lean`. Those files prove
correctness from `HowellSpec` but do not contain an executable Howell
implementation. Coverage/draw instantiation, retry expectation, a costed
local solver, and complete bit complexity remain separate obligations.
[pcc:unverified]

## 2026-11-29 executable prime-order Howell recovery

`MachinePrimeHowell.lean` implements the `v = 1` specialization of Lemma 6.5
from the pinned paper. It uses `Fin.find?` to select a nonzero pivot, applies
two field projections to clear coordinates zero and one, then returns
`-r_2/r_3` from a row with nonzero coordinate three. The formal development
proves:

- additive closure of the input rows equals their `ZMod N` linear span;
- each clear stage preserves exactly the old span intersected with the
  corresponding coordinate kernel;
- the two cleared coordinates remain zero;
- `primeHowell_spec`, including sound `some` and complete `none` branches; and
- `machineRoundSpec_primeOrder_howell_output`, which runs the solver on the
  actual machine rows and reaches checked final output without a Howell
  premise.

Validation commands:

```text
lake build MachinePrimeHowell
tools/lean/proof-gate.sh --out /tmp/machine-prime-howell-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,689 jobs. With the source and Lake root staged,
the full gate reports:

```text
PASS 637 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

Primary sources checked were `ECDLPv2/L114_Main.lean`, `L114_Crt.lean`, Lemma
6.5 in the pinned `v2/paper.pdf`, and the two independent Python references in
`scripts/index_calculus/theorem1_planted/impl_a` and `impl_b`; the repository
KB wrapper was unavailable. Three length-`s` scans and two four-coordinate
projection passes give `O(s)` field operations and
`O(s * poly(log N))` bit operations under standard modular arithmetic. That
cost is a source-level bound, not a theorem in the Lean machine-cost model.
Coverage/draw instantiation, retry expectation, and complete
relation-generation bit complexity remain separate obligations.
[pcc:unverified]

## 2026-11-29 prime-order retry density and expectation

`MachinePrimeRetry.lean` audits the finite one-round seed space used by the
actual machine theorem. It proves the eighth-budget arithmetic, applies the
pinned three-event failure count, derives that at least half the seeds avoid
the failure union, and invokes the existing exact finite geometric-tail
theorem for fresh independent retries. It also proves pointwise that every
seed in the counted successful event reaches `runFinal = some o` and
`o • P = Q` through the executable prime Howell solver.

Validation commands:

```text
lake build MachinePrimeRetry
tools/lean/proof-gate.sh --out /tmp/machine-prime-retry-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,690 jobs. With the module and Lake root staged,
the full proof gate reports:

```text
PASS 645 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

The exact scope is conditional: `s >= 8`, `16B <= N`, and the theorem's
explicit coverage and sufficient-draw hypotheses. Independence is not inferred
from an existential witness; it appears only in the geometric law for fresh
independent repetitions of the finite uniform seed experiment. The primary
sources were Theorem 1 and Lemmas 6.4--6.10 of the pinned `v2/paper.pdf`,
`ECDLPv2/L114_Main.lean`, `ECDLPv2/L116_Main.lean`, and
`MachineFailureBound.lean`. The repository KB tools were unavailable, so the
direct-primary-source fallback was used and recorded. [pcc:unverified]

## 2026-11-29 canonical prime-field machine coverage and draws

`MachinePrimeCoverage.lean` composes the checked canonical `A = 0`
one-twelfth dilation theorem with the production-to-machine boundary bridge.
It proves the elementary curve-cardinality bound `#E(F_p) <= 3p`, the
factor-base bound `|FB| <= 2|T|`, and the exact endpoint/identity loss bound.
Writing `D = 48*4^(n+1)*C_n`, the checked root-size hypothesis

```text
2^(n+1) * 2*D * (2*(n+1)*2^n + 1) <= |T|
```

together with `(T-1)^(n+1) < p` implies the denominator-free endpoint budget
and hence machine-compatible density `1/(6D)` on every selected good
dilation. The concrete draw count `12*D*(2*B+s)` then satisfies the machine
draw inequality by equality. The theorem preserves the source quantifier: at
least one twelfth of nonzero dilations are good; it makes no claim for the
fixed model `u = 1`.

Validation commands:

```text
lake build MachinePrimeCoverage
tools/lean/proof-gate.sh --out /tmp/machine-prime-coverage-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,691 jobs. With the source and Lake root staged,
the full gate reports:

```text
PASS 655 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

This result removes the free coverage fraction, draw budget, average-energy
parameter, dilation-dependent endpoint-loss premise, and free integer loss
budget for the checked canonical family. It does not prove that the displayed
root-size threshold is compatible with a growing-arity subexponential
relation-generation cost, or a subexponential ECDLP algorithm.
[pcc:unverified]

## 2026-11-29 canonical coverage growth envelopes

`MachinePrimeCoverageGrowth.lean` proves the following exact natural-number
bounds:

```text
C_n <= (1024*(n+2))^(3*(n+1)+3)
D_n <= (1024*(n+2))^(4*(n+1)+4)
root_threshold_n <= (1024*(n+2))^(6*(n+1)+6)
```

It also proves the direct field-size corollary: if

```text
((1024*(n+2))^(6*(n+1)+6))^(n+1) < p
```

and `p <= |T|^(n+1)`, then `|T|` exceeds the sufficient canonical coverage
threshold. The logarithm of this displayed sufficient field bound is
`O(n^2 log n)`, so the coverage conditions permit arity below the
square-root-log scale. The Big-O interpretation is ordinary arithmetic
reading of the exact checked inequality; it is not a separately formalized
asymptotics-library theorem.

Validation commands:

```text
lake build MachinePrimeCoverageGrowth
tools/lean/proof-gate.sh --out /tmp/machine-prime-coverage-growth-gate \
  research/tensor_boolean_breakthrough_20261031/lean
```

The targeted build completes 9,692 jobs. The full staged gate reports:

```text
PASS 661 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

These bounds show that coverage-threshold growth is not the immediate
asymptotic obstruction. They do not establish a growing-arity decomposition
oracle cost, relation-collection cost, linear-algebra cost, or total
subexponential ECDLP theorem. [pcc:unverified]

## 2026-11-29 fixed-arity versus growing-arity quantifiers

The primary formal source
`.lake/packages/ECDLP/lean/ECDLP/L35_Challenge.lean` defines
`SubexponentialRateStmt m` with quantifier order

```text
exists M_m, forall k >= 1, exists C_(m,k), forall L,
  time(M_m,L) <= C_(m,k) * 2^(L/k).
```

`L104_Final.lean` proves `subexponentialRate_all : forall m,
SubexponentialRateStmt m`. This permits the machine and constants to depend on
the fixed arity. It does not state a single machine or constant bound uniform
in growing `m`.

The pinned primary paper `v2/paper.pdf`, Section 7, explicitly records the
same limitation. Its Proposition 7.2 gives a paper-level uniform engine bound
only under assumptions (E) and (N), and Theorem 7's `p^o(1)` algorithm is
conditional on those assumptions. The repository research-KB executable is
not exposed in this runtime, so this audit used the pinned theorem sources and
paper directly.

`GrowingArityQuantifierGap.lean` checks two directions:

- `pointwise_does_not_imply_growing_diagonal` gives the exact countermodel
  `cost(m,L)=2^m`: every fixed-arity row is subexponential, but the diagonal
  `m=L` is not.
- `uniform_exponent_bound_implies_along_schedule` proves a sufficient uniform
  interface. If `cost(m,L) <= 2^e(m,L)` for all arities and lengths, and
  `e(schedule(L),L) <= b_k + L/k`, then the scheduled cost is at most
  `2^b_k * 2^(L/k)`.

Validation command:

```text
lake build GrowingArityQuantifierGap
```

The targeted build completes 9,693 jobs. The logical countermodel does not
refute the actual decomposition engine; it proves that the current fixed-arity
theorem cannot alone discharge the growing-arity step. The remaining formal
route is to prove an explicit uniform exponent bound corresponding to
Proposition 7.2 (including its hypotheses and machine model), prove the chosen
schedule makes that exponent sublinear, and compose relation collection and
linear algebra. The full staged proof gate reports:

```text
PASS 664 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

[pcc:unverified]

## 2026-11-29 exact uniform-schedule balance

Section 7.3 of the pinned `v2/paper.pdf` balances the conditional uniform
engine exponent against the dense relation/linear-algebra exponent by choosing
the arity at the square-root scale of the engine denominator. The new
`UniformScheduleBalance.lean` isolates that arithmetic in natural numbers.

For fixed coefficients `A`, `B`, and `H`, it defines

```text
e(m,L) = A * (m*L / (r(L)*r(L)))
       + B * (L/m)
       + H * (L/r(L)).
```

Lean checks all of the following:

- at the schedule `m=r(L)>0`, the exponent equals
  `(A+B+H)*(L/r(L))` exactly;
- if `r(L)` eventually dominates `(A+B+H)*k` for every fixed `k`, the
  scheduled exponent is eventually at most `L/k`;
- the finitely many smaller lengths are absorbed by the explicit constant
  `sum_{L<L0} e(r(L),L)`, producing the all-length form
  `e(r(L),L) <= b_k + L/k`;
- any cost uniformly bounded by `2^e(m,L)` therefore satisfies the scheduled
  `C_k*2^(L/k)` bound.

Validation command:

```text
lake build UniformScheduleBalance
```

The targeted build completes 9,694 jobs. This proves the balance and
finite-prefix steps without asymptotic notation. It deliberately does not
prove the premise `cost(m,L) <= 2^e(m,L)`: the pinned paper derives its
corresponding estimate in Proposition 7.2 only under (E) and (N). Formalizing
or replacing that uniform engine estimate remains the decisive engine-side
obligation. The full staged proof gate reports:

```text
PASS 670 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

[pcc:unverified]

## 2026-11-30 uniform engine primary-source audit and certificate interface

The external theorem names absent from the pinned ECDLP dependency were
located in Anthropic's public `formal-math` repository. The `eth` project was
introduced by commit
`16a5ce41304fcdaea4e0be7c132e1c361dc26da5` on 2026-10-26. Its `eth` tree hash
is `6215627c537a6acb2f2d307021027e565b9bc111`, identical to the tree at the
audited current repository commit
`db8472ee0fe3ebea21765160a6e3a04f5eaba4c5`.

The source audit found the exact quantifier order:

```text
GroupingExplicit := exists C1, forall alpha E arg a b K g N P B tau T SE, ...
RecursionSolves := forall c, exists C0, forall rho x0 D Alg, ...
```

Therefore `C1` is uniform over every machine, network, and arity input; `C0`
depends only on the fixed piece exponent `c` and is uniform over recursion
level, clique arity, label length, instance, and input tables. The closed
source theorems are `ExplicitCost.groupingExplicit` and
`ExplicitCost.recursionSolves`.

The exact source hashes are recorded in
`UNIFORM_ENGINE_SOURCE_AUDIT.md`. A token scan found no `sorry`, `admit`,
`axiom`, or `native_decide` in either target proof file. GitHub Actions run
40442388505, job `verify (eth)`, succeeded for the introduction commit on
2026-10-27; its build and comparator steps passed.

The initial local cache command could not fetch Mathlib binaries because
`lakecache.blob.core.windows.net` returned HTTP 403. The audit therefore used
the pinned Lean 4.33.1 toolchain and Mathlib commit
`0df444a360eaa60ab8c11dca51a86af692955474` to compile from source:

```text
lake build ExplicitCost.GroupingLemma CountedRecursion.Main
Build completed successfully (4399 jobs).
```

A fresh `AuditUniform.lean` importing the two targets and printing their
axioms produced:

```text
'ExplicitCost.groupingExplicit' depends on axioms:
  [propext, Classical.choice, Quot.sound]
'ExplicitCost.recursionSolves' depends on axioms:
  [propext, Classical.choice, Quot.sound]
```

No project-specific axiom appears in either theorem's kernel dependency set.

Locally, `UniformEngineCertificate.lean` defines one eventual threshold for
all admitted arities and proves that such a uniform binary-exponent bound,
eventual schedule admissibility, and scheduled sublinearity imply the global
all-length `C_k*2^(L/k)` rate. It explicitly charges the finite exceptional
prefix to a sum. Its paper-exponent specialization composes directly with
`UniformScheduleBalance.lean`.

Validation command:

```text
lake build UniformEngineCertificate
```

The targeted build completes 9,695 jobs. The external source theorems validate
the abstract engine's uniform quantifier order; they do not instantiate the
ECDLP network. Still open are a formal adapter proving network correctness,
uniform size/node-cost bounds and the hypotheses corresponding to (E) and
(N), derivation of the explicit exponent certificate, and composition with
relation collection, linear algebra, recovery, and verification. Therefore
this is not yet a subexponential prime-field ECDLP theorem.

The full staged proof gate reports:

```text
PASS 672 thm 0 trusted research/tensor_boolean_breakthrough_20261031/lean
```

[pcc:unverified]

## 2026-11-30 Lean 4.35 source-port replay

The pinned external source was also ported to Lean 4.35.0 and mathlib commit
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. The exported theorem source
files are unchanged. The joint target command completed 4,534 jobs, and a new
axiom print returned the same three standard axioms for both theorems. The
portable patch, exact pins, verifier, retained ENOSPC attempt and succeeding
independent replay are recorded in
[`lean435_port/`](lean435_port/README.md). The patch itself passed a
detached-base `git apply --unidiff-zero --check`, applied without fuzz, and
the replay completed all 4,534 jobs with the same axiom output.

[pcc:unverified]
