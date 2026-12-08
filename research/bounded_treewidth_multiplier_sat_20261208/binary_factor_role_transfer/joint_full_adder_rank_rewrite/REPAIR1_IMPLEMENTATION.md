# BTMS1 joint full-adder proof-control repair 1 implementation

Implemented: 2026-12-08T19:59:40Z, after repair protocol PR #7381 merged
at `be377c0f4104ce4cf81240057c782a6b2d507432` and draft source PR #7384
was opened from a tracking-only commit.

Status: **SOURCE ONLY / NOT RUN**. Compiling and testing this source did not
invoke CaDiCaL, `drat-trim`, the native census or the complete command. No
`JFA5` census cell, candidate score or experiment verdict is admitted.
`[pcc:unverified]`

## Source binding

- Repair protocol SHA-256:
  `d7f613a5506a57463ace4e51efd3a17d8bffc7711952c0f03551bbb2adcff94c`.
- Builder and command dispatch:
  `crates/hashed-ecdl-tensor/src/bin/tensor-multiplier-synth.rs`, SHA-256
  `4e33b62dbb68cd21e267bdcf6bf9adf8059bfb565eb60b0c4385e31d14dadb21`.
- Census, proof-control and scoring module:
  `crates/hashed-ecdl-tensor/src/bin/tensor_multiplier_synth/joint_full_adder.rs`,
  SHA-256
  `f9e69df32dca93b3c9e230dcf714fb2073374fc397e6a2ec23d2f6cf6ea3a6d1`.
- Cargo lock SHA-256:
  `192c1d7e8bf2c3bbfb084721d192a6ab08d86d67adbb452cc3f79cff70ccfec0`.
- Source-only PR: #7384.
- Registered command:

  ```text
  tensor-multiplier-synth joint-full-adder-rank-rewrite-repair1 \
    <toolchain-dir> <sentinel-formula.cnf> <sentinel-proof.drat> <out-dir>
  ```

The attempt-1 `joint-full-adder-rank-rewrite` entry point is absent from
dispatch. The replacement requires exactly six process arguments.

## Two-mode proof control

The repair uses JFA-local report types so the earlier BTMS1 proof controls are
unchanged. Every tested complete proof records formula and proof hashes and
sizes, all checker calls, both explicit verdict bits, the exact empty-proof
unit-propagation marker count, mode, adjacent boundary fields and admission.

Checker stdout is split only at line feeds. Per line the parser removes at
most one leading and one terminal carriage return, then compares bytes exactly
with `c UNSAT via unit propagation on the input instance`. It does not trim,
case-fold or accept substrings.

- `self_certifying_input` requires an unambiguous accepted empty proof,
  exactly one marker, an unambiguous accepted complete proof and null prefix
  fields.
- `proof_dependent` requires an unambiguous rejected empty proof, no marker,
  an unambiguous accepted complete proof and adjacent rejected/accepted proof
  prefixes.

Ambiguous verdicts and malformed mode fields produce `admitted=false` in a
retained report. The census writes the per-cell proof-control report before it
interprets failed admission.

## Independent sentinel and solver ordering

Before creating a nonempty output tree, the command checks the unchanged
CaDiCaL and `drat-trim` executable hashes and requires regular-file sentinel
inputs with the frozen hashes, sizes and textual line counts. The sentinel is
copied beneath `proof-boundary-sentinel/` and checked with the same repaired
path. It must independently reproduce proof-dependent mode, empty rejection,
zero markers, line-182 rejection and line-183 acceptance.

Only a matching sentinel report is passed to the complete runner. Therefore
the first possible CaDiCaL call remains inside `run_sat_census`, after every
sentinel checker call and its report. Sentinel failure returns `INVALID` and
retains the Git artifact tree without entering the SAT or native census.

## Source-only controls

The binary unit suite now covers exact marker recognition and CR handling;
absent, duplicate, padded and case-mutated markers; both admitted truth
tuples; ambiguous and rejected verdicts; nonadjacent and mode-mismatched
fields; exact committed sentinel bytes and 182/183 constants; retired/new
dispatch and exact argument width; and record-before-failed-admission order.

At this freeze, all 11 repair-filtered tests (10 JFA-local plus dispatch), the
complete 51-test `tensor-multiplier-synth` binary suite and binary clippy with
`-D warnings --no-deps` pass. These are in-process Rust tests only.

The full library run completed 220 of 221 tests and deterministically failed
the pre-existing untouched
`relations::tests::thue_chain_accepts_a_zero_target_numerator` assertion at
`src/relations.rs:591`; an exact isolated rerun fails at the same location.
This PR changes no library source. The inherited failure is recorded rather
than repaired in an unrelated source-only experiment PR. Repository gates are
recorded on PR #7384 and are not experiment evidence.

## Unchanged scope and next boundary

The repair changes no gate grammar, SAT blockers, canonicalization, native
census, mutation control, multiplier insertion, anchor, order-search,
resource, separator-rank or width gate. Width five remains closed. No secret
indices, signs, pair tables, half tables or relation data enter this path.

After this source merges, a separate pre-call receipt must bind two fresh
byte-identical release builds, the merged source, protocol, sentinel and
toolchain. Only that receipt may authorize the first and deterministic-repeat
complete calls. Git remains the only artifact store.
