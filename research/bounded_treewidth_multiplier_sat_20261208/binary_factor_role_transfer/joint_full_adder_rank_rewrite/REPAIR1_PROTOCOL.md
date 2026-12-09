# BTMS1 joint full-adder proof-control repair 1 protocol

Frozen: 2026-12-08T19:26:45Z, after attempt-1 result PR #7379 merged at
`1f42a3e08d8b6c925c4e66f55472a50d6013cdbd` and before any repair source,
checker call, solver call or census replay.

Status: **NOT RUN**. This document changes one invalid proof-control
assumption. It does not change the `JFA5` circuit language, enumerate a model,
score a multiplier or authorize a conclusion. `[pcc:unverified]`

## Predecessor and exact defect

Attempt 1 is fixed by:

- [`ATTEMPT1_FAILURE.md`](ATTEMPT1_FAILURE.md), SHA-256
  `246d703ffdacf5495560c3fc8cadbb018a908b7141715abe1b8f8a1f2d07b27b`;
- [`ATTEMPT1_SUMMARY.json`](ATTEMPT1_SUMMARY.json), SHA-256
  `eac8c7dcd5d15c6e813c965a774a26c740d56cfc1ad6cc003393586034f48a32`;
- exhausted runner SHA-256
  `6e4084b51ef63524f71cf12ba6169f5fde56b4a2401df3f0fe13c010a85501d0`.

Both authorized calls stopped identically on the first `K=1` formula. The
frozen checker accepted both the 23-line CaDiCaL proof and the empty proof,
explicitly reporting that the input instance was UNSAT by unit propagation.
The checker was correct; the attempt-1 protocol incorrectly required every
empty proof to be rejected. No `K=1` cell or downstream result was admitted.

The repair hypothesis is deliberately narrow:

> Separating self-certifying input CNFs from proof-dependent CNFs removes the
> attempt-1 false invalidation, while an independent proof-dependent sentinel
> preserves the rejected-to-accepted prefix boundary control.

Failure of the repaired command remains `INVALID` or `CENSORED`, not evidence
against joint full-adder synthesis.

## New command and immutable inputs

The attempt-1 command is retired. Repair source must register only this new
experimental entry point:

```text
tensor-multiplier-synth joint-full-adder-rank-rewrite-repair1 \
  <toolchain-dir> <sentinel-formula.cnf> <sentinel-proof.drat> <out-dir>
```

Before creating a nonempty output tree, the command must require the existing
tool hashes:

- CaDiCaL:
  `dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8`;
- `drat-trim`:
  `11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce`.

The independent sentinel is the already admitted BTMS1 w1/k1 pair, supplied
as explicit command arguments and later bound by the pre-call receipt:

- formula path:
  `research/bounded_treewidth_multiplier_sat_20261208/results/w1-k1/round-00/formula.cnf`;
- formula SHA-256:
  `a26911ef186ed96c096df9b9b414316a0234df420182138cada5470a544ad856`;
- formula size: 8,535 bytes, 106 variables and 656 clauses;
- proof path:
  `research/bounded_treewidth_multiplier_sat_20261208/results/w1-k1/round-00/proof.drat`;
- proof SHA-256:
  `d2bb0c2065d2de232478b9b1e51260958512e62f3b5926ae253f2df8fcb7113c`;
- proof size: 2,903 bytes and 187 complete nonempty textual lines.

The prior admitted proof-control report has SHA-256
`b491700f0da62d4efc40b5e2c8d2b5ed41b7b503575e18425e097801fe31a289`.
It is evidence for the frozen expected boundary, not a runtime verdict input.
The repair runner must derive its own checker calls from the exact formula and
proof bytes.

Any path mismatch, hash mismatch, special file, malformed proof line or
unexpected tool version is `INVALID` before the complete census can begin.

## Checker verdict parsing

Every checker call retains the exact argv, exit status, normalized stdout,
stderr and hashes under the output tree. The attempt-1 limits, logical-path
redaction and timing quarantine remain unchanged. Exactly one explicit
checker verdict is required:

- exit 0 with one `s VERIFIED` and no `s NOT VERIFIED` is accepted;
- exit 1 with one `s NOT VERIFIED` and no `s VERIFIED` is rejected;
- every other exit/output combination is `INVALID`.

For the unit-propagation marker, split stdout at line feeds, remove at most one
leading carriage return and one terminal carriage return from each line, and
count lines exactly equal to:

```text
c UNSAT via unit propagation on the input instance
```

No substring, case-folded or whitespace-trimmed match is allowed.

## Two proof-control modes

For every cumulative final CNF on which CaDiCaL returns exit 20, the repair
must retain the exact nonempty textual proof and run `drat-trim` first on the
empty prefix and then on the complete proof. The proof-control JSON is written
before its admission decision is interpreted.

### Mode A: `self_certifying_input`

This mode is admitted exactly when all of the following hold:

1. the empty proof is accepted;
2. its normalized stdout contains exactly one unit-propagation marker;
3. the complete proof is accepted; and
4. the empty and complete calls each have one unambiguous explicit verdict.

The first accepted line and rejected immediate predecessor fields must be
`null`; no binary prefix search is meaningful because acceptance begins at
the zero-line prefix. Missing or duplicate markers are `INVALID`, even if the
checker otherwise accepts.

### Mode B: `proof_dependent`

This mode is admitted exactly when all of the following hold:

1. the empty proof is rejected;
2. the complete proof is accepted;
3. binary search over complete textual proof-line boundaries finds the first
   accepted prefix; and
4. its immediately preceding complete-line prefix is rejected and differs by
   exactly one line.

Every probed prefix and both adjacent boundary calls are retained. An
accepted empty proof cannot enter this mode.

The report schema must expose at least the formula/proof hashes and sizes,
mode, `full_accepted`, `empty_accepted`, `empty_rejected`, exact marker count,
first accepted line, rejected immediate predecessor, `admitted` and all
checker call records. The two modes are exhaustive only after the checker has
returned one explicit verdict for the empty proof; no inferred default is
allowed.

## Independent proof-dependent sentinel

Before any new CaDiCaL call, apply the repaired control to the immutable w1/k1
sentinel and require all of these independently reproduced values:

- mode: `proof_dependent`;
- complete proof accepted;
- empty proof rejected;
- empty unit-propagation marker count: zero;
- first accepted complete-line prefix: 183;
- rejected immediate predecessor: 182;
- admitted: true.

Write the sentinel formula, proof, every tested prefix, all checker captures
and its report beneath `proof-boundary-sentinel/`. Any divergence stops the
complete command as `INVALID`. This control establishes that the same frozen
checker still rejects a genuinely insufficient proof even when a separate
census cell is self-certifying.

## Source-only controls

Before the repaired complete command can be bound to a runner, source tests
must cover at least:

1. exact recognition of one normalized unit-propagation marker;
2. rejection of absent, duplicate, padded and case-mutated markers;
3. admission of a self-certifying truth tuple only when empty and full are
   accepted and the exact marker count is one;
4. admission of a proof-dependent truth tuple only for an adjacent
   rejected/accepted boundary;
5. rejection of ambiguous verdicts, a rejected full proof, a nonadjacent
   boundary and a mode/field mismatch;
6. the exact sentinel formula/proof hashes and expected 182/183 boundary;
7. removal of the retired command from dispatch and registration of the new
   repair command with its exact argument count; and
8. writing a proof-control report before any failed admission is returned.

These tests may parse and classify frozen bytes but must not invoke CaDiCaL,
`drat-trim`, the native census or the complete command.

## Everything else remains frozen

Repair 1 changes no other protocol field. In particular, all of the following
remain exactly as frozen in [`PROTOCOL.md`](PROTOCOL.md), SHA-256
`4bf37aeae413a26f7ac96fc14ae6adea14521a147bf0e97b4d642ef793085830`:

- exact `K=1..5` XOR2/AND2/OR2 two-output DAG grammar;
- eight-row truth-table semantics, nonconstant and transitive-liveness gates;
- canonical bytes, isomorphism quotient and exact selector blockers;
- complete SAT enumeration through final UNSAT at every `K`;
- independently typed native canonical augmentation and exact corpus equality;
- planted full-adder, final-AND and selector-blocker mutation controls;
- semantic insertion at multiplier cell `(row=1,column=1)`;
- exhaustive 64/256 multiplication replay;
- immutable baseline, sum-only predecessor and mutation anchors;
- 64/4,096-restart MinFill/MinDegree scoring with no early success exit;
- exact structural, operation, coefficient, memory and separator-rank gates;
- canonical width-three and disclosed width-four scope; and
- all canonical-gadget, raw-serialization, address-space and per-process wall
  limits.

Width five remains closed. No secret indices, signs, pair/half tables or
relation data may enter the command. No family or complete index-calculus
claim is authorized. Git is the only artifact store for this lane.

## Execution custody and stop rules

After this protocol merges:

1. create a separate source-only PR and do not invoke the repair command;
2. merge that source, build it twice in distinct fresh release target
   directories, and require byte-identical executables;
3. publish a separate pre-call receipt binding the merged source, this
   protocol, exact sentinel inputs, toolchain, runner and fresh paths;
4. authorize exactly two complete local calls: first and deterministic repeat;
5. require byte-identical logical artifact trees before interpretation; and
6. publish all raw and compact artifacts in a separate result PR.

There is no third attempt-1 call and no unreceipted repair call. A sentinel,
checker, SAT/native, mutation, replay or anchor disagreement is `INVALID`.
Reaching a frozen census cap or process limit is `CENSORED`. Only a complete,
controlled, deterministic run may return the original finite JFA verdict and
advance to held-out scaling; every family statement and complete
relation-collection/linear-algebra cost claim remains a later gate.
