# H117 quadratic trace-fiber relative-holonomy source gate

Protocol: `H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001`.

This gate freezes the first producer, independently structured verifier,
formal bridge, protocol, randomness and inputs before a scored `run` or
`verify` entry point executes. It is not a scalar-recovery, novelty,
complexity or ECDLP claim. [pcc:unverified]

## Frozen hashes

```text
780a7a5a4d31f3161bacd31b7c4d12266477060f2a6288da42c332350ced1925  h117_quadratic_trace_holonomy.rs
8aca3cbb6db6c1b8e51cbfccf46ef0078358925604c7ea48b628f484c9e78991  h117_quadratic_trace_holonomy_verify.rs
f5683c8671c23eeeb674968d811fa124fcc520eb20f9a4b6552d4e99e8801250  lean/H117RelativeHolonomy.lean
ab822a781c6a8d1b0ba1657ce011ec68a70d4c0b8fa725005d826a58a33e99d8  lean/lakefile.toml
de699d37e87a81c0ae55a9172bd02558f9f9c7163c55010e2e77e2b884d9ba4d  H117_QUADRATIC_TRACE_FIBER_RELATIVE_HOLONOMY_PROTOCOL.md
24826ad6f07879bac8621ff5de4e1ea9c581625a2859afaa2eedc178ca524e55  H117_QUADRATIC_TRACE_FIBER_RELATIVE_HOLONOMY_SEEDS.json
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d  FORMAL_SCALAR_OOS_RESULT.json
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
```

## Pre-run checks

Both Rust sources compile with `rustc 1.100.0`, `--edition=2021 -O -D
warnings`. Only their label-free self-tests executed:

```text
h117 quadratic trace-holonomy selftest: pass base=13 anti_fixed=11 nu=2
h117 quadratic trace-holonomy verifier selftest: pass anti_fixed=11 nu=2
```

The tests construct `F_11[u]/(u^2-2)`, enumerate a base curve and its
anti-fixed subgroup in different loop orders, translate a quadratic trace
fiber, check its complete holonomy digest, and exercise deterministic seed
plumbing. They do not use the four OOS curves or read a scalar-label outcome.

Lean 4.34.1/Mathlib at the pinned manifest built the new imported target in
3,093 jobs. The five printed endpoints depend only on combinations of
`propext`, `Classical.choice` and `Quot.sound`; none contains `sorryAx` or
`native_decide`. The theorem identifies the complete trace fiber with the
anti-fixed subgroup and factors relative holonomy through that equivalence.
It deliberately does not formalize the coordinate selector. [pcc:unverified]

The producer and verifier `run`/`verify` entry points have not executed. No
OOS selector count, candidate bit, parity score, shuffle statistic, control
score, operation total or verdict has been read. [pcc:unverified]

## Qualified local execution rule

Execute only after the commit containing these exact bytes is pushed. Retain:

1. two byte-identical producer result/ledger/seed-receipt triples;
2. two verifier passes reconstructing all 1,394 targets;
3. all target-independent spectrum, rational-section, rescaling, placebo and
   planted controls;
4. exact partitioned operation counts and verifier repeated-addition steps;
5. rejection of all three frozen mutations; and
6. a source-linked result report, visual and PDF.

If any frozen hash or semantic control fails, retain the failure and do not
fit a replacement.
