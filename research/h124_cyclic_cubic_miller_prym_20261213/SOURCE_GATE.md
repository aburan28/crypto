# H124 pre-outcome source gate

Protocol: `H124-CYCLIC-CUBIC-MILLER-PRYM-001`

This gate was assembled before the first complete scalar-labelled panel run.
The structural panel was selected before the cover evaluator existed. No full
feature, label, score or calibration stream existed when these hashes were
frozen. Every claim remains `[pcc:unverified]`.

## Bound sources

```text
09793fdb71174f7a0d3b5314aec7ce890d22396b6651e90dd338b47a70ed9138  PROTOCOL.md
eb91b1dc7e267bf3c70b45a586538b0699fb2099cf6be5d3eaacc7edaaa66edd  ASSESSMENT.json
e5a8c6c5a86644845ea3afd3be8701e94d274c51d84da6fffe3b5f8449abe1bc  H124_STRUCTURAL_PANEL.json
f69b0c18398d13ed5fa8c6467ccd2791352ed098424f677d08169ac56de471e1  SEEDS.json
e250d30f0239a1c667b31c56431e8337aa78a935c894da53c08809a020c5127d  h124_panel_selector.rs
61b1b1483d87d706dcafeb71d5b3e47a8713d60b8c62c072f80e2940fb397cd9  h124_producer.rs
f237cf662697aa0ce5af8a8e535bf2a7d441c1123487cecd93741882cf6007c6  h124_verifier.rs
1429889e93553a9597728a5ff1fc2eea643dc285c04fe9c08cd0bb43de6a57e4  h124_scorer.rs
c5e5aa21d81ccd4c641e85bd4a16d336c1de9604dd6814696860bc71122a6e7b  h124_mutator.rs
1531afdee0c4a4989f3b63f9f409e5818e273cd12118983feaa5a38c824fb7b9  run_h124.sh
3ded5296c442261ea7d4282fa3057fcb9df921fea650e7671814bfcd942638ab  lean/H124CyclicCubicMillerPrym.lean
```

## Qualification receipt

- `rustc 1.100.0 (0ef1bc386 2026-11-09)`.
- Selector, producer, independent verifier, scorer and mutator compile with
  `--edition=2021 -O -D warnings`.
- All five source-only self-tests pass.
- Pinned rustfmt accepts all five Rust sources.
- Bash syntax accepts the single execution entry point.
- Lean 4.34.1 against mathlib commit `d13f23b723b8a846827a245b89c10fc7d3f11612`
  accepts nine scoped theorems; printed axioms contain only `propext` and
  `Quot.sound`, with no `sorryAx` or trusted native decision.
- Protocol, assessment, panel and seeds parse; the retained panel is
  byte-identical to a fresh selector output.
- Repository diff checks pass.

Any semantic change to a bound source requires a new source-gate commit before
execution. The admitted next action after this gate is pushed is exactly one
invocation of `run_h124.sh` on this five-curve panel. The entry point itself
requires two byte-identical producer/verifier/scorer passes and six mutation
refusals.
