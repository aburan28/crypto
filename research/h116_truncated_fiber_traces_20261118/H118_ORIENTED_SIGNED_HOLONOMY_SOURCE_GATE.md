# H118 oriented signed-holonomy source gate

Protocol: `H118-ORIENTED-SIGNED-RELATIVE-HOLONOMY-OOS-001`, amended by
`H118-ORIENTED-SIGNED-HOLONOMY-PROTOCOL-ERRATUM-001` before implementation.

This gate freezes the producer, independently structured verifier, conditional
formal bridge, protocol, randomness and fresh public toy panel before a scored
`run` or `verify` entry point executes. It makes no novelty, scalar-recovery,
complexity or ECDLP claim. [pcc:unverified]

## Frozen hashes

```text
569d3afaefbc9ca5c414cf3d9c0cedd422b20aecb145d88113e3b42bcb55a1f0  h118_oriented_signed_holonomy.rs
217fd861a3c620b332acdbaf3b4a650360cc2fe0ef7ce82d08ae3dcedc9c3755  h118_oriented_signed_holonomy_verify.rs
1686b2f614a0941dd23ea710e5261b9f80b3841a57a6db8b400b1b628eba8e70  h117_quadratic_trace_holonomy.rs
2935b9c233fa039d9818c6c7e6893bc0959a2514fe095d35546f162b15086c45  h117_quadratic_trace_holonomy_verify.rs
7ff46784c7da325f4bf49899432aea9797e153ef0444ff1c89829e9c3809a552  lean/H118OrientedHolonomy.lean
f36db279cf386f69cf81c367ee3dd91e775a06691aab60e825979d8160b4fbf2  lean/H116FiberTrace.lean
f4d3ae0275ec4ccf0745a364655b862b8ed44116ebadaa12b81d2f21227c7d53  lean/lakefile.toml
d5edba4e4b8faad9c1baeadb265716d20d03be4d1a2647dc5e35b0c0325bea7b  lean/lean-toolchain
448001927883bb6f0ed6099a08c3b5fc7c4f60e7cd20d7e1f0179c3ef7d685fe  lean/lake-manifest.json
67b406656c91f1c0cdd8ca04a944f676c54a38b8874720b2b42a78a25b7317a0  H118_ORIENTED_SIGNED_HOLONOMY_OOS_PROTOCOL.md
7373492d47391e16b7810fdbc9bcc55512f235db2e7d4b96a9044d1da2cff800  H118_ORIENTED_SIGNED_HOLONOMY_PROTOCOL_ERRATUM.md
534d50ad7826077361c54a931c283c0f203317138e702eea1587db1a98831807  H118_ORIENTED_SIGNED_HOLONOMY_SEEDS.json
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
```

The H118 wrappers compile the named H117 files with `include!`, so their bytes
are part of this freeze rather than an implicit dependency.

## Pre-run checks

Both Rust sources compile with Rust 1.100.0, `--edition=2021 -O -D warnings`.
Only their label-free self-tests executed:

```text
h118 oriented signed-holonomy selftest: pass anti_fixed=11 nu=2 bits=0/1
h118 oriented signed-holonomy verifier selftest: pass anti_fixed=11 nu=2 bits=0/1
```

The tests construct an anti-fixed subgroup over
`F_11[u]/(u^2 - 2)` and check that the quadratic character of the oriented
coefficient complements under negation. They do not enumerate the four frozen
panel curves and do not read a scalar-label outcome.

The pinned Lean 4.34.1/Mathlib manifest built `H118OrientedHolonomy` in 3,165
jobs. The exact auditor reports one theorem, zero failures and zero
`native_decide` declarations. Its only axioms are `propext`,
`Classical.choice` and `Quot.sound`. The theorem proves a conditional
odd-order orbit-pair bridge from a binary anti-invariant observable; the
concrete coordinate selector and character law remain experimental validity
conditions. [pcc:unverified]

The repository knowledge-base wrapper was invoked for the oriented
anti-fixed mechanism, trace-zero signed coordinates and the Lean declaration,
but its executable is unavailable in this checkout. The protocol therefore
records the primary-source and repository-path review used as fallback; lack
of a KB hit is not an absence or novelty claim.

The producer and verifier `run`/`verify` entry points have not executed. No
panel selector count, candidate bit, parity score, pair-null statistic,
control score, operation total or verdict has been read. [pcc:unverified]

## Qualified local execution rule

Execute only after the commit containing these exact bytes is pushed. Retain:

1. two byte-identical producer result/ledger/seed-receipt triples;
2. two verifier passes that independently reconstruct all 1,242 targets;
3. exact selector-negation, signed-complement, x-invariance, alternate-basis,
   complete-spectrum, rational-section, pair-placebo and planted controls;
4. the 4,096 preregistered pair-preserving null replicates and exact plus-one
   empirical p-value;
5. partitioned operation counts and verifier repeated-addition steps;
6. rejection of the three frozen semantic mutations; and
7. a source-linked result report, editable visual and inspected PDF.

If any frozen hash or semantic control fails, retain the failure and do not
fit a replacement.
