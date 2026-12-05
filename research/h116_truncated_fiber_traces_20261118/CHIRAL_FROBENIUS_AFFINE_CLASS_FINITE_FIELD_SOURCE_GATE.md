# H116 affine-class finite-field source gate

Protocol: `H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004`.

This file binds the first scored execution to the first merged `main` revision
containing these exact bytes. It is a source and custody record, not a
mathematical, scalar-recovery, complexity, or ECDLP claim. [pcc:unverified]

## Frozen inputs

```text
6f17b54782042fa4a462184fc08bbf89f415fca96fbb95550d27911aa345a8a1  h116_affine_class_finite_field.rs
482ba70ac37121e538c96f32dd3bd30d2f791fc07bb840d6c727806b0266c90e  h116_affine_class_finite_field_verify.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
ae7ff8e493f0c4c01f520fa9860a7e01e15500becdb862f1da51a7f4f03d67e7  lean/H116ReturnPhase.lean
d64141ef43119286a9341b5471b3757447f0bbd42aaaa0822111a6ee0c01e13d  CHIRAL_FROBENIUS_AFFINE_CLASS_FINITE_FIELD_PROTOCOL.md
e6cf65c4e64e7b909892c72c1a952a18996100d48312afe9f807020ac4295caa  CHIRAL_FROBENIUS_AFFINE_CLASS_FINITE_FIELD_LAUNCH.json
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
674bbf55476b18b8444daccd3639262303355e454735a3a9c5915370781145b8  h116_chiral_branch_residual_parity.rs
f066f40a89efbfb6195ddb5ba8f71f0a0bcb50331157a0133356c8c541c3e85c  CHIRAL_PARENT_CHILD_FROBENIUS_LIFT_TREE_RESULT.json
8da02901c5621f24e2c1678bce73f3d098b2e409eaf4b05789dae1ebdc5d222d  h116_affine_torsor_rational_two_torsion.rs
3e30e2e92bbc77e11d14819a2f0ceb21a74e52b728e515256f5624b82053bbfe  h116_affine_torsor_rational_two_torsion_verify.rs
aeccf0e6dde5442811bb4c31d52ca67ca0637fd2807e574b521d9269f0882578  evidence/h116-r2t-46360683864/result.json
```

## Pre-run controls

Both new sources compiled with `rustc 1.100.0 (0ef1bc386 2026-11-09)` under
`--edition=2021 -O -D warnings`. Only label-free self-tests executed:

```text
h116 affine-class finite-field selftest: pass fixed=16,8 cycles=2x8
h116 affine-class verifier selftest: pass models=11984 direct-fp2 fixed=16,8
```

The small-curve regression enumerates every nonsingular marked model over
`p=5,7,11,13`. It requires square-root-table point counts to equal an
independent character sum and repeated-addition `E[4]` counts to equal the
fourth-division-polynomial count. This regression caught and blocked an
omitted `B` term in the tangent numerator before the freeze; both separately
written group laws now use `3x^2+2Ax+B`. [pcc:unverified]

The verifier separately reconstructs all 11,984 expected ledger coordinates
and marked source/dual coefficients. It will reject an omitted, duplicated,
extra, or substituted model. Its quadratic-fiber test uses explicit arithmetic
in a separately constructed `F_(p^2)`, while the producer uses quotient-ring
Frobenius and polynomial gcd controls. [pcc:unverified]

`lake build H116ReturnPhase` completed 1,290 jobs. The scoped repository proof
gate reported `PASS 258 thm 0 trusted`. The three new endpoints use only
`propext`, `Classical.choice`, and `Quot.sound`; neither `sorry` nor
`native_decide` occurs.

The scored producer `--run` and verifier `--verify` entry points have not
executed at this gate. No candidate bit, scalar score, selected feature,
shuffle statistic, or finite-field class count has been read. [pcc:unverified]

Qualified attempt `46369859245` passed the merged contract and then stopped in
the build job because sparse checkout omitted `h116_field.rs` and
`src/hash/sha256.rs`. Its run and replay jobs were skipped. This revised gate
binds those already-pinned dependencies explicitly; no scored entry point ran
in the failed attempt. [pcc:unverified]

## Qualified execution rule

The manual workflow must run only from merged `main`, verify every hash above,
and preserve the following controls with the result:

1. byte-exact replay of the committed parent-child lift-tree aggregate;
2. byte-exact replay and independent verification of the complete compatible
   affine-class table;
3. two byte-identical producer result/ledger pairs and one independent
   verifier in the run job;
4. a third byte-identical producer pair and second independent verifier in the
   replay job; and
5. internal SHA-256 manifests and receipts naming the exact merged revision.

No AWS identity or timing conclusion is part of the screen. Wall time is a
transport diagnostic only.
