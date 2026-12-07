# H116 twist anti-fixed affine-class source gate

Protocol: `H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005`.

This gate freezes the first field-level implementation before a producer
`--run` or verifier `--verify` execution reads the class-`28/32` outcomes. It
is a source and custody record, not a scalar-recovery, complexity, novelty, or
ECDLP claim. [pcc:unverified]

## Frozen inputs

```text
e3085af9fdb4c4648c413cbff7a84ed8eae3fdffbcea50760e8eb276f4f8e7e6  h116_twist_anti_fixed_class.rs
13ae152cbf87a48e12f4ecb6e1022ae135d2f8f4e19e173435d7f7c2b6526a93  h116_twist_anti_fixed_class_verify.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
5e71528efd0884842bc59fb6afcea879e360694b909fe4982a6c953f2b1a4a7f  lean/H116ReturnPhase.lean
f1218a90ecdcfb1f5697294265d96d4f3b3909c3394527528f648842148ab8a8  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_PROTOCOL.md
af6e7cc9dbb8262428cdb4715854581dea9dc72413c65f84d2e584fc6f7ed9c0  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_LAUNCH.json
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
674bbf55476b18b8444daccd3639262303355e454735a3a9c5915370781145b8  h116_chiral_branch_residual_parity.rs
f066f40a89efbfb6195ddb5ba8f71f0a0bcb50331157a0133356c8c541c3e85c  CHIRAL_PARENT_CHILD_FROBENIUS_LIFT_TREE_RESULT.json
8da02901c5621f24e2c1678bce73f3d098b2e409eaf4b05789dae1ebdc5d222d  h116_affine_torsor_rational_two_torsion.rs
3e30e2e92bbc77e11d14819a2f0ceb21a74e52b728e515256f5624b82053bbfe  h116_affine_torsor_rational_two_torsion_verify.rs
aeccf0e6dde5442811bb4c31d52ca67ca0637fd2807e574b521d9269f0882578  evidence/h116-r2t-46360683864/result.json
57b59c581775b9086b5d04b42a24d46e381acfc48121fd4942a4dbeea9d65a0d  evidence/h116-affine-class-46370817790/result.json
9b21c02a1c98662e26b84f8d43216abb347e5a4b4e1dbfc61c42dbecf8514860  evidence/h116-affine-class-46370817790/models.tsv.xz
bc39a9812eb7e0433d436f0609315e72d598b4e6381756541a3240b059494414  xz -dc evidence/h116-affine-class-46370817790/models.tsv.xz
```

## Pre-run controls

Both new sources compiled with `rustc 1.100.0 (0ef1bc386 2026-11-09)` under
`--edition=2021 -O -D warnings`. Their local binaries had SHA-256
`417d6a59...3fc7a9` and `b7e67bf8...5cabad`; binary hashes are diagnostic,
not cross-run reproducibility claims. Only label-free self-tests executed:

```text
h116 twist anti-fixed finite-field selftest: pass anti-fixed=8,16 cycles=2x8
h116 twist anti-fixed verifier selftest: pass models=11984 direct-fp2 anti-fixed=8,16
```

The producer and verifier separately enumerate every nonsingular marked model
over `p=5,7,11,13`. For each curve and its canonical least-nonsquare twist,
they require direct point counts to match character sums and repeated-addition
`E[4]` counts to match fourth-division-polynomial counts. They also require
`#E + #E^d = 2p+2`, opposite traces, equal rational `E[2]`, and a Frobenius
sign check on every rational twist four-torsion point. [pcc:unverified]

The producer represents the inverse twist image directly in
`F_p[s]/(s^2-d)`. The verifier instead constructs an unrelated irreducible
quadratic field, searches for a square root of `d`, applies field exponentiation
for Frobenius, and reconstructs all 11,984 marked coefficients from the cohort.
The verifier will reject an omitted, duplicated, substituted, or altered ledger
coordinate. [pcc:unverified]

The complete finite affine census and Lean endpoints independently fix the
candidate classes and anti-fixed counts `28 -> 8`, `32 -> 16`. The source also
retains the preceding `16/25` and `17/22` class counts as controls. The hosted
build must decompress and independently verify the exact Protocol 004 result
before any new scored run begins.

The new producer `--run` and verifier `--verify` entry points have not executed
at this gate. No class-`28/32` field count, target coverage, selected feature,
scalar match count, shuffle statistic, or verdict has been read.
[pcc:unverified]

## Qualified execution rule

The manual workflow may run only from the first merged `main` revision that
contains these bytes. It must verify every frozen hash and retain:

1. exact lift-tree, rational-two-torsion, and Protocol 004 predecessor controls;
2. two byte-identical new producer result/ledger pairs and one independently
   written verifier pass;
3. a third byte-identical producer pair and a second verifier pass in replay;
4. deterministic within-curve shuffles with family-wise reselection; and
5. internal manifests and receipts naming the exact merged revision.

No AWS identity or timing conclusion is part of the scientific screen. Wall
time is a transport diagnostic only.
