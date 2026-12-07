# H116 reciprocal fixed-subgroup class-23/27 source gate

Protocol: `H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006`.

This gate freezes the implementation before a scorer `--run` or independent
verifier `--verify` execution reads the class-`23/27` scalar outcomes. It is a
source, control, and custody record. It is not a scalar-recovery, complexity,
novelty, or ECDLP claim. [pcc:unverified]

## Frozen inputs

```text
4036a544e25ee3cef48792a5a980cda5998e75bc04d0ac1bdd902b01109aa036  h116_fixed_subgroup_23_27.rs
4d33d733fe1a4206ea29877e4d7ea527b5c202fd6cdf41b23518a52b498819cf  h116_fixed_subgroup_23_27_verify.rs
e3085af9fdb4c4648c413cbff7a84ed8eae3fdffbcea50760e8eb276f4f8e7e6  h116_twist_anti_fixed_class.rs
13ae152cbf87a48e12f4ecb6e1022ae135d2f8f4e19e173435d7f7c2b6526a93  h116_twist_anti_fixed_class_verify.rs
e5f508ffb20586f500b0c54c8f6529a6157893a339f9dc42cdd5356c689ecdc8  h116_producer.rs
577015b44fae9828b9bddf1b2afc0403e4f44d732b3a01325f42253f0982cc82  h116_field.rs
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  ../../src/hash/sha256.rs
514af558f8e8581a685b75f11f7701b8b1dcfac5bb14b7abaff20bff3ab5e3d5  lean/H116ReturnPhase.lean
7eccc73e0234294ff247105fe4bd8cac4c67453345c65b0bfe58252803ddf399  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_PROTOCOL.md
38bdcd785643a5fc247513de30d2c31533489d5910ef83f4865fc756d8392c65  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_SEEDS.json
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
a18f7b60cff7a038263ad0e1c7b68d8fe9e8fc3caf8845361be1c1f269330c6b  CHIRAL_FROBENIUS_AFFINE_TORSOR_RESULT.json
aeccf0e6dde5442811bb4c31d52ca67ca0637fd2807e574b521d9269f0882578  evidence/h116-r2t-46360683864/result.json
57b59c581775b9086b5d04b42a24d46e381acfc48121fd4942a4dbeea9d65a0d  evidence/h116-affine-class-46370817790/result.json
b84339c3e3602aa5030e2f06fc45077aac42b3f2d34b73098b2aa6f709eaca15  evidence/h116-twist-anti-fixed-46385827818/result.json
2d4acdca272d6a6d7366ac1353b3d59a16dcc987931957b2cae24a8c501c8ffb  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_LAUNCH.json
```

The launch-manifest hash is filled into the hosted contract from the exact
bytes tracked beside this gate. The workflow itself is deliberately not
self-hashed; its contract pins every scientific input listed here.

## Pre-run controls

All four Rust sources compile with `rustc 1.100.0 (0ef1bc386 2026-11-09)`
under `--edition=2021 -O -D warnings`. Only label-free self-tests have run for
the two new sources:

```text
h116 fixed-subgroup 23/27 selftest: pass fixed=8,4 anti=4,8 cycles=4x4
h116 fixed-subgroup 23/27 verifier selftest: pass streams and target order
```

The scorer and separately structured verifier parse the complete fresh
Protocol 005 geometry ledger, apply the frozen signature, trace,
determinant, rational-two-torsion, and reciprocal rational-four-torsion gates,
and independently derive every shuffle and cyclic-placebo stream from the
seed manifest. Both require 1,520 targets, 11,984 model rows, 20,520 unique
seed-receipt rows, all 16 rule cells in each of the three arms, explicit
ordinary/twist `E[4]` and shuffle counts, and byte-identical result
serialization. [pcc:unverified]

The existing replay-qualified geometry producer freshly reconstructs every
ordinary and canonical-twist curve. Its existing independent verifier checks
all ledger coordinates, point counts, torsion counts, quadratic-field twist
maps, and Frobenius signs before the new scorer is admitted. This reuse is a
fresh recomputation in the custody run, not reuse of the Protocol 005 result
ledger. [pcc:unverified]

`lake build H116ReturnPhase` completed. The repository axiom auditor checked
17 theorems with zero failures and zero trusted `native_decide` declarations.
The new endpoints prove fixed counts `8/4`, anti-fixed counts `4/8`, absence
of affine fixed points for both representatives, and the conditional
reciprocal selector. These statements do not identify the Rust matrices with
elliptic Frobenius. [pcc:unverified]

The new scorer `--run` and verifier `--verify` entry points have not executed
at this gate. No class-`23/27` field coverage, selected feature, scalar match
count, shuffle statistic, placebo result, or verdict has been read.
[pcc:unverified]

## Qualified execution rule

The manual workflow may run only from the first merged `main` revision that
contains these bytes. It must verify all frozen hashes and retain:

1. three byte-identical freshly generated geometry ledgers, their Protocol
   005 result sidecars, and two passes of the existing geometry verifier;
2. three byte-identical new result and seed-receipt pairs plus two passes of
   the separately written new verifier;
3. independent rejection of one ordinary-`E[4]`, one twist-`E[4]`, and one
   placebo-offset mutation;
4. deterministic within-curve shuffles with family-wise reselection in the
   candidate, constant-signature, and cyclic-placebo arms; and
5. internal manifests and receipts naming the exact merged revision.

No AWS identity or timing conclusion is part of the screen. Wall time is a
transport diagnostic only.
