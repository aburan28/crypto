# H116 reciprocal fixed-subgroup class-23/27 result gate

Protocol: `H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006`.

Qualified workflow run: `46407409078`, attempt `1`, workflow revision
`9a5226040db714e0a8c9d4a54b856252c1579f12`.

GitHub artifact custody `[pcc:unverified]`:

```text
15373990572  h116-fixed-subgroup-build-46407409078-1     ef9d1ba3d4de0075560e11e4101005f3582305bb9c9600b8edc3bdf80cdb7dee
15373001749  h116-fixed-subgroup-evidence-46407409078-1  b64d11717738d4a4948cb63054e70f30f32861124aa289dcccb06dec9479e780
15373046978  h116-fixed-subgroup-verified-46407409078-1  2caa7a3ae25eba8c4dd1ffad3d22565cfe908e59935df2189b7930ca1e93b5e0
```

The connector-downloaded ZIP bytes match all three upload digests.  Every
internal manifest passes.  Three producer/ledger pairs, three scorer/result
pairs and three seed receipts are byte-identical; two separately executed
independent verifier passes match.  The verifier rejects the ordinary `E[4]`,
twist `E[4]` and placebo-offset mutations. [pcc:unverified]

The frozen result is `CALIBRATED_NONEXACT`:

| arm | coverage | matches | family-wise p |
|---|---:|---:|---:|
| candidate | 63/1,520 | 39/63 | 0.386380278252 |
| signature control | 49/1,520 | 26/49 | 0.999267756895 |
| cyclic placebo | 66/1,520 | 42/66 | 0.212838662436 |

There are zero total-exact and zero covered-exact rules.  No replacement arm
or completion rule is fit.  All candidate coverage occurs on `p=241`.

Tracked package receipts:

```text
ad1896caf881661083f8f96e5826295afd9d517a98e0e74c408e355ef348c4ba  result.json
b84339c3e3602aa5030e2f06fc45077aac42b3f2d34b73098b2aa6f709eaca15  geometry-result.json
e7a76e7917ba32231c03414fd213579a7db23f607179cf12cd5f5f475c0fed65  models.bin.xz
405dfe84cd34afec82e7240b9948f250ce83c310b3e4cdd64f0062cb51761937  seed-streams.tsv.xz
b491dfafb1be74fc9b2645adbed16b1c73a1f70cb23c95f22c94e499cf961a3e  replay.json
06fb8d5552874bc82b59a07ee223dc1efa8be132ca59bdcf82c55ea139a22bd5  verification.json
2bd2477be32f76faa9075eaae91b5b9fd1526774218127c33f4ac666b2a3d71e  run.json
11321fc32a713423425e0b54f0977a073e97f5c4cc46969f0094681123fb028a  SHA256SUMS
```

The decision gate closes the named `23/27` rule as nonexact on this panel.
There is no scalar, ECDLP, generic-runtime or speed claim.  Independent replay
is not signed PCC verification. [pcc:unverified]

The frozen source, interpretation and rendered report are sealed by:

```text
7a6ae814d6156825321dcfcec221cd6a478ff30c25a00705d43bdcac60d1834f  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_EXPERIMENT.md
7eccc73e0234294ff247105fe4bd8cac4c67453345c65b0bfe58252803ddf399  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_PROTOCOL.md
80fbc9e6de09f29d88c3fdb13cd2e2ce0c040355764bd2cd78e1a6a749557d1d  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_SOURCE_GATE.md
2d4acdca272d6a6d7366ac1353b3d59a16dcc987931957b2cae24a8c501c8ffb  CHIRAL_FROBENIUS_FIXED_SUBGROUP_23_27_LAUNCH.json
4036a544e25ee3cef48792a5a980cda5998e75bc04d0ac1bdd902b01109aa036  h116_fixed_subgroup_23_27.rs
4d33d733fe1a4206ea29877e4d7ea527b5c202fd6cdf41b23518a52b498819cf  h116_fixed_subgroup_23_27_verify.rs
923e1a17903e2dc1062a04d665116141a86fb70f68a564357b875c0fdaf17a20  reports/run-20261130T1114Z/REPORT.md
6e79ead5ee49cbcac33b18a343ca483fb89ec4f71074f6289a54c6736f4f94b7  reports/run-20261130T1114Z/REPORT.pdf
27f3fa28dd3f0ea2b68f7830cdf6720df10b7cd1088ff11aa922eda8a59269dc  reports/run-20261130T1114Z/fixed-subgroup-result.dot
c925d6464d9c17f8d52d6a48a08a01009ee4d3dad28695c5278b7e866f1a6e88  reports/run-20261130T1114Z/fixed-subgroup-result.png
004acad85626db9bdee458b3a768a42bec0dba1c9f20c5b0f77f4789b508c9f0  reports/run-20261130T1114Z/fixed-subgroup-result.svg
088495750d6b1d4b21cea171342d1ddb21dccacb658593afd73fc8511ef29824  .github/workflows/h116-fixed-subgroup-23-27.yml
```
