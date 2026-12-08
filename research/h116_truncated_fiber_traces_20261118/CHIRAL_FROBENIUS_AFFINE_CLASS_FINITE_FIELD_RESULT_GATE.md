# H116 affine-class finite-field result gate

Protocol: `H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004`.

Qualified workflow run: `46370817790`, attempt `1`, workflow revision
`93938578e50aa06f2c35ec8dd51b7795da68525c`.

Verified GitHub artifact [pcc:unverified]: `15355639878`, name
`h116-affine-class-verified-46370817790-1`, digest
`sha256:a8e9a5600cfe5f63578c6c7a171959086008d1110c779b9f849f7639cb63c191`.

The connector-downloaded ZIP and every internal file passed SHA-256 checks.
The primary and final result/ledger pairs compare byte for byte. The tracked
evidence directory preserves every nonduplicate extracted file and one
deterministic XZ-compressed copy of the byte-identical producer/replay ledger.
`ORIGINAL_SHA256SUMS` is the downloaded artifact manifest, while `SHA256SUMS`
covers the tracked package. [pcc:unverified]

```text
57b59c581775b9086b5d04b42a24d46e381acfc48121fd4942a4dbeea9d65a0d  evidence/h116-affine-class-46370817790/result.json
9b21c02a1c98662e26b84f8d43216abb347e5a4b4e1dbfc61c42dbecf8514860  evidence/h116-affine-class-46370817790/models.tsv.xz
bc39a9812eb7e0433d436f0609315e72d598b4e6381756541a3240b059494414  xz -dc evidence/h116-affine-class-46370817790/models.tsv.xz
433a10fef47b4da3b8a227fdf4f12256c7ec0fd44077f2473f376a6cbc90e88f  evidence/h116-affine-class-46370817790/replay.json
90196f025d67b17a7d60179a352f2bd86c0830095829c4130660f9450c01cc82  evidence/h116-affine-class-46370817790/verification.json
e0d4c45e7115c6b9c5e7e627ffe39a299abe3d46857523fb04a282bb8bc211a5  evidence/h116-affine-class-46370817790/run.json
7948bb0e6230e936cd12a97de3fb1dbee943ad5c23a51721731db57c278921bf  evidence/h116-affine-class-46370817790/ORIGINAL_SHA256SUMS
222d1a9ac15e2943cb9682f7a2cc10010d32cd5c8845f940808db671177da6f9  evidence/h116-affine-class-46370817790/SHA256SUMS
```

The frozen result is `CALIBRATED_NONEXACT`: feature 4, polarity 1, coverage
`27/1520`, matches `19/27`, family-wise empirical `p=0.234561874542`, zero
total-exact rules and zero covered-exact rules. The signature control is
`12/19` with `p=0.824993897974`.

Three producer result/ledger pairs were byte-identical. Two separately
executed verifier passes reconstructed all 11,984 marked models and accepted
the complete result. The lift-tree and rational-two-torsion predecessors were
also reproduced exactly. No timing comparison is admitted.

The successor's three finite-module endpoints separately passed
`lake build H116ReturnPhase` (1,290 jobs) and the scoped proof gate
`PASS 261 thm 0 trusted`. They do not change the Protocol 004 result.

The tracked interpretation, successor protocol, formal source, receipts and
rendered report are sealed by these hashes:

```text
8ff47af68749896bbe1ee95acad46157deb53287c150083b5dfa94ce32fee8c2  CHIRAL_FROBENIUS_AFFINE_CLASS_FINITE_FIELD_EXPERIMENT.md
f1218a90ecdcfb1f5697294265d96d4f3b3909c3394527528f648842148ab8a8  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_PROTOCOL.md
5e71528efd0884842bc59fb6afcea879e360694b909fe4982a6c953f2b1a4a7f  lean/H116ReturnPhase.lean
79797fb7eca105647bda8889946ffbaef86a30aa2788146a5a32c384798b12b9  lean/receipts/twist-anti-fixed-build.txt
f5f7ca0a312d1284f73ecd17a2f455e40129a7fe4f23a806b7e585c44787bd0b  lean/receipts/twist-anti-fixed-audit.txt
f3d0280ae25f470db38be93161021e505a5405f8025b9b233956875f0597e933  reports/run-20261130T0750Z/REPORT.md
d9b403c0f320694b10f14e24cc989e5ecc8743cb8ffcf33ea4b77ab1411cf8c7  reports/run-20261130T0750Z/REPORT.pdf
```

The decision gate therefore closes `16/25` as nonexact on this panel and
opens the preregistered `28/32` successor. No scalar, ECDLP, generic-runtime or
speed claim is made. Independent replay is not a signed PCC verification.
[pcc:unverified]
