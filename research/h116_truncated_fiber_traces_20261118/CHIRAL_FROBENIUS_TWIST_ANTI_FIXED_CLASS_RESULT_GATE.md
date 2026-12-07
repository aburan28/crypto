# H116 twist anti-fixed affine-class result gate

Protocol: `H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005`.

Qualified workflow run: `46385827818`, attempt `1`, workflow revision
`7729ec75d6682b39fc9086715d6b13acd666a0ba`.

Primary GitHub artifact [pcc:unverified]: `15365673954`, name
`h116-twist-anti-fixed-evidence-46385827818-1`, digest
`sha256:d03b4cb5b6e1a958a5caa4e8f7878e446479b4a881f824ae76b789d024d7be6f`.

Replay-qualified GitHub artifact [pcc:unverified]: `15365239497`, name
`h116-twist-anti-fixed-verified-46385827818-1`, digest
`sha256:10396d0e8d0024cf47ab5c3e46cf19557f04c959e2611d8c11c012102c48af3e`.

The connector-downloaded ZIP archives and every internal file passed SHA-256
checks. The primary and final result/ledger pairs compare byte for byte. The
tracked evidence directory preserves the two original manifests, the mutation
rejection, every nonduplicate replay receipt and one deterministic
lossless binary-XZ encoding of the byte-identical producer/replay ledger. The
checked `h116_ledger_columnar.py` codec reconstructs the original TSV byte for
byte, and `SHA256SUMS` covers the tracked package. [pcc:unverified]

```text
b84339c3e3602aa5030e2f06fc45077aac42b3f2d34b73098b2aa6f709eaca15  evidence/h116-twist-anti-fixed-46385827818/result.json
255f19dbc27a12b2709bf1b6b003d05e015d1c7ba3e3653ebd9c2af3fee5df19  evidence/h116-twist-anti-fixed-46385827818/models.bin.xz
c5bb6abd3503e0a16d34a8827d4c9ac883fc7ba1dc9d4ce88a7a52c8a146f20d  xz -dc evidence/h116-twist-anti-fixed-46385827818/models.bin.xz
9d2beaf10acda872c64122b1a3cd50e6c6c93e0b21927ccd06bc8a18b5062361  codec-unpacked models.tsv
193233451f9459a05bf583196754159f38590c4f199375a80d2a74ee26d9d643  evidence/h116-twist-anti-fixed-46385827818/replay.json
1425e8c8b4ca36fada67fe87c840f089e03af90eb04e2b0e92db73df3cca86e3  evidence/h116-twist-anti-fixed-46385827818/verification.json
ac4bf47592eb76b09fedd6ff34eebadb43df647b4ccf9d49f0975ef5aac10aef  evidence/h116-twist-anti-fixed-46385827818/run.json
5574d9a600dd89e0349345b7e1f29e3470a4b09a9bbddd60e2120938db5174f3  evidence/h116-twist-anti-fixed-46385827818/mutation.stderr
aff6bc9c7e951aa79b3665e3e9d649d4235b2cd27be758f2b1a9ef048430d072  evidence/h116-twist-anti-fixed-46385827818/ORIGINAL_EVIDENCE_SHA256SUMS
84d447aaf49267ea23eabdf73218ed24d54f2ae08f7b162f62de7b0891b12dcc  evidence/h116-twist-anti-fixed-46385827818/ORIGINAL_VERIFIED_SHA256SUMS
afc8e50ae21f90a430ee8721ab442b54d84285ac757df182ec0533d4da74a11b  evidence/h116-twist-anti-fixed-46385827818/SHA256SUMS
```

The frozen result is `CALIBRATED_NONEXACT`: feature 5, polarity 0, coverage
`41/1520`, matches `25/41`, family-wise empirical `p=0.792042958262`, zero
total-exact rules and zero covered-exact rules. The signature control is
`22/41` with `p=0.981449841347`.

Three producer result/ledger pairs were byte-identical. Two separately
executed verifier passes reconstructed all 11,984 marked models and the
complete result. All 11,984 ordinary/twist torsion gates and 60,264 explicit
Frobenius-sign checks passed. The lift-tree and rational-two-torsion controls
were reproduced exactly, and the independent verifier rejected the twist
count mutation. No timing comparison is admitted.

The tracked interpretation, frozen source and rendered report are sealed by
these hashes:

```text
f188793ca207730f382b7a8b7ce47d00a760e5c9fab1a49e52ec98b76e268edf  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_EXPERIMENT.md
f1218a90ecdcfb1f5697294265d96d4f3b3909c3394527528f648842148ab8a8  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_PROTOCOL.md
242a3aedcae16d9bd63abadef3e10d5b6c4cdbc988ab9b9f94998d44679c7303  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_SOURCE_GATE.md
af6e7cc9dbb8262428cdb4715854581dea9dc72413c65f84d2e584fc6f7ed9c0  CHIRAL_FROBENIUS_TWIST_ANTI_FIXED_CLASS_LAUNCH.json
e3085af9fdb4c4648c413cbff7a84ed8eae3fdffbcea50760e8eb276f4f8e7e6  h116_twist_anti_fixed_class.rs
13ae152cbf87a48e12f4ecb6e1022ae135d2f8f4e19e173435d7f7c2b6526a93  h116_twist_anti_fixed_class_verify.rs
add895799ee0693938b5c365d80dd0065af17cc4696bebb9434fd1bf881ec558  h116_ledger_columnar.py
b4b568349915a89253a7cb171a1e406304bce9298bd346925593bb0c54c09468  reports/run-20261130T1001Z/REPORT.md
9e8bc525b4020f4688885e32f7a65273c59f09b8a8ba85636c1b284f85859bb2  reports/run-20261130T1001Z/REPORT.pdf
b1db0bdde43d8339edb406731267be98466d030ac7716ad201fe0fb71db361af  reports/run-20261130T1001Z/twist-anti-fixed-result.dot
f00731f9df2141364fdccbc147e42c5ab3544b29cde07330ec2370f97f0b8628  reports/run-20261130T1001Z/twist-anti-fixed-result.png
0cff6d102d96710e8b5170f7170b20bb7277845ef788d60735ce7226a8af494a  reports/run-20261130T1001Z/twist-anti-fixed-result.svg
e35d7d065862842b70f3d03dda51029d778a3fb1a94c82616bd72f7fd9c401c6  ../../.github/workflows/h116-twist-anti-fixed-class.yml
```

The decision gate therefore closes `28/32` as nonexact on this panel and
opens the preregistered `23/27` successor. No scalar, ECDLP, generic-runtime or
speed claim is made. Independent replay is not signed PCC verification.
[pcc:unverified]
