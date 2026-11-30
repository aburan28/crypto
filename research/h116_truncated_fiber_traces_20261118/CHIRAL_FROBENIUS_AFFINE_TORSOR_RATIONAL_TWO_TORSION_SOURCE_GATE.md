# H116 rational-two-torsion affine-lift source gate

Protocol: `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-R2T-003`.

This file binds the first scientific execution to the first merged `main`
revision containing these exact bytes. It is a source/custody record, not a
mathematical or ECDLP claim. [pcc:unverified]

## Frozen inputs

```text
8da02901c5621f24e2c1678bce73f3d098b2e409eaf4b05789dae1ebdc5d222d  h116_affine_torsor_rational_two_torsion.rs
3e30e2e92bbc77e11d14819a2f0ceb21a74e52b728e515256f5624b82053bbfe  h116_affine_torsor_rational_two_torsion_verify.rs
429ef0d68ceeafa2c8030d4cb8b0ac071e1925bdb5315908b01d7401037e9d48  lean/H116ReturnPhase.lean
fc2cb02c2fb473ca5cc42839ab7f9a65963cd3ac6bd05de316c430492a98e62f  CHIRAL_FROBENIUS_AFFINE_TORSOR_RATIONAL_TWO_TORSION_PROTOCOL.md
0169996907951f7394d7ebc11db082fea9027d7668ec04a65309b7436c9875bd  CHIRAL_FROBENIUS_AFFINE_TORSOR_RATIONAL_TWO_TORSION_LAUNCH.json
a18f7b60cff7a038263ad0e1c7b68d8fe9e8fc3caf8845361be1c1f269330c6b  CHIRAL_FROBENIUS_AFFINE_TORSOR_RESULT.json
```

The parent result is byte-identical to producer executions one, two and three
from qualified GitHub run `46356120170`; its independent-verifier digest is
`1fcb791b0bd99ff1bf830d00fb5f5ee3798a3a93ae6e6e74e2f197bd5e465480`.
[pcc:unverified]

## Pre-run checks

With `rustc 1.100.0 (0ef1bc386 2026-11-09)`, both frozen sources compile under
`--edition=2021 -O -D warnings`. Only their algebra fixtures were executed:

```text
h116 rational-two-torsion selftest: pass origins=16 excluded_fixture=3,6,9
h116 rational-two-torsion verifier selftest: pass
```

`lake build H116ReturnPhase` completed 1,290 jobs. The repository proof gate
reported `PASS 255 thm 0 trusted` for the full H116 Lake project; the two new
theorems use only `propext`, `Classical.choice`, and `Quot.sound`. The exact
scientific `--run` and `--verify` entry points have not executed at this gate.
[pcc:unverified]

## Execution rule

The qualified run must rebuild both hashes from the merged revision, repeat
both self-tests, execute three producer copies and two independent verifier
copies in separate jobs, require byte identity, and preserve internal SHA-256
manifests. No AWS identity, timing conclusion, scalar label, or curve target is
part of this screen.
