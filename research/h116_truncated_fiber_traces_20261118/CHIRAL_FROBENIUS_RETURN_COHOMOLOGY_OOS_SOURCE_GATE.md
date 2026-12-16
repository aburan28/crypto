# H116 rational-subgroup return-cohomology OOS source gate

Protocol: `H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007`

Status: source-qualified before the producer's `run` entry point or the
verifier's result entry point was invoked. [pcc:unverified]

## Frozen source hashes

```text
ab91a91216ce875bf591c6bf8ce1b2b34f94017a105195789224fa208a3d0168  h116_return_cohomology_oos.rs
8c74be6233cb4a33a7ccfda5ac64fb14fa45ff2924ad79baa78c35cb0eec1ba2  h116_return_cohomology_oos_verify.rs
bb30bf0a8b2f779944a59ae8e3d35691a40dde176b41c263da9e4ccdad7ed985  lean/H116ReturnPhase.lean
5feb01b55d3bcfc94b37bc106310b2dcb5ed069fb72973f29899e65cebd3086b  CHIRAL_FROBENIUS_RETURN_COHOMOLOGY_OOS_PROTOCOL.md
29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99  COHORT_V2.json
bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d  FORMAL_SCALAR_OOS_RESULT.json
```

## Pre-run qualification receipt

The two native programs were formatted and compiled with the pinned
`rustc 1.100.0`, edition 2021, `-D warnings -C opt-level=2`. Only the self-test
entry points were executed:

```text
h116 return-cohomology OOS selftest: pass points=9 closure_checks=81
h116 return-cohomology verifier selftest: pass
```

The focused Lean build reused the already hydrated Mathlib cache at exact
revision `d13f23b723b8a846827a245b89c10fc7d3f11612` and completed:

```text
Build completed successfully (1290 jobs).
H116ReturnPhase.certifiedDivisionPoint:
  [propext]
H116ReturnPhase.rationalSubgroup_returnCocycle_isCoboundary:
  [propext, Classical.choice, Quot.sound]
```

The source contains no `sorry`, `native_decide` or custom `axiom` declaration.
The producer self-test checks SHA-256, elliptic point closure/inverses, scalar
inversion and the class-23/27 affine fixtures. The separately structured
verifier self-test checks its independent SHA-256 and repeated-addition base
case. Neither self-test reads the frozen candidate curves or control panel.

## Launch contract

After this file, both Rust sources and the Lean theorem are committed and
pushed, compile the exact tracked bytes and invoke:

```text
h116_return_cohomology_oos run \
  COHORT_V2.json FORMAL_SCALAR_OOS_RESULT.json \
  CHIRAL_FROBENIUS_RETURN_COHOMOLOGY_OOS_RESULT.json

h116_return_cohomology_oos_verify \
  CHIRAL_FROBENIUS_RETURN_COHOMOLOGY_OOS_RESULT.json
```

Run the producer twice to different files and require byte identity. Run the
verifier twice. Preserve stdout/stderr and exit status for the three frozen
mutations in the protocol. No result file may be substituted after a failed
control. [pcc:unverified]

## Boundary

This gate freezes implementation and launch identity; it predicts no measured
outcome. It supplies no `PCC-*` claim or ECDLP solver claim.
[pcc:unverified]
