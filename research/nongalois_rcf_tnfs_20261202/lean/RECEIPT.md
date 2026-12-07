# Proof-gate receipt: `SplitPrimeNotInert`

Produced 2026-12-03 in one cloud session. Standing: kernel-checked locally; for its
pcc standing see the claim named in `../README.md`. No independent replay yet.

## Pins

| item | value |
|:--|:--|
| toolchain (`lean-toolchain`) | `leanprover/lean4:v4.34.1` (sha256 `d5edba4e…bea7b`) |
| Mathlib | `d13f23b723b8a846827a245b89c10fc7d3f11612` |
| `lake-manifest.json` | sha256 `2b33977b9c40e11aebeb01d0303618a656644c441f3fd605af9460d00d1d8dab` |
| `SplitPrimeNotInert.lean` | sha256 `dca26ce52e08bc591629e92675d9d14439428095a4e780fde02228f1f6360043` |

## Gate

```
tools/lean/proof-gate.sh --out <dir> research/nongalois_rcf_tnfs_20261202/lean
PASS                      9 thm   0 trusted  research/nongalois_rcf_tnfs_20261202/lean
```

`receipt/status` is `PASS`. `receipt/audit.log` is the gate's axiom audit:

```
ok    SplitPrimeNotInert.bls12381_not_inert  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.bn254_not_inert  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.dvd_two_mul_add_one  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.exists_root_of_mod_three  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.no_rat_root  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.not_isPrime_span  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.not_isPrime_span_of_mod_three  [propext, Classical.choice, Quot.sound]
ok    SplitPrimeNotInert.pBLS12381_mod_three  [propext]
ok    SplitPrimeNotInert.pBN254_mod_three  [propext]
audited 9 theorems in [SplitPrimeNotInert]; 0 failing, 0 trusted (native_decide)
```

The one warning in `audit.log` (`String.mk` deprecated) comes from the lab's
`tools/lean/AuditAxioms.lean`, not from this module. The module compiles with no
errors and no warnings.

## `#print axioms` (separate run, same pins)

The same axiom sets as above: no `sorryAx`, no `native_decide`, no user axiom. The
same scratch run checked that the hypotheses can be satisfied and are not vacuous:
`(2 : ZMod 7)^2 + 2 + 1 = 0` and `¬ ∃ a : ZMod 5, a^2 + a + 1 = 0` (both `decide`).

## Reproduce

From the repository root (the gate runs `lake exe cache get` and `lake build` itself):

```
tools/lean/proof-gate.sh research/nongalois_rcf_tnfs_20261202/lean
```
