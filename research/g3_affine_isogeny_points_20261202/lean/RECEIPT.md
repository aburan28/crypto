# Proof-gate receipt: `TwoPointReduction`

Produced 2026-12-02 in one cloud session. Standing `[pcc:unverified]`: no pcc
claim binds this receipt and nobody has replayed it independently.

## Pins

| item | value |
|:--|:--|
| toolchain (`lean-toolchain`) | `leanprover/lean4:v4.34.1` (sha256 `d5edba4e…a7b`) |
| Mathlib | `d13f23b723b8a846827a245b89c10fc7d3f11612` |
| `lake-manifest.json` | sha256 `82577dd5a3167325826552a3d59d7c36641708a321464e2d1810ee757dc7d146` |
| `TwoPointReduction.lean` | sha256 `08ff6cae6f42206c710b52d6f55bb52f49565852aa036ea7ae8bbbdbc2bb4d9a` |

## Gate

```
tools/lean/proof-gate.sh --out <dir> research/g3_affine_isogeny_points_20261202/lean
PASS                      7 thm   0 trusted  research/g3_affine_isogeny_points_20261202/lean
```

`receipt/status` is `PASS`; `receipt/audit.log` is the gate's axiom audit:

```
ok    TwoPointReduction.card_map_of_coprime  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.card_map_two_odd  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.coprime_two_annihilator  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.dlog_transfer_iff  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.dlog_transfer_iff_two_odd  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.eq_zero_of_coprime_nsmul  [propext, Classical.choice, Quot.sound]
ok    TwoPointReduction.injOn_of_coprime  [propext, Classical.choice, Quot.sound]
audited 7 theorems in [TwoPointReduction]; 0 failing, 0 trusted (native_decide)
```

The one warning in `audit.log` (`String.mk` deprecated) comes from the lab's
`tools/lean/AuditAxioms.lean`, not from this module. The module itself
compiled with no errors and no warnings.

## `#print axioms` (separate run, same pins)

Each of the seven theorems depends on axioms `[propext, Classical.choice,
Quot.sound]` only. There is no `sorryAx`, no `native_decide` and no user axiom.

## Reproduce

From the repository root (the gate runs `lake exe cache get` and `lake build`
itself):

```
tools/lean/proof-gate.sh research/g3_affine_isogeny_points_20261202/lean
```
