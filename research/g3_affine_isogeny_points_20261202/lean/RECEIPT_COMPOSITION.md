# Proof-gate receipt: `Composition` (added after PCC-20261202-e9c501)

`RECEIPT.md` and `PROOF_MAP.md` stay byte-equal because the claim pins them. This
file covers the new module. Standing `[pcc:unverified]`.

- `ker_torsion_comp`: kernel of `φ₁` `m₁`-torsion and of `φ₂` `m₂`-torsion on the image of `φ₁` give a composite kernel that is `m₂ * m₁`-torsion.
- `dlog_transfer_iff_comp`: the discrete-log transfer along a two-step chain, for a subgroup whose element orders are coprime to both exponents.
- Same pins as `RECEIPT.md` (lean v4.34.1, Mathlib d13f23b7). `tools/lean/proof-gate.sh research/g3_affine_isogeny_points_20261202/lean`: PASS, 9 theorems, 0 trusted, standard axioms only (`receipt-composition/`).
- The two pinned statement hashes of the claim still match (checked with `tools/pcc` helpers).
- Fidelity: group-level only; no statement about morphisms of curves or evaluation cost. Both hypotheses on the kernels are assumed, not derived from any isogeny.
