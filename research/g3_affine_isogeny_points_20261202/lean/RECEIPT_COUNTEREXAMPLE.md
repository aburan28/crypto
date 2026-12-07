# Proof-gate receipt: `Counterexample` (the full project, 12 theorems)

`RECEIPT.md`, `PROOF_MAP.md` and `RECEIPT_COMPOSITION.md` are unchanged. Standing `[pcc:unverified]`.

`Counterexample.lean` shows the coprimality hypothesis of the two-point reduction cannot be dropped.
The zero map on `ZMod 2` has a kernel killed by 2 (`zero_map_kernel_torsion`), is not injective on the
even-order subgroup `⊤` (`zero_map_not_injOn`), and the discrete-log transfer fails
(`dlog_transfer_fails_even`). Group-level only.

`tools/lean/proof-gate.sh research/g3_affine_isogeny_points_20261202/lean`: PASS, 12 theorems, 0 trusted,
standard axioms only (`receipt-counterexample/`). An earlier run reported 9 theorems because the new file
was still untracked and the gate audits tracked sources; this run is on the committed tree.
