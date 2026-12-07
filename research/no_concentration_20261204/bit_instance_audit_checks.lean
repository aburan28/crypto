-- Axiom audit for BitInstance.lean (BitSplit, Door4Chain, RectangleFibre oleans first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/BitSplit.olean BitSplit.lean
--   cat D/BitInstance.lean D/bit_instance_audit_checks.lean > D/BitInstance_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/BitInstance_audit.lean
#print axioms BitInstance.vecXor_cancel_right
#print axioms BitInstance.vecXor_cancel_left
#print axioms BitInstance.inM_iff_rel
#print axioms BitInstance.completes_bitProduct_eq_pairFibre
#print axioms BitInstance.completes_bitProduct_le_pairFibre
#print axioms BitInstance.toy_two_bits
