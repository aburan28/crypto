-- Axiom audit for BitSplit.lean (imports Mathlib only):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D BitSplit.lean
--   cat D/BitSplit.lean D/bit_split_audit_checks.lean > D/BitSplit_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/BitSplit_audit.lean
#print axioms BitSplit.glue_apply_mem
#print axioms BitSplit.glue_apply_notmem
#print axioms BitSplit.completes_card_eq_pairFibre
#print axioms BitSplit.toy_two_bits
