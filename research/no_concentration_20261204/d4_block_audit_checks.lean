-- Axiom audit for D4Block.lean (imports Mathlib only):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D4Block.lean
--   cat D/D4Block.lean D/d4_block_audit_checks.lean > D/D4Block_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D4Block_audit.lean
#print axioms D4Block.block_val
#print axioms D4Block.block_fibre
#print axioms D4Block.block_excess
#print axioms D4Block.toy_fibre
#print axioms D4Block.toy_excess
