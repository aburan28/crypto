-- Axiom audit for D4High.lean (imports Mathlib only):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D4High.lean
--   cat D/D4High.lean D/d4_high_audit_checks.lean > D/D4High_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D4High_audit.lean
#print axioms D4High.quad_strictMono
#print axioms D4High.d4_interval_fibre
#print axioms D4High.d4_interval_fibre_pow
#print axioms D4High.toy_count
#print axioms D4High.toy_bound
