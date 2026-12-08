-- Axiom audit for D2Prime.lean (D2General.olean first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/D2General.olean D2General.lean
--   cat D/D2Prime.lean D/d2prime_audit_checks.lean > D/D2Prime_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D2Prime_audit.lean
#print axioms D2Prime.d2prime_shift
#print axioms D2Prime.d2prime_residue_le
#print axioms D2Prime.toy_fibre
#print axioms D2Prime.toy_bound
