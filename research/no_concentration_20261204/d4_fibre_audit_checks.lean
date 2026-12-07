-- Axiom audit for D4Fibre.lean (imports Mathlib only):
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D4Fibre.lean
--   cat D/D4Fibre.lean D/d4_fibre_audit_checks.lean > D/D4Fibre_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D4Fibre_audit.lean
#print axioms D4Fibre.phi_lift
#print axioms D4Fibre.phi_move_ne
#print axioms D4Fibre.Q_succ
#print axioms D4Fibre.Q_count
#print axioms D4Fibre.d4_collapse
#print axioms D4Fibre.d4_z
#print axioms D4Fibre.d4_fibre
#print axioms D4Fibre.d4_count
#print axioms D4Fibre.toy_Q4_zero
#print axioms D4Fibre.toy_Q4_one
#print axioms D4Fibre.toy_Q4_two
#print axioms D4Fibre.toy_p63
#print axioms D4Fibre.toy_p127
