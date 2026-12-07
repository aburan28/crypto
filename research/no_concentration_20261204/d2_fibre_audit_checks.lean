-- Axiom audit for D2Fibre.lean (imports Mathlib only):
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D2Fibre.lean
--   cat D/D2Fibre.lean D/d2_fibre_audit_checks.lean > D/D2Fibre_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D2Fibre_audit.lean
#print axioms D2Fibre.mem_pairs
#print axioms D2Fibre.pow_split
#print axioms D2Fibre.odd_unique
#print axioms D2Fibre.odd_part_le
#print axioms D2Fibre.even_val
#print axioms D2Fibre.even_part_le
#print axioms D2Fibre.even_part_zero
#print axioms D2Fibre.N_decomp
#print axioms D2Fibre.N_le_rec
#print axioms D2Fibre.N_zero_le
#print axioms D2Fibre.N_le
#print axioms D2Fibre.two_mul_N_le
#print axioms D2Fibre.d2_fibre
#print axioms D2Fibre.d2_fibre_le
#print axioms D2Fibre.toy_N1_zero
#print axioms D2Fibre.toy_N1_one
#print axioms D2Fibre.toy_N4_zero
#print axioms D2Fibre.toy_N4_bound
#print axioms D2Fibre.toy_campaign
