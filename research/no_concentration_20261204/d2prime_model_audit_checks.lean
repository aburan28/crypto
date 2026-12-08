-- Axiom audit for D2PrimeModel.lean (D2Prime.olean and D2Model.olean first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/D2Prime.olean D2Prime.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/D2Model.olean D2Model.lean
--   cat D/D2PrimeModel.lean D/d2prime_model_audit_checks.lean > D/D2PrimeModel_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D2PrimeModel_audit.lean
#print axioms D2PrimeModel.d2prime_model_le
#print axioms D2PrimeModel.toy_fibre
#print axioms D2PrimeModel.toy_bound
