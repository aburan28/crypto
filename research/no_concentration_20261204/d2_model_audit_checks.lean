-- Axiom audit for D2Model.lean (D2General.olean first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/D2General.olean D2General.lean
--   cat D/D2Model.lean D/d2_model_audit_checks.lean > D/D2Model_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/D2Model_audit.lean
#print axioms D2Model.d2_model_le
#print axioms D2Model.toy_fibre
#print axioms D2Model.toy_bound
