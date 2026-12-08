-- Axiom audit for ModelLink.lean (Door4Chain.olean and RectangleOneSided.olean first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D ModelLink.lean
--   cat D/ModelLink.lean D/model_link_audit_checks.lean > D/ModelLink_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/ModelLink_audit.lean
#print axioms ModelLink.completes_card_le_inputFibre
#print axioms ModelLink.rectangle_bound_of_input_fibre
#print axioms ModelLink.toy_link
