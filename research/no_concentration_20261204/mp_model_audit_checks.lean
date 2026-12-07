-- Axiom audit for MpModel.lean: checked like Door4Classes.lean (Bridge0, BagSeparator,
-- Door4Chain, RectangleFibre, BridgeSep and Door4FromFibres compiled to olean in a directory D,
-- then Door4Network, then Door4Classes):
--   lake env lean -R D -o D/Door4Classes.olean D/Door4Classes.lean
--   cat MpModel.lean mp_model_audit_checks.lean > D/MpModel_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/MpModel_audit.lean
-- The output is recorded in mp_model_audit.log.
#print axioms MpModel.card_inst
#print axioms MpModel.xpart_mk
#print axioms MpModel.ypart_mk
#print axioms MpModel.mk_isMp
#print axioms MpModel.isMp_eq
#print axioms MpModel.card_mp
#print axioms MpModel.check_b3_mp
#print axioms MpModel.sat_mpConstraint
#print axioms MpModel.card_sat_of_model
#print axioms MpModel.door1_closed_of_mp
