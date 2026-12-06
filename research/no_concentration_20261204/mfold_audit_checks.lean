-- Axiom audit for MFold.lean (APInterval.olean compiled first):
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/APInterval.olean APInterval.lean
--   cat D/MFold.lean D/mfold_audit_checks.lean > D/MFold_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/MFold_audit.lean
#print axioms MFold.sub_val
#print axioms MFold.class_card_le
#print axioms MFold.hits_card_le_mfold
#print axioms MFold.hits_card_le_mfold_min
#print axioms MFold.toy_mechanism
#print axioms MFold.toy_mechanism_class0
#print axioms MFold.toy_mechanism_class1
#print axioms MFold.toy_mechanism_class2
#print axioms MFold.toy_mechanism_ap
#print axioms MFold.toy_mechanism_mfold
#print axioms MFold.toy_gain
#print axioms MFold.toy_gain_ap
#print axioms MFold.toy_gain_min
#print axioms MFold.toy_gain_min_value
