-- Axiom audit for APInterval.lean (imports Mathlib only).
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && ELAN_HOME="$HOME/.elan" LEAN_PATH="$LEANP" "$LEAN_BIN" -R D APInterval.lean
--   cat APInterval.lean ap_interval_audit_checks.lean > D/APInterval_audit.lean
--   ELAN_HOME="$HOME/.elan" LEAN_PATH="$LEANP" "$LEAN_BIN" -R D APInterval_audit.lean
#print axioms APInterval.hits_card_le
#print axioms APInterval.reflect_val
#print axioms APInterval.hits_reflect
#print axioms APInterval.hits_card_le_rev
#print axioms APInterval.hits_card_le_real
#print axioms APInterval.hits_card_le_real_rev
#print axioms APInterval.hits_card_le_min
#print axioms APInterval.toy_count
#print axioms APInterval.toy_bound
#print axioms APInterval.toy_rev
#print axioms APInterval.toy_rev_direct
