-- Axiom audit for RectangleOneSided.lean, checked like RectangleFibre.lean's importers.
-- With RectangleFibre.olean compiled in a directory D:
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && ELAN_HOME="$HOME/.elan" LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D RectangleOneSided.lean
--   cat RectangleOneSided.lean rectangle_one_sided_audit_checks.lean > D/RectangleOneSided_audit.lean
--   ELAN_HOME="$HOME/.elan" LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D RectangleOneSided_audit.lean
#print axioms RectangleOneSided.completes_card_le
#print axioms RectangleOneSided.completesLeft_card_le
#print axioms RectangleOneSided.rectangle_bound_one_sided
#print axioms RectangleOneSided.rectangle_bound_all_rows_one_column
#print axioms RectangleOneSided.rectangle_bound_of_row_exceptions
#print axioms RectangleOneSided.regime_le
#print axioms RectangleOneSided.full_fibre_le_budget
#print axioms RectangleOneSided.toy_card
#print axioms RectangleOneSided.toy_one_sided
#print axioms RectangleOneSided.toy_sharp
#print axioms RectangleOneSided.toy_all_rows_fails
