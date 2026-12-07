-- Axiom audit for RowCounts.lean (imports Mathlib only):
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D RowCounts.lean
--   cat D/RowCounts.lean D/row_counts_audit_checks.lean > D/RowCounts_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/RowCounts_audit.lean
#print axioms RowCounts.sel_testBit
#print axioms RowCounts.fiber_card_le
#print axioms RowCounts.exceptional_rows_le
#print axioms RowCounts.exceptional_times_le
#print axioms RowCounts.exceptional_rows_le_x
#print axioms RowCounts.exceptional_rows_le_y
#print axioms RowCounts.not_both_fixed
#print axioms RowCounts.toy_x_zero
#print axioms RowCounts.toy_fiber
#print axioms RowCounts.toy_product
