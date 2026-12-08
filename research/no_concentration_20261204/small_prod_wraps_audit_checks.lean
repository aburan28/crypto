-- Axiom audit for SmallProdWraps.lean (SmallProd + SmallProdUpper oleans first):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/SmallProd.olean SmallProd.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/SmallProdUpper.olean SmallProdUpper.lean
--   cat D/SmallProdWraps.lean D/small_prod_wraps_audit_checks.lean > D/SmallProdWraps_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/SmallProdWraps_audit.lean
#print axioms SmallProdWraps.row_interval_le
#print axioms SmallProdWraps.sum_div_gen
#print axioms SmallProdWraps.stripXZ_card_real_le
#print axioms SmallProdWraps.fibreXZ_subset_wraps
#print axioms SmallProdWraps.fibreXZ_card_wraps
#print axioms SmallProdWraps.fibreXZ_upper
#print axioms SmallProdWraps.toy_wraps_211
#print axioms SmallProdWraps.toy_wraps_113
