-- Axiom audit for SmallProd.lean (imports Mathlib only):
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D SmallProd.lean
--   cat D/SmallProd.lean D/small_prod_audit_checks.lean > D/SmallProd_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/SmallProd_audit.lean
#print axioms SmallProd.card_smallPairs
#print axioms SmallProd.divSum_lower
#print axioms SmallProd.fibre_lower
#print axioms SmallProd.excess_lower
#print axioms SmallProd.fibre_four
