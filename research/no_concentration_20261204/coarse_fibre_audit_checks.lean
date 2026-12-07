-- Axiom audit for CoarseFibre.lean. The file imports Mathlib only, so with any Lean + Mathlib
-- checkout L:
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd <this directory> && cat CoarseFibre.lean coarse_fibre_audit_checks.lean > CoarseFibre_audit.lean
--   LEAN_PATH="$LEANP" "$LEAN_BIN" CoarseFibre_audit.lean > coarse_fibre_audit.log 2>&1
-- (Lean v4.28.0, Mathlib fadcf92bfcfe at the time of writing.)
#print axioms CoarseFibre.isUnit_of_odd
#print axioms CoarseFibre.pattern_iff_quotient
#print axioms CoarseFibre.pattern_iff_strip
#print axioms CoarseFibre.fibre_eq_strip_count
#print axioms CoarseFibre.toy_pointwise
#print axioms CoarseFibre.toy_fibre
#print axioms CoarseFibre.toy_strip_count
