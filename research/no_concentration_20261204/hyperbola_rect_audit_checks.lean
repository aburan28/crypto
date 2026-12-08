-- Axiom audit for HyperbolaRect.lean (imports Mathlib only).
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && ELAN_HOME="$HOME/.elan" LEAN_PATH="$LEANP" "$LEAN_BIN" -R D HyperbolaRect.lean
--   cat HyperbolaRect.lean hyperbola_rect_audit_checks.lean > D/HyperbolaRect_audit.lean
--   ELAN_HOME="$HOME/.elan" LEAN_PATH="$LEANP" "$LEAN_BIN" -R D HyperbolaRect_audit.lean
#print axioms HyperbolaRect.divisor_pairs_card_le
#print axioms HyperbolaRect.hyperbola_rect
#print axioms HyperbolaRect.toy_divisors
#print axioms HyperbolaRect.toy_divisor_pairs
#print axioms HyperbolaRect.toy_one_by_three
#print axioms HyperbolaRect.toy_two_by_one
#print axioms HyperbolaRect.toy_zero_degenerate
