-- Axiom audit for Door4TwoExcess.lean (imports Door4Chain, RectangleFibre,
-- RectangleOneSided compiled to olean first):
--   cd L && LEAN_BIN="$(lake env which lean)" && LEANP="$(lake env printenv LEAN_PATH)"
--   cd D && LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D -o D/X.olean X.lean   (dependencies)
--   cat D/Door4TwoExcess.lean D/door4_two_excess_audit_checks.lean > D/Door4TwoExcess_audit.lean
--   LEAN_PATH="D:$LEANP" "$LEAN_BIN" -R D D/Door4TwoExcess_audit.lean
#print axioms Door4TwoExcess.rectangle_bound_two
#print axioms Door4TwoExcess.rectangle_bound_two_excess
#print axioms Door4TwoExcess.one_sided_two_excess
#print axioms Door4TwoExcess.row_exceptions_two_excess
#print axioms Door4TwoExcess.cover_lower_excess
#print axioms Door4TwoExcess.tw_lower_excess
#print axioms Door4TwoExcess.door1_closed_of_excess
#print axioms Door4TwoExcess.door1_closed_of_two_excess_fibres
#print axioms Door4TwoExcess.toy_split_price
#print axioms Door4TwoExcess.toy_price_necessary
#print axioms Door4TwoExcess.toy_chain_closes
#print axioms Door4TwoExcess.toy_two_factors
