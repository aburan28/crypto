-- Axiom audit for RectangleExcept.lean: checked like RectangleFibre.lean's importers
-- (RectangleFibre.olean compiled in a directory D):
--   cat RectangleExcept.lean rectangle_except_audit_checks.lean > D/RectangleExcept_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/RectangleExcept_audit.lean
-- The output is recorded in rectangle_except_audit.log.
#print axioms RectangleExcept.sides_subset
#print axioms RectangleExcept.rectangle_bound_of_fibres_with_exceptions
#print axioms RectangleExcept.rectangle_bound_of_fibres_with_row_exceptions
#print axioms RectangleExcept.rectangle_bound_of_fibres_with_exceptions'
#print axioms RectangleExcept.completes_toyRel_zero
#print axioms RectangleExcept.completes_toyRel_ne_zero
#print axioms RectangleExcept.completesLeft_toyRel
#print axioms RectangleExcept.completes_toyRelBoth_zero
#print axioms RectangleExcept.completes_toyRelBoth_ne_zero
#print axioms RectangleExcept.completesLeft_toyRelBoth_zero
#print axioms RectangleExcept.completesLeft_toyRelBoth_ne_zero
#print axioms RectangleExcept.card_completes_toyRel_ne_zero
#print axioms RectangleExcept.card_completes_toyRel
#print axioms RectangleExcept.card_completesLeft_toyRel
#print axioms RectangleExcept.card_completes_toyRelBoth_ne_zero
#print axioms RectangleExcept.card_completes_toyRelBoth
#print axioms RectangleExcept.card_completesLeft_toyRelBoth_ne_zero
#print axioms RectangleExcept.card_completesLeft_toyRelBoth
#print axioms RectangleExcept.toy_row_exceptions
#print axioms RectangleExcept.toy_row_exceptions_tight
#print axioms RectangleExcept.toy_both_exceptions
#print axioms RectangleExcept.toy_column_zero_completes_three
#print axioms RectangleExcept.toy_chain_shape
