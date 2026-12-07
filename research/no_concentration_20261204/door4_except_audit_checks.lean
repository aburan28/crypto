-- Axiom audit for Door4Except.lean, checked like MpModel.lean's importers.
-- With the dependencies' oleans compiled in a directory D
-- (RectangleExcept.olean and MpModel.olean after the oleans of sections 11-15):
--   lake env lean -R D -o D/RectangleExcept.olean D/RectangleExcept.lean
--   lake env lean -R D -o D/MpModel.olean D/MpModel.lean
--   cat Door4Except.lean door4_except_audit_checks.lean > D/Door4Except_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/Door4Except_audit.lean
-- The output is recorded in door4_except_audit.log.
#print axioms Door4Except.lt_two_pow_loss
#print axioms Door4Except.one_le_factor
#print axioms Door4Except.mul_two_pow_le_two_pow_add_loss
#print axioms Door4Except.door1_closed_with_loss
#print axioms Door4Except.tw_lower_of_factor
#print axioms Door4Except.toy_loss
#print axioms Door4Except.toy_heps
#print axioms Door4Except.toy_tw_lower_of_factor
#print axioms Door4Except.toy_door1_closed_with_loss
#print axioms Door4Except.rectangle_bound_of_three_kinds
#print axioms Door4Except.door1_closed_of_fibres_with_exceptions
#print axioms Door4Except.toyBlocks_iff
#print axioms Door4Except.card_points_toyBlocks
#print axioms Door4Except.card_le_of_block
#print axioms Door4Except.card_completes_toyBlocks
#print axioms Door4Except.card_completesLeft_toyBlocks
#print axioms Door4Except.toy_rect
#print axioms Door4Except.toy_hexc
#print axioms Door4Except.toy_hdisp
#print axioms Door4Except.toy_mono
#print axioms Door4Except.toy_cover
#print axioms Door4Except.toy_abstract
#print axioms Door4Except.door1_closed_of_classes_with_factor
#print axioms Door4Except.door1_closed_of_split_with_exceptions
#print axioms Door4Except.door1_closed_of_tree_decomposition_with_exceptions
#print axioms Door4Except.door1_closed_of_mp_with_exceptions
