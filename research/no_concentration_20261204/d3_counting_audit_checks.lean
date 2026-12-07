-- Axiom audit for D3Counting.lean: checked like Door4FromFibres.lean (the imported
-- D3Dispatch.lean compiled to olean first, in a directory D). From the Lean project
-- directory, with D3Dispatch.olean in D:
--   cat D3Counting.lean d3_counting_audit_checks.lean > D/D3Counting_audit.lean
--   LEAN_PATH="$D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/D3Counting_audit.lean
-- The output is recorded in d3_counting_audit.log.
#print axioms D3Counting.filter_not_eq_sdiff
#print axioms D3Counting.card_prescribed
#print axioms D3Counting.prescribed_of_mem
#print axioms D3Counting.prescribed_of_not_mem
#print axioms D3Counting.cubePattern_iff
#print axioms D3Counting.card_cube_pattern
#print axioms D3Counting.card_cube_pattern_of_not_consistent
#print axioms D3Counting.rot_testBit
#print axioms D3Counting.mod_add_add_mod
#print axioms D3Counting.rot_testBit'
#print axioms D3Counting.rot_ne_zero
#print axioms D3Counting.rot_lt_sub_one
#print axioms D3Counting.pos_testBit
#print axioms D3Counting.sub_one_sub_testBit
#print axioms D3Counting.mult_neg_mod
#print axioms D3Counting.neg_testBit
#print axioms D3Counting.d3_cube
#print axioms D3Counting.d3_fibre
#print axioms D3Counting.d3_fibre_empty
#print axioms D3Counting.d3_fibre_of_degenerate
#print axioms D3Counting.ones_ofBits
#print axioms D3Counting.zeros_ofBits
#print axioms D3Counting.eq_ones_of_ofBits
#print axioms D3Counting.eq_zeros_of_ofBits
#print axioms D3Counting.exc_card_le
#print axioms D3Counting.cube_iff
#print axioms D3Counting.pattern_iff_of_not_mem
#print axioms D3Counting.pattern_iff_of_mem
#print axioms D3Counting.card_split_finset
#print axioms D3Counting.split_product
#print axioms D3Counting.split_pattern
#print axioms D3Counting.and_right_congr
#print axioms D3Counting.prod_iff_of_not_mem
#print axioms D3Counting.N_eq
#print axioms D3Counting.d3_count
#print axioms D3Counting.d3_count_of_not_consistent
#print axioms D3Counting.d3_count_of_forall_not_mem
#print axioms D3Counting.d3_count_empty_of_forall_not_mem
#print axioms D3Counting.d3_count_degenerate
#print axioms D3Counting.N_le
#print axioms D3Counting.card_inst
#print axioms D3Counting.N_eq_card
#print axioms D3Counting.check_b3_pos_true
#print axioms D3Counting.check_b3_pos_false
#print axioms D3Counting.check_b3_neg_true
#print axioms D3Counting.check_b3_neg_false
#print axioms D3Counting.check_b3_count
#print axioms D3Counting.check_b3_count_decide
