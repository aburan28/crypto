-- Axiom audit for MpSplit.lean, checked like MpNets.lean's importers. With the
-- dependencies' oleans compiled in a directory D (MpNets.olean after
-- Door4Except.olean):
--   lake env lean -R D -o D/MpNets.olean D/MpNets.lean
--   cat MpSplit.lean mp_split_audit_checks.lean > D/MpSplit_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/MpSplit_audit.lean
-- The output is recorded in mp_split_audit.log.
#print axioms MpSplit.ofBits_indicator
#print axioms MpSplit.ofBits_false
#print axioms MpSplit.eq_zero_of_testBit_false
#print axioms MpSplit.not_dvd_two_pow
#print axioms MpSplit.ptX_isMp
#print axioms MpSplit.ptY_isMp
#print axioms MpSplit.ptX_z
#print axioms MpSplit.ptY_z
#print axioms MpSplit.inputs_not_split
#print axioms MpSplit.y_bits_not_in_B
#print axioms MpSplit.toy_not_separated
#print axioms MpSplit.sat_copyNs
#print axioms MpSplit.copyGates_zero
#print axioms MpSplit.copyGates_one
#print axioms MpSplit.copyProjects
#print axioms MpSplit.copyDetermined
#print axioms MpSplit.copySeparated
#print axioms MpSplit.network_splits
