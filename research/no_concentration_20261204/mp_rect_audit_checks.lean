-- Axiom audit for MpRect.lean, checked like MpSplit.lean's importers. With the
-- dependencies' oleans compiled in a directory D (MpSplit.olean after
-- MpNets.olean):
--   lake env lean -R D -o D/MpSplit.olean D/MpSplit.lean
--   cat MpRect.lean mp_rect_audit_checks.lean > D/MpRect_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/MpRect_audit.lean
-- The output is recorded in mp_rect_audit.log.
#print axioms MpRect.input_pairs_rect
#print axioms MpRect.copy_hab
#print axioms MpRect.copy_has
#print axioms MpRect.copy_hbs
#print axioms MpRect.copy_hcover
#print axioms MpRect.copySol_s
#print axioms MpRect.copySol_g
#print axioms MpRect.copySol_z
#print axioms MpRect.sat_copySol
#print axioms MpRect.copy_sol_eq
#print axioms MpRect.copyExt0
#print axioms MpRect.copy_fibre
