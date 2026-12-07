-- Axiom audit for MpNets.lean, checked like Door4Except.lean's importers.
-- With the dependencies' oleans compiled in a directory D (Door4Except.olean
-- after MpModel.olean and RectangleExcept.olean):
--   lake env lean -R D -o D/Door4Except.olean D/Door4Except.lean
--   cat MpNets.lean mp_nets_audit_checks.lean > D/MpNets_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/MpNets_audit.lean
-- The output is recorded in mp_nets_audit.log.
#print axioms MpNets.combine_sat
#print axioms MpNets.combine_eqOn_A
#print axioms MpNets.combine_eqOn_B
#print axioms MpNets.combine_eqOn_S
#print axioms MpNets.Ext_apply
#print axioms MpNets.mem_AsideF
#print axioms MpNets.mem_BsideF
#print axioms MpNets.pair_eq_of_combine_eq
#print axioms MpNets.sol_sat
#print axioms MpNets.xpart_sol
#print axioms MpNets.ypart_sol
#print axioms MpNets.sol_eq
#print axioms MpNets.card_sat_of_net
#print axioms MpNets.door1_closed_of_mp_net
#print axioms MpNets.card_rect_eq
#print axioms MpNets.sat_toyNs
#print axioms MpNets.toy_arith
#print axioms MpNets.toyProjects
#print axioms MpNets.toyDetermined
#print axioms MpNets.toy_card
#print axioms MpNets.ToyFacts.toy_hab
#print axioms MpNets.ToyFacts.toy_has
#print axioms MpNets.ToyFacts.toy_hbs
#print axioms MpNets.ToyFacts.toy_hcover
#print axioms MpNets.toySeparated
#print axioms MpNets.sat_toySol
#print axioms MpNets.toy_sol_eq
#print axioms MpNets.toy_ext_S0
#print axioms MpNets.toy_rect
