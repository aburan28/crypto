-- Axiom audit for Door4Classes.lean: checked like Door4Network.lean (Bridge0, BagSeparator,
-- Door4Chain, RectangleFibre, BridgeSep and Door4FromFibres compiled to olean in a directory D,
-- then Door4Network):
--   lake env lean -R D -o D/Door4Network.olean D/Door4Network.lean
--   cat Door4Classes.lean door4_classes_audit_checks.lean > D/Door4Classes_audit.lean
--   LEAN_PATH="D:$(lake env printenv LEAN_PATH)" "$(lake env which lean)" -R D D/Door4Classes_audit.lean
-- The output is recorded in door4_classes_audit.log.
#print axioms Door4Classes.hcard_unsatisfiable
#print axioms Door4Classes.sat_free_card
#print axioms Door4Classes.exists_separating_bag_cover
#print axioms Door4Classes.mem_rects
#print axioms Door4Classes.door1_closed_of_classes
#print axioms Door4Classes.door1_closed_of_fibres
#print axioms Door4Classes.door1_closed_of_tree_decomposition
