/- Axiom audit for NoGo.lean.

   Reproduction:
     cat NoGo.lean nogo_audit_checks.lean > /tmp/nogo_audit.lean
     cd /Volumes/SSD990-2/companion-repos/crypto-lean
     lake env lean /tmp/nogo_audit.lean

   Every line must list only [propext, Classical.choice, Quot.sound] (or a
   subset), and no line may mention sorryAx. -/

#print axioms NoGo.ic_split
#print axioms NoGo.window
#print axioms NoGo.min_le_half
#print axioms NoGo.fooling_witness
#print axioms NoGo.support_witness
#print axioms NoGo.support_combine
#print axioms NoGo.rectangle_core
#print axioms NoGo.rank_cap
#print axioms NoGo.door2_shift
#print axioms NoGo.advice_amgm
#print axioms NoGo.advice_bound
#print axioms NoGo.no_small_quotient
#print axioms NoGo.torsion3_trivial
#print axioms NoGo.injective_of_ker_pow_three
#print axioms NoGo.descent_no_digit
#print axioms NoGo.descent_no_digit_zmod
#print axioms NoGo.not_mem_kernel_of_prime_order
