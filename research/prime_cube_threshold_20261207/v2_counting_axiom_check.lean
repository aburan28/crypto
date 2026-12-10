import ECDLPv2.L109_CountChallenge
import ECDLPv2.L132_Final

example : ∀ m : ℕ, type_of% (ECDLP109.countingRate m) := ECDLP.L132.countingRate_all
#print axioms ECDLP.L132.countingRate_all
