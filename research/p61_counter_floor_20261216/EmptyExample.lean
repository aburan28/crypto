import P61Density
import ECDLPv2.L132_Final

namespace CounterFloor
open SignedExtension.P61

private theorem cutoff : sInf {n : ℕ | p ≤ n^7} = 421 := by
  refine IsLeast.csInf_eq ⟨by decide, ?_⟩
  intro n hn
  change p ≤ n^7 at hn
  by_contra! small
  exact (by decide : ¬ p ≤ 420^7) (hn.trans (Nat.pow_le_pow_left (by omega) 7))

/-- Even the first three bits of this prefix would require x ≥ 448. -/
private theorem tooLarge (x : ℕ) (hx : x < 421) (bit : Bool) (rest : List Bool) :
    ¬ [true,true,true] <+:
      ((List.range (Nat.size 421)).reverse.map (fun j => x.testBit j) ++ [bit]) ++ rest := by
  intro pre
  have a := List.prefix_iff_getElem?.mp pre 0 (by decide)
  have b := List.prefix_iff_getElem?.mp pre 1 (by decide)
  have c := List.prefix_iff_getElem?.mp pre 2 (by decide)
  change some (x.testBit 8) = some true at a
  change some (x.testBit 7) = some true at b
  change some (x.testBit 6) = some true at c
  norm_num [Nat.testBit_eq_decide_div_mod_eq] at a b c
  omega

/-- No choice of coefficients or target can rescue this initial block. -/
theorem emptyBlock (a b x y : ℕ) (π : List Bool) (start : [true,true,true] <+: π) :
    ECDLP109.count 7 (p,a,b,x,y,π) = 0 := by
  rw [ECDLP109.count_eq_zero_iff, ECDLP109.strings, dite_eq_left prime, cutoff]
  apply Set.eq_empty_of_forall_notMem
  rintro s ⟨_,P,rfl,pre,valid,_⟩
  dsimp only at pre
  rw [List.ofFn_succ (n := 6), List.flatten_cons] at pre
  exact tooLarge _ (valid 0).2 _ _ (start.trans pre)

/-- A full-length prefix with no completion at the public affine seed. -/
theorem zeroCount :
    ECDLP109.count 7 (p, A.val, B.val, 0, 1304386117764703670, List.replicate 70 true) = 0 :=
  emptyBlock _ _ _ _ _ ⟨List.replicate 67 true, rfl⟩

end CounterFloor
#print axioms CounterFloor.emptyBlock
#print axioms CounterFloor.zeroCount
