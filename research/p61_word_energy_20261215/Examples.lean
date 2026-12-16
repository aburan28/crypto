import Pairing

namespace WordEnergy.Checks

abbrev Letter := Bool × Bool

/-- The first bit names a letter, and the second is its sign. -/
def flip (a : Letter) : Letter := (a.1, !a.2)

def cancelling (b : Bool) : Word Letter 2 := fun i => (b, decide (i = 1))

private def exchange (i : Fin 2) : Fin 2 := if i = 0 then 1 else 0

/-- A pairing internal to each word. No permutation can change the first bit. -/
theorem internalPair :
    Function.Involutive flip ∧
    ¬ clean flip (cancelling false) ∧ ¬ clean flip (cancelling true) ∧
    paired flip (cancelling false) (cancelling true) ∧
    ¬ ∃ σ : Equiv.Perm (Fin 2), cancelling true = cancelling false ∘ σ := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold Function.Involutive
    decide +kernel
  · exact fun h => h 0 1 rfl
  · exact fun h => h 0 1 rfl
  · refine ⟨Sum.map exchange exchange, ?_, ?_, ?_⟩
    · unfold Function.Involutive
      decide +kernel
    · decide +kernel
    · decide +kernel
  · rintro ⟨σ, h⟩
    have impossible : true = false := congrArg Prod.fst (congrFun h 0)
    cases impossible

private def row (a b : Bool) : Word Letter 2 :=
  fun i => (if i = 0 then a else b, false)

private def words : Finset (Word Letter 2) :=
  {row false false, row false true, row true false, row true true}

private def ones (w : Word Letter 2) : ℕ :=
  (if (w 0).1 then 1 else 0) + (if (w 1).1 then 1 else 0)

/-- No words means no collisions and no residual pairs. -/
theorem empty :
    (collisions ∅ ones).card = 0 ∧ (residual flip ∅ ones).card = 0 := by
  simp [residual, collisions]

/-- The two constant words contribute one ordered collision each.
The mixed words contribute four, including the two distinct orderings. -/
theorem repeatedLetters :
    words.card = 4 ∧
    (words.filter fun w => ones w = 0).card = 1 ∧
    (words.filter fun w => ones w = 1).card = 2 ∧
    (words.filter fun w => ones w = 2).card = 1 ∧
    (collisions words ones).card = 6 := by
  decide +kernel

/-- Every collision of these four clean words comes from the identity or
the transposition. On either constant word these permutations agree. -/
theorem noResidual :
    (∀ w ∈ words, clean flip w) ∧ (residual flip words ones).card = 0 := by
  have reorders : ∀ z ∈ collisions words ones, z.2 = z.1 ∨ z.2 = z.1 ∘ exchange := by
    decide +kernel
  constructor
  · unfold clean
    decide +kernel
  · apply Finset.card_eq_zero.mpr
    apply Finset.eq_empty_of_forall_notMem
    classical
    rintro ⟨w,v⟩ hz
    obtain ⟨hit, bad⟩ := Finset.mem_filter.mp hz
    apply bad
    have inv : Function.Involutive exchange := by
      unfold Function.Involutive
      decide +kernel
    obtain e | e := reorders (w,v) hit
    · change v = w at e
      rw [e]
      exact permutationPaired flip internalPair.1 w (Equiv.refl _)
    · change v = w ∘ exchange at e
      rw [e]
      exact permutationPaired flip internalPair.1 w ⟨exchange, exchange, inv, inv⟩

end WordEnergy.Checks

#print axioms WordEnergy.Checks.internalPair
#print axioms WordEnergy.Checks.empty
#print axioms WordEnergy.Checks.repeatedLetters
#print axioms WordEnergy.Checks.noResidual
