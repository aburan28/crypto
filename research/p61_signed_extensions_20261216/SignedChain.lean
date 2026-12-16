import DoubleProduct

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant InvariantForm

variable {K G : Type} [Field K] [AddCommGroup G]

/-- One fixed sign and a freely chosen sign at every remaining position. -/
def anchored (P : Slot → Bool → G) (xs : List Slot) (r : Slot → Bool) : G :=
  P (.inl 0) true + ∑ j ∈ xs.toFinset, P j (r j)

private theorem anchoredCons (P : Slot → Bool → G) (x : Slot) (xs : List Slot)
    (absent : x ∉ xs) (r : Slot → Bool) (s : Bool) :
    anchored P (x :: xs) (Function.update r x s) = anchored P xs r + P x s := by
  have prior : (∑ j ∈ xs.toFinset, P j (Function.update r x s j)) =
      ∑ j ∈ xs.toFinset, P j (r j) := by
    apply Finset.sum_congr rfl
    intro j hj
    have diff : j ≠ x := by
      intro eq
      subst j
      exact absent (List.mem_toFinset.mp hj)
    rw [Function.update_of_ne diff]
  rw [anchored, anchored, List.toFinset_cons, Finset.sum_insert (by simpa using absent),
    Function.update_self, prior]
  ac_rfl

/-- Double the enumeration even if several indices have the same image in G.
No distinctness is required of the abscissae or group elements. -/
theorem signedChain (a b : K) (y : Slot → K) (P : Slot → Bool → G)
    (p : G → Option K) (start : p (P (.inl 0) true) = some (y (.inl 0)))
    (extend : ∀ j Q, ∃ c : K, stepFactor a b (y j) (p Q) =
      C c * (factor (p (Q + P j true)) * factor (p (Q + P j false))))
    (xs : List Slot) (distinct : xs.Nodup) (fresh : Sum.inl 0 ∉ xs) (d : ℕ)
    (size : d = 2^xs.length) :
    ∃ r : Fin d → Slot → Bool,
      (∀ i, r i (.inl 0) = true) ∧ (∀ b : Slot → Bool, ∃ i, ∀ j ∈ xs, r i j = b j) ∧
      ∃ c : K, chain a b (y (.inl 0)) (xs.map y) =
        C c * ∏ i, factor (p (anchored P xs (r i))) := by
  induction xs generalizing d with
  | nil =>
    simp only [List.length_nil, pow_zero] at size
    subst d
    refine ⟨fun _ _ => true, fun _ => rfl, fun _ => ⟨0, by simp⟩, 1, ?_⟩
    simp [anchored, start, chain, FixedResultant.factor]
  | cons x xs ih =>
    obtain ⟨absent,nd⟩ := List.nodup_cons.mp distinct
    have no := not_or.mp (mt List.mem_cons.mpr fresh)
    let n := 2^xs.length
    obtain ⟨r,anchor,cover,prod⟩ := ih nd no.2 n rfl
    rw [List.length_cons, pow_succ'] at size
    subst d
    let rep (i : Fin (2*n)) := Function.update (r (doubleIndex n i).2) x (doubleIndex n i).1
    refine ⟨rep, fun i => ?_, ?_, ?_⟩
    · simp only [rep, Function.update_of_ne no.1, anchor]
    · intro t
      obtain ⟨k,hk⟩ := cover t
      refine ⟨(doubleIndex n).symm (t x,k), ?_⟩
      intro j hj
      simp only [rep, Equiv.apply_symm_apply]
      by_cases eq : j = x
      · rw [eq, Function.update_self]
      · rw [Function.update_of_ne eq]
        exact hk j ((List.mem_cons.mp hj).resolve_left eq)
    · obtain ⟨c,hc⟩ := doubleProduct a b (y x) _ (fun i => p (anchored P xs (r i)))
        (fun s i => p (anchored P xs (r i) + P x s)) prod
        (fun i => extend x (anchored P xs (r i)))
      refine ⟨c, ?_⟩
      rw [List.map_cons, chain, List.length_map, hc]
      apply congrArg (C c * ·)
      exact Finset.prod_congr rfl fun i _ =>
        congrArg (fun z => factor (p z)) (anchoredCons P x xs absent _ _).symm

end SignedExtension
#print axioms SignedExtension.signedChain
