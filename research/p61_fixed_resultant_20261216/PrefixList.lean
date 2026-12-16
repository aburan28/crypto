import IntervalOrder

noncomputable section
namespace FixedResultant
open Polynomial

variable {F : Type} [Field F]

/-- Outer coefficients, constant first, retaining zero entries up to degree `d`. -/
def entries (f : Polynomial F[X]) (d : ℕ) : List F[X] :=
  (List.range (d+1)).map f.coeff

theorem shiftEntries (f : Polynomial F[X]) (d : ℕ) (deg : f.natDegree ≤ d) (t : F) :
    LastCoordinate.shift t (entries f d) = f.comp (C (C t * X) + X) := by
  let z : Polynomial F[X] := C (C t * X) + X
  induction d generalizing f with
  | zero =>
    have h := congrArg (fun q : Polynomial F[X] => q.comp z)
      (eq_C_of_natDegree_eq_zero (Nat.eq_zero_of_le_zero deg))
    simpa [entries, LastCoordinate.shift, z] using h.symm
  | succ d ih =>
    have step : entries f (d + 1) = f.coeff 0 :: entries f.divX d := by
      rw [entries, List.range_succ_eq_map, List.map_cons, List.map_map, entries]
      have tail : f.coeff ∘ Nat.succ = f.divX.coeff := funext fun _ => coeff_divX.symm
      rw [tail]
    have lower : f.divX.natDegree ≤ d := by
      rw [natDegree_divX_eq_natDegree_tsub_one]
      omega
    rw [step, LastCoordinate.shift, ih _ lower, add_comm]
    have h := congrArg (fun q : Polynomial F[X] => q.comp z) (X_mul_divX_add f)
    simpa only [add_comp, mul_comp, X_comp, C_comp, z] using h

/-- Package a bounded nonzero polynomial for the shifted prefix calculation. -/
theorem asForm (f : Polynomial F[X]) (d b : ℕ) (deg : f.natDegree ≤ d)
    (width : ∀ i, (f.coeff i).natDegree ≤ b) (nz : f ≠ 0) :
    ∃ p : LastCoordinate.Form F d b, ∀ t : F,
      LastCoordinate.shift t p.entries = f.comp (C (C t * X) + X) := by
  refine ⟨⟨entries f d, by simp [entries], ?_, ?_⟩, shiftEntries f d deg⟩
  · intro q hq
    obtain ⟨i, _, rfl⟩ := List.mem_map.mp hq
    exact width i
  · exact ⟨f.coeff f.natDegree, List.mem_map.mpr ⟨f.natDegree,
      List.mem_range.mpr (Nat.lt_succ_of_le deg), rfl⟩, leadingCoeff_ne_zero.mpr nz⟩

end FixedResultant

#print axioms FixedResultant.shiftEntries
#print axioms FixedResultant.asForm
