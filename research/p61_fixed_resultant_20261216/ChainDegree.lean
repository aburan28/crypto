import FormStep

noncomputable section
namespace FixedResultant
open Polynomial

variable {R S : Type} [CommRing R] [CommRing S]

/-- Start at z and adjoin the remaining inputs from right to left.
The length supplies the declared degree, independent of any specialization. -/
def chain (a b z : R) : List R → R[X]
  | [] => X - C z
  | x :: xs => step a b x (chain a b z xs) (2^xs.length)

theorem chainMap (φ : R →+* S) (a b z : R) (xs : List R) :
    (chain a b z xs).map φ = chain (φ a) (φ b) (φ z) (xs.map φ) := by
  induction xs with
  | nil => simp [chain]
  | cons x xs ih => rw [chain, stepMap, ih, List.map_cons, chain, List.length_map]

theorem chainDegree (a b z : R) (xs : List R) :
    (chain a b z xs).natDegree ≤ 2^xs.length := by
  cases xs with
  | nil => simpa [chain] using natDegree_X_sub_C_le z
  | cons x xs =>
    rw [chain, List.length_cons, pow_succ']
    apply stepDegree

def labelForm (a b z : R) (ts : List R) : Polynomial R[X] :=
  chain (C a) (C b) (C z * X) (ts.map (fun t => C t * X))

theorem labelBox (a b z : R) (ts : List R) :
    Box (labelForm a b z ts) (2^ts.length) ((ts.length+1)*2^ts.length) := by
  induction ts with
  | nil =>
    simp only [labelForm, List.map_nil, chain, List.length_nil, pow_zero, zero_add, one_mul]
    refine ⟨natDegree_X_sub_C_le _, ?_⟩
    intro i
    rw [coeff_sub, coeff_X, coeff_C]
    refine (natDegree_sub_le _ _).trans ?_
    apply max_le
    · split <;> simp
    · split
      · exact natDegree_mul_le.trans (by rw [natDegree_C, zero_add]; exact natDegree_X_le)
      · simp
  | cons t ts ih =>
    have h := stepBox a b t _ _ _ ih
    rw [List.length_cons, pow_succ',
      show (ts.length + 1 + 1) * (2 * 2^ts.length) =
        2 * ((ts.length + 1) * 2^ts.length) + 2 * 2^ts.length by ring]
    simpa only [labelForm, List.map_cons, chain, List.length_map] using h

end FixedResultant
#print axioms FixedResultant.chainMap
#print axioms FixedResultant.chainDegree
#print axioms FixedResultant.labelBox
