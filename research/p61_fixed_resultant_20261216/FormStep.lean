import Bidegree
import Triangle

noncomputable section
namespace FixedResultant
open Polynomial

variable {R S : Type} [CommRing R] [CommRing S]

/-- Introduce the next output as an indeterminate and eliminate the
previous output with its declared degree, including infinite roots. -/
def step (a b x : R) (f : R[X]) (d : ℕ) : R[X] :=
  resultant (f.map C) (tri (C a) (C b) (C x) X) d 2

theorem stepMap (φ : R →+* S) (a b x : R) (f : R[X]) (d : ℕ) :
    (step a b x f d).map φ = step (φ a) (φ b) (φ x) (f.map φ) d := by
  unfold step
  change mapRingHom φ _ = _
  rw [← resultant_map_map, triMap, Polynomial.map_map, Polynomial.map_map]
  have eq : (mapRingHom φ).comp C = C.comp φ := RingHom.ext fun z => map_C φ
  rw [eq]
  have cc (z : R) : mapRingHom φ (C z) = C (φ z) := map_C φ
  have xx : mapRingHom φ X = X := map_X φ
  rw [cc, cc, cc, xx]

theorem stepDegree (a b x : R) (f : R[X]) (d : ℕ) :
    (step a b x f d).natDegree ≤ 2*d := by
  have le := resultantWidth (f.map C) (tri (C a) (C b) (C x) X) d 2 0 2
    (fun i => by simp)
    (triWidth _ _ _ _ (by simp) (by simp) (by rw [natDegree_C]; decide)
      natDegree_X_le (Or.inl (le_of_eq (natDegree_C _))))
  simpa [step, Nat.mul_comm] using le

variable (a b t : R)

theorem triBox (i : ℕ) :
    Box ((tri (C (C a)) (C (C b)) (C (C t * X)) X).coeff i) 2 2 := by
  constructor
  · exact triWidth _ _ _ _ (by simp) (by simp) (by rw [natDegree_C]; decide)
      natDegree_X_le (Or.inl (le_of_eq (natDegree_C _))) i
  · rw [← flipWidth, ← coeff_map, triMap]
    have cc (r : R) : flipXY (C (C r)) = C (C r) := Bivariate.swap_C_C r
    have cx : flipXY (C (X : R[X])) = X := Bivariate.swap_X
    have xx : flipXY (X : Polynomial R[X]) = C X := Bivariate.swap_Y
    rw [_root_.map_mul C, _root_.map_mul flipXY, cc, cc, cc, cx, xx]
    exact triWidth _ _ _ _ (by simp) (by simp)
      (natDegree_mul_le.trans (by rw [natDegree_C, zero_add]; exact natDegree_X_le))
      (by simp) (Or.inr (by simp)) i

theorem stepBox (f : Polynomial R[X]) (d w : ℕ) (hf : Box f d w) :
    Box (step (C a) (C b) (C t * X) f d) (2*d) (2*w + 2*d) := by
  have bound := boxResultant _ _ d 2 0 w 2 2 (boxLift f d w hf) (triBox a b t)
  rw [mul_zero, add_zero, Nat.mul_comm d 2, Nat.add_comm (2*d)] at bound
  exact bound

end FixedResultant
#print axioms FixedResultant.stepMap
#print axioms FixedResultant.stepDegree
#print axioms FixedResultant.triBox
#print axioms FixedResultant.stepBox
