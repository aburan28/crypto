import Width
import SumRoots
import Local

noncomputable section
namespace LastCoordinate
open Polynomial
variable {F E : Type*} [Field F] [DecidableEq F]

/-- Coefficients in the prefix abscissa, constant term first. The shifted
form has outer variable T, where the last coordinate is tX + T. -/
structure Form (F : Type*) [Field F] (d b : ℕ) where
  entries : List F[X]
  size : entries.length ≤ d+1
  degrees : ∀ p ∈ entries, p.natDegree ≤ b
  nz : ∃ p ∈ entries, p ≠ 0

namespace Form
variable {d b : ℕ} (f : Form F d b) (t : F)

def k := (shift t f.entries).natTrailingDegree

def first := (shift t f.entries).coeff (f.k t)

omit [DecidableEq F] in
theorem nonzero : f.first t ≠ 0 :=
  coeff_natTrailingDegree_ne_zero.mpr (shift_ne t f.entries f.nz)

omit [DecidableEq F] in
theorem degree : (f.first t).natDegree ≤ b+d-f.k t :=
  width t f.entries b d (f.k t) f.size f.degrees

/-- Only parameters with events require a splitting. The repeated special
roots are charged against the multiplicity of one nonzero polynomial. -/
theorem bound (s : Finset E) (x : E → F)
    (charts : ∀ a ∈ s.image x, Nonempty (Chart d (shift t f.entries) a
      (s.filter fun e => x e = a))) :
    s.card ≤ 2 * (b+d-f.k t) := by
  refine le_trans (sumRoots s x (f.first t) (f.nonzero t) ?_)
    (Nat.mul_le_mul_left _ (f.degree t))
  intro a ha
  obtain ⟨c⟩ := charts a ha
  exact c.pairs.trans (Nat.mul_le_mul_left _ (c.multiplicity (shift_ne t _ f.nz)))

end Form

/-- The 13-point prefix has 4096 orbits of signs under global reversal.
The parameter degree budget is 13 times the output degree. -/
abbrev Prefix (F : Type*) [Field F] := Form F 4096 (13*4096)

theorem fourteen (f : Prefix F) (t : F) (s : Finset E) (x : E → F)
    (charts : ∀ a ∈ s.image x, Nonempty (Chart 4096 (shift t f.entries) a
      (s.filter fun e => x e = a))) :
    s.card ≤ 2*(57344 - f.k t) ∧ s.card ≤ 114688 := by
  have h := f.bound t s x charts
  exact ⟨h, h.trans (by omega)⟩

end LastCoordinate

#print axioms LastCoordinate.Form.bound
#print axioms LastCoordinate.fourteen
