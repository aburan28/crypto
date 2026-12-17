import Std

namespace ThetaCosets

abbrev V := Fin 3 × Fin 3 × Fin 3 × Fin 3

/-- F minus identity, in the transported Jordan basis. -/
def diff : V → V
  | (a,b,c,d) => (c+d-a,d-b,a-c,b-d)

/-- R minus identity. Also 1 minus R inverse on three-torsion. -/
def shift : V → V
  | (_,b,_,d) => (d,0,0-b,0)

/-- The image of F-1 is contained in the indicated hyperplane. -/
theorem image : ∀ a b c d : Fin 3,
    (diff (a,b,c,d)).2.1 + (diff (a,b,c,d)).2.2.2 = 0 := by decide

/-- Explicit preimage of (a,b,c,-b). -/
theorem preimage : ∀ a b c : Fin 3,
    diff (c,a+c-b,0,a+c) = (a,b,c,0-b) := by decide

/-- R-1 takes values in the image of F-1. -/
theorem stable : ∀ a b c d : Fin 3,
    shift (a,b,c,d) = diff (0-b,d-b,0,d-b) := by decide

/-- Every image point has the diagonal form. -/
theorem line : ∀ a b c d : Fin 3,
    shift (diff (a,b,c,d)) = (b-d,0,b-d,0) := by decide

/-- Every point of the line occurs. -/
theorem onto : ∀ t : Fin 3, shift (diff (0,t,0,0)) = (t,0,t,0) := by decide

/-- The two types of rational inversion orbits both contribute two
    to the sum of the ordinary and the negated fixed-point counts. -/
theorem orbits (single split exchanged : Nat) :
    (single + 2*split) + (single + 2*exchanged) =
      2*(single + split + exchanged) := by omega

/-- Count implication with the two geometric orbit identities as inputs. -/
theorem equal (q n₀ n₁ n₂ anti : Nat)
    (total : n₀ + n₁ + n₂ = q+1) (inv : n₁ = n₂)
    (base : q+1 + anti = 2*(q+1))
    (cover : 3*n₀ + anti = 2*(q+1)) :
    n₀ = (q+1)/3 ∧ n₁ = (q+1)/3 ∧ n₂ = (q+1)/3 := by omega

end ThetaCosets
