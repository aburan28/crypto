import Ceiling

namespace WordEnergy

/-- With no constraint tying the lists to geometric roots, the numerical
record accepts every count up to half of the total degree. -/
theorem witness {X : Nat} (h : X ≤ 114688) :
    Nonempty (Projective.Data 16384 16384 16384 16384 X 229376) := by
  refine ⟨{
    first := 1
    more := List.replicate 13 1
    masks := by decide
    weights := by decide
    infinity := []
    ties := []
    tangent := []
    sampled := List.replicate 57344 2
    sheets := by decide
    count := by decide
    extra := by decide
    actual := by rw [List.length_replicate]; exact h
    inf := by simp
    ordinary := by simp
    double := by simp
    regular := by
      intro q hq
      rw [(List.mem_replicate.mp hq).2]
      exact Nat.le_refl _
    roots := by
      rw [List.sum_replicate_nat]
      decide +kernel
  }⟩

/-- Exact scope of the unconstrained numerical certificates. -/
theorem certificate (X : Nat) :
    (∃ b e c, Nonempty (Projective.Data 16384 b e c X 229376)) ↔ X ≤ 114688 := by
  constructor
  · rintro ⟨_, _, _, ⟨d⟩⟩
    have bound := Projective.plain d
    omega
  · exact fun h => ⟨16384, 16384, 16384, witness h⟩

end WordEnergy
#print axioms WordEnergy.witness
#print axioms WordEnergy.certificate
