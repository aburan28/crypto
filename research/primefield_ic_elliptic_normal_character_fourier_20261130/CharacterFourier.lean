import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

/-!
Bookkeeping identities for Protocol 010. These theorems say that buckets
partition a finite weighted family, that evaluating all buckets against a
character/function equals evaluating the underlying labels directly, and that
the cross-multiplied capacity residual has total mass zero. They do not certify
empirical Fourier sparsity or any ECDLP runtime claim.
-/

namespace CharacterFourier

open scoped BigOperators

variable {α β R : Type*} [Fintype α] [Fintype β] [DecidableEq β]

def bucket [AddCommMonoid R] (label : α → β) (weight : α → R) (b : β) : R :=
  ∑ a ∈ Finset.univ.filter (fun a => label a = b), weight a

theorem bucket_mass [AddCommMonoid R] (label : α → β) (weight : α → R) :
    ∑ b, bucket label weight b = ∑ a, weight a := by
  classical
  simpa [bucket] using
    (Finset.sum_fiberwise (s := Finset.univ) label weight)

theorem bucket_transform [CommSemiring R]
    (label : α → β) (weight : α → R) (character : β → R) :
    ∑ b, character b * bucket label weight b =
      ∑ a, character (label a) * weight a := by
  classical
  calc
    ∑ b, character b * bucket label weight b =
        ∑ b, ∑ a ∈ Finset.univ.filter (fun a => label a = b),
          character b * weight a := by
            simp [bucket, Finset.mul_sum]
    _ = ∑ b, ∑ a ∈ Finset.univ.filter (fun a => label a = b),
          character (label a) * weight a := by
            apply Finset.sum_congr rfl
            intro b _
            apply Finset.sum_congr rfl
            intro a ha
            rw [(Finset.mem_filter.mp ha).2]
    _ = ∑ a, character (label a) * weight a := by
      simpa using
        (Finset.sum_fiberwise (s := Finset.univ) label
          (fun a => character (label a) * weight a))

theorem centered_residual_mass_zero [CommRing R]
    (capacity witness : β → R) (M W : R)
    (hCapacity : ∑ b, capacity b = M)
    (hWitness : ∑ b, witness b = W) :
    ∑ b, (M * witness b - W * capacity b) = 0 := by
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
      hWitness, hCapacity]
  ring

#print axioms bucket_mass
#print axioms bucket_transform
#print axioms centered_residual_mass_zero

end CharacterFourier
