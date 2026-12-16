import Rule
import Weights
import Coverage
import Energy

noncomputable section
namespace WordEnergy
variable {α β : Type*} [Fintype α] [DecidableEq α] [DecidableEq β]

/-- The target set can be larger than the image of the restricted language.
An application supplies its output map and the possible extra exclusions
at each prefix. The cardinality constraint concerns only these exclusions. -/
structure Table (α β : Type*) [Fintype α] [DecidableEq α] (opp : α → α) where
  block : ∀ k, Word α k → Finset α
  small : ∀ k w, (block k w).card ≤ 2
  out : Word α 7 → β
  targets : Finset β
  covers : ∀ w ∈ language (rule opp block) 7, out w ∈ targets

namespace Table
variable {opp : α → α} (t : Table α β opp)
  (hi : Function.Involutive opp) (free : ∀ a, opp a ≠ a)
  {h z : ℚ} (hh : 32 ≤ h) (hz : 0 ≤ z)

def words := language (rule opp t.block) 7

def record (t : Table α β opp) (hi : Function.Involutive opp) (free : ∀ a, opp a ≠ a)
    (hh : 32 ≤ h) (hz : 0 ≤ z) : IntervalEnergy.Model h where
  f := Fintype.card α
  n := IntervalClip.n (Fintype.card α) z
  J := J (Fintype.card α)
  S := t.targets.card
  D := (collisions t.words t.out).card
  R := (residual opp t.words t.out).card
  W := full (Fintype.card α) z
  w := clipped (Fintype.card α) h z
  hf := by positivity
  hn := pos _ _ (by positivity) hz
  hJ := by positivity
  hS := by positivity
  hD := by positivity
  hR := by positivity
  hw := (limits _ hh hz).1
  clip := (limits _ hh hz).2.1
  clipSeventh := (limits _ hh hz).2.2.1
  weight := div_mul_cancel₀ _ (pos _ _ (by positivity) hz).ne'
  coverage := by
    have b : J (Fintype.card α) ≤ t.words.card := count opp t.block t.small
    have c := (Nat.pow_le_pow_left b 2).trans (coverage t.words t.out t.targets t.covers)
    exact_mod_cast c
  energy := by
    have c := energy opp hi t.words t.out (freeWords opp t.block hi free)
    exact_mod_cast c

theorem fits (cap : (Fintype.card α : ℚ) ≤ 2*h) :
    FirstMoment.Fits z (t.record hi free hh hz) := by
  refine ⟨cap, rfl, ?_, ?_⟩
  · change 9*h ≤ 10*(Fintype.card α : ℚ) → (Fintype.card α : ℚ) ≤ h →
      clipped (Fintype.card α) h z = IntervalClip.W (Fintype.card α) z
    intro low high
    unfold clipped
    split
    · rename_i rev
      rw [le_antisymm high rev]
    · exact fullEq _ _ (by linarith)
  · intro high
    exact ite_eq_left high

theorem cap : (t.record hi free hh hz).w ≤ IntervalClip.W h z :=
  (limits _ hh hz).2.2.2

end Table
end WordEnergy

#print axioms WordEnergy.Table.record
#print axioms WordEnergy.Table.fits
#print axioms WordEnergy.Table.cap
