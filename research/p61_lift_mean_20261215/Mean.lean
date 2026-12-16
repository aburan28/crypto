import Pullback
import Reciprocal
import Mathlib.Tactic.Linarith

noncomputable section
namespace LiftMean
variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

/-- Exact sum over all nonzero scalings for one nonzero coordinate. -/
theorem labelSum (odd : ringChar F ≠ 2) (A B t : F) (hB : B ≠ 0) (ht : t ≠ 0) :
    (∑ u ∈ nz F, lifts A B t u) =
    ((nz F).card : ℤ) + (-trace (cubic A B) - quadraticChar F B) +
      quadraticChar F t * (-trace (dual A B) - 1) := by
  have step := fibers odd t ht (fun x => quadraticChar F (cubic A B x))
  calc
    _ = ∑ u ∈ nz F, (quadraticChar F (cubic A B (t / u^2)) + 1) :=
      Finset.sum_congr rfl fun u hu => scaled odd A B t u (Finset.mem_erase.mp hu).1
    _ = _ := by
      rw [Finset.sum_add_distrib, step, firstSum, secondSum A B hB, Finset.sum_const,
          nsmul_eq_mul, mul_one]
      ring

/-- A square bound avoids division or conversion to real square roots. -/
theorem margin {q a : ℤ} (hq : 32^7 ≤ q) (ha : a^2 ≤ 4*q) :
    240 * (|a| + 1) ≤ q - 1 := by
  have h : |a|^2 ≤ 4*q := by rwa [sq_abs]
  nlinarith [sq_nonneg (|a| - 1000)]

theorem labelLower (odd : ringChar F ≠ 2) (A B t : F) (hB : B ≠ 0) (ht : t ≠ 0)
    (hq : 32^7 ≤ (Fintype.card F : ℤ))
    (h₁ : trace (cubic A B) ^ 2 ≤ 4 * (Fintype.card F : ℤ))
    (h₂ : trace (dual A B) ^ 2 ≤ 4 * (Fintype.card F : ℤ)) :
    119 * ((nz F).card : ℤ) ≤ 120 * ∑ u ∈ nz F, lifts A B t u := by
  have h := margin hq h₁
  have k := margin hq h₂
  have card : ((nz F).card : ℤ) = (Fintype.card F : ℤ) - 1 := by
    unfold nz
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
      Nat.cast_sub (Fintype.card_pos : 1 ≤ Fintype.card F), Nat.cast_one]
  have hpos := le_abs_self (trace (cubic A B))
  have kpos := le_abs_self (trace (dual A B))
  have kneg := neg_le_abs (trace (dual A B))
  rw [labelSum odd A B t hB ht, card]
  rcases quadraticChar_dichotomy ht with e|e <;> rw [e] <;>
    rcases quadraticChar_dichotomy hB with b|b <;> rw [b] <;> omega

def volume (A B : F) (s : Finset F) (u : F) : ℤ := ∑ t ∈ s, lifts A B t u

/-- No distribution assumption on the labels themselves is required. -/
theorem total (odd : ringChar F ≠ 2) (A B : F) (hB : B ≠ 0)
    (s : Finset F) (hnz : ∀ t ∈ s, t ≠ 0)
    (hq : 32^7 ≤ (Fintype.card F : ℤ))
    (h₁ : trace (cubic A B) ^ 2 ≤ 4 * (Fintype.card F : ℤ))
    (h₂ : trace (dual A B) ^ 2 ≤ 4 * (Fintype.card F : ℤ)) :
    119 * (s.card : ℤ) * (nz F).card ≤ 120 * ∑ u ∈ nz F, volume A B s u := by
  have mass := Finset.sum_le_sum (s := s) fun t ht =>
    labelLower odd A B t hB (hnz t ht) hq h₁ h₂
  rw [Finset.sum_const, nsmul_eq_mul] at mass
  unfold volume
  rw [Finset.sum_comm, Finset.mul_sum, mul_comm 119, mul_assoc]
  exact mass

end LiftMean
