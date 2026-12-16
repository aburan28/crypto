import BinaryCoin
import BitRange
import RetryBits
import Mathlib.Algebra.BigOperators.Field

namespace SetupBits
open Finset

def span (N : ℕ) : ℚ := ((2 ^ width N : ℕ) : ℚ)

def valid (N : ℕ) : ℚ := ((accepted (width N) N).card : ℚ) / span N

def chance {N : ℕ} (w : Fin N → ℚ) (W : ℚ) (i : Fin N) : ℚ :=
  (((accepted (width N) N).filter fun a => (value (width N) a).val = i.val).card : ℚ)
    / span N * (w i / W)

def success {N : ℕ} (w : Fin N → ℚ) (W : ℚ) : ℚ := ∑ i, chance w W i

/-- Bits per valid proposal, counting the preceding range failures. -/
def allowance (N : ℕ) : ℚ := (width N : ℚ)*span N / N + 2

theorem coinLimits (p : ℚ) (lo : 0 ≤ p) (hi : p ≤ 1) :
    Limit (Coin.cut p) p ∧ Limit Coin.bits 2 := by
  refine ⟨⟨fun n => sub_nonneg.mp (Coin.error p n lo hi).1, ?_⟩, ⟨?_, ?_⟩⟩
  · intro ε he
    obtain ⟨N,h⟩ := Coin.limits ε he
    exact ⟨N,fun n hn => ((h n hn).2.2 p lo hi).1.2⟩
  · intro n
    rw [Coin.exactBits]
    linarith [(Coin.probabilities 0 n).2.2]
  · intro ε he
    obtain ⟨N,h⟩ := Coin.limits ε he
    exact ⟨N,fun n hn => (h n hn).2.1.2⟩

theorem spanBounds {N : ℕ} (pos : 0 < N) :
    0 < span N ∧ (N:ℚ) ≤ span N ∧ span N ≤ 2*N := by
  obtain ⟨a,b⟩ := widthBounds N pos
  unfold span
  exact ⟨by positivity, by exact_mod_cast a, by exact_mod_cast b⟩

theorem validEq {N : ℕ} (pos : 0 < N) : valid N = N / span N := by
  rw [valid, accepted_card _ _ (widthBounds N pos).1]

theorem oneChance {N : ℕ} (w : Fin N → ℚ) (W : ℚ) (i : Fin N) :
    chance w W i = (w i / W) / span N := by
  have h := widthBounds N (Nat.zero_lt_of_lt i.isLt)
  rw [chance, oneWord _ _ _ h.1 i.isLt, Nat.cast_one]
  ring

theorem successEq {N : ℕ} (w : Fin N → ℚ) (W : ℚ) :
    success w W = (∑ i, w i) / W / span N := by
  simp only [success, oneChance, ← Finset.sum_div]

/-- If comparisons are observed for n bits, then the unresolved mass
bounds the gap to the full success probability of a single raw block. -/
theorem innerGap {N : ℕ} {w : Fin N → ℚ} {W : ℚ}
    (pos : 0 < N) (hp : 0 < W) (cap : ∀ i, 0 ≤ w i ∧ w i ≤ W) (n : ℕ) :
    let t := success w W - (∑ i, Coin.cut (w i/W) n) / span N
    0 ≤ t ∧ t ≤ valid N * Coin.tail n := by
  have hr := (spanBounds pos).1
  have err (i : Fin N) := Coin.error (w i / W) n (div_nonneg (cap i).1 hp.le)
    ((div_le_one hp).mpr (cap i).2)
  dsimp only
  rw [successEq, validEq pos, ← sub_div, Finset.sum_div, ← Finset.sum_sub_distrib]
  refine ⟨div_nonneg (Finset.sum_nonneg (fun i _ => (err i).1)) hr.le, ?_⟩
  have a := Finset.sum_le_sum (s := Finset.univ) (fun i _ => (err i).2)
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at a
  rw [div_mul_eq_mul_div]
  exact div_le_div_of_nonneg_right a hr.le

theorem allowanceBound {N : ℕ} (pos : 0 < N) :
    0 ≤ allowance N ∧ allowance N ≤ 2*(width N : ℚ) + 2 := by
  obtain ⟨hp,_,ub⟩ := spanBounds pos
  unfold allowance
  refine ⟨by positivity, add_le_add_left ?_ 2⟩
  rw [div_le_iff₀ (by exact_mod_cast pos : (0:ℚ) < N)]
  linarith [mul_le_mul_of_nonneg_left ub (Nat.cast_nonneg (α := ℚ) (width N))]

/-- First take the limit of each rational comparison. The outer truncation
counts complete blocks, including blocks which reject the entire proposal. -/
structure Law {N : ℕ} (w : Fin N → ℚ) (W Z α : ℚ) : Prop where
  coins : ∀ i, Limit (Coin.cut (w i/W)) (w i/W) ∧ Limit Coin.bits 2
  passed : success w W = valid N * α
  terminates : Limit (rounds (success w W) (success w W)) 1
  mass : ∀ i, Limit (rounds (success w W) (chance w W i)) (w i / Z)
  blocks : Limit (rounds (success w W) 1) (span N / N / α)
  tests : Limit (rounds (success w W) (valid N)) (1/α)
  bits : Limit (rounds (success w W) (width N + valid N * 2)) (allowance N / α)

theorem lottery {N : ℕ} {w : Fin N → ℚ} {W Z α : ℚ}
    (pos : 0 < N) (hp : 0 < W) (total : ∑ i, w i = Z)
    (cap : ∀ i, 0 ≤ w i ∧ w i ≤ W) (ha : 0 < α) (le : α ≤ 1)
    (link : α * (N*W) = Z) : Law w W Z α := by
  obtain ⟨hr,lb,_⟩ := spanBounds pos
  have hn : (0:ℚ) < N := by exact_mod_cast pos
  have hz : 0 < Z := link ▸ mul_pos ha (mul_pos hn hp)
  have passed : success w W = valid N * α := by
    rw [successEq, total, ← link, validEq pos]
    field_simp
  have p : 0 < success w W := by rw [passed,validEq pos]; positivity
  have q : success w W ≤ 1 := by
    rw [passed,validEq pos]
    exact le_trans (mul_le_of_le_one_right (div_nonneg hn.le hr.le) le) ((div_le_one hr).mpr lb)
  refine ⟨fun i => coinLimits _ (div_nonneg (cap i).1 hp.le)
      ((div_le_one hp).mpr (cap i).2), passed, mean p q (by norm_num) (by ring),
      fun i => mean p q (div_nonneg (cap i).1 hz.le) ?_,
      mean p q (by positivity) ?_, mean p q (by positivity) ?_,
      mean p q (div_nonneg (allowanceBound pos).1 ha.le) ?_⟩
  · rw [oneChance, successEq, total]
    field_simp
  · rw [passed, validEq pos]
    field_simp
  · rw [passed]
    field_simp
  · rw [passed, validEq pos, allowance]
    field_simp

end SetupBits
#print axioms SetupBits.innerGap
#print axioms SetupBits.lottery
#print axioms SetupBits.allowanceBound
