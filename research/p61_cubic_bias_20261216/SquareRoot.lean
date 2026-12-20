import Auxiliary

namespace CubicBias
open Polynomial

private theorem room (B T : ℕ) (ht : T+1 = 2*B) :
    T*(10*B^2+B+2*T) < 2*(10*B^2*B) := by
  have small : T*(B+2*T) < (2*B)*(5*B) :=
    lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right (show T < 2*B by omega) (by omega))
      (Nat.mul_le_mul_left _ (by omega))
  linarith only [small, congrArg (fun x => x*(10*B^2)) ht]

private theorem scale (p B T : ℕ) (hb : 20 ≤ B) (ht : T+1 = 2*B)
    (top : p < (5*B+5)^2) :
    2*p + 2*(10*B^2) + 4*T ≤ T*(8*(5*B)) := by
  linarith only [top, hb, ht, Nat.mul_le_mul_right B hb, congrArg (fun x => x*B) ht]

private theorem combineBounds (p B T M n : ℕ) (hb : 20 ≤ B) (ht : T+1 = 2*B)
    (count : T*M ≤ 10*B^2-1 + p*(B-1) + 3*((p-1)/2))
    (trace : n+p ≤ 2*M+3) : T*(n+1) ≤ 2*p + 2*(10*B^2) + 4*T := by
  have pad : p*(B-1)+p = p*B := by
    rw [← Nat.mul_succ, show (B-1).succ = B by omega]
  have aux : 2*(T*M) ≤ 2*(10*B^2)+T*p+2*p := by
    have half : 2*((p-1)/2) ≤ p := by omega
    have raw : 10*B^2-1 ≤ 10*B^2 := Nat.sub_le _ _
    linarith only [count, half, pad, raw, congrArg (fun x => x*p) ht]
  linarith only [aux, Nat.mul_le_mul_left T trace]

/-- Choosing the auxiliary degrees at the integer square-root scale gives
a uniform character-sum bound for cubics without requiring separability. -/
theorem squareRoot {p : ℕ} [Fact p.Prime] (f : (ZMod p)[X]) (deg : f.natDegree = 3)
    (hp : 10000 ≤ p) :
    |∑ x, quadraticChar (ZMod p) (f.eval x)| + 1 ≤ 8 * (p.sqrt : ℤ) := by
  let B := p.sqrt/5
  let T := 2*B-1
  have root : 100 ≤ p.sqrt := Nat.le_sqrt.mpr hp
  have hb : 20 ≤ B := by unfold B; omega
  have ht : T+1 = 2*B := by unfold T; omega
  have low : 5*B ≤ p.sqrt := by unfold B; omega
  have top : p < (5*B+5)^2 := Nat.sqrt_lt'.mp (by unfold B; omega)
  have small : 2*(10*B^2) + 3 ≤ p := by
    linarith only [Nat.le_sqrt'.mp low, Nat.mul_le_mul_right B hb, hb]
  have lo : 0 < T := by omega
  have hi : T < p := by
    linarith only [small, hb, ht, Nat.mul_le_mul_right B hb]
  have odd : ringChar (ZMod p) ≠ 2 := by rw [ZMod.ringChar_zmod_n]; omega
  let M := max (signs f 1).card (signs f (-1)).card
  have bound : T*M ≤ 10*B^2-1 + p*(B-1) + 3*((p-1)/2) := by
    unfold M
    rcases le_total (signs f 1).card (signs f (-1)).card with h | h
    · rw [max_eq_right h]
      exact signBound f deg odd (-1) (by decide) _ _ _ small lo hi (room B T ht)
    · rw [max_eq_left h]
      exact signBound f deg odd 1 one_ne_zero _ _ _ small lo hi (room B T ht)
  let S := ∑ x, quadraticChar (ZMod p) (f.eval x)
  have count : S.natAbs + p ≤ 2*M+3 := by
    have counts := traceCounts f deg
    rw [← Int.natCast_natAbs] at counts
    exact_mod_cast counts
  have estimate := (combineBounds p B T M _ hb ht bound count).trans (scale p B T hb ht top)
  have result := (Nat.le_of_mul_le_mul_left estimate lo).trans (Nat.mul_le_mul_left 8 low)
  rw [← Int.natCast_natAbs]
  exact_mod_cast result

end CubicBias
#print axioms CubicBias.squareRoot
