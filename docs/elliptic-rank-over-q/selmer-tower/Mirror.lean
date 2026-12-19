import Tower
import Depth

namespace EllipticRank.Mirror
open Tower

/-- The two non-torsion candidates on y²=x³−41²x and their Kummer factors. -/
theorem coordinates :
    (120 : ℤ)^2 = (-9)^3 - 41^2*(-9) ∧
    (24360 : ℤ)^2 = 841^3 - 41^2*841 ∧
    (-9 : ℤ) = -(3^2) ∧ (-9 : ℤ)-41 = -2*5^2 ∧
    (841 : ℤ) = 29^2 ∧ (841 : ℤ)-41 = 2*20^2 := by decide

abbrev Four := Bool × Bool × Bool × Bool

/-- The four inputs are coefficients of T₀,T₄₁,P,Q. Output bits are the sign
of x, v₄₁(x), v₄₁(x−41), v₂(x−41) with the conventional values at roots. -/
def tags (u : Four) : Four :=
  (u.1 ^^ u.2.2.1, u.2.1, u.1, u.2.1 ^^ u.2.2.1 ^^ u.2.2.2)

theorem independent : Function.Injective tags := by
  have test : ∀ x y : Four, tags x = tags y → x = y := by decide
  exact fun _ _ => test _ _

theorem points_lower {M : Type} [Finite M] (r : ℕ) (order : Nat.card M = 2^(r+2))
    (sum : Four → M) (readout : M → Four)
    (kummer : ∀ x, readout (sum x) = tags x) : 2 ≤ r := by
  have hinj : Function.Injective sum := by
    intro x y e
    exact independent (by rw [← kummer,e,kummer])
  have h := Nat.card_le_card_of_injective sum hinj
  rw [order] at h
  have small : Nat.card Four = 16 := by rw [Nat.card_eq_fintype_card]; decide
  rw [small] at h
  by_contra! low
  have : r = 0 ∨ r = 1 := by omega
  rcases this with h0 | h1 <;> subst r <;> norm_num at h

/-- Tunnell's odd-parameter forms. At 113 the coordinate bounds are 10,7,3. -/
def box (b : ℕ) : List ℤ := (List.range (2*b+1)).map (fun i => (i : ℤ)-b)

def representations (c : ℤ) : ℕ :=
  ((box 3).map fun z => ((box 7).map fun y =>
    (box 10).countP (fun x => x*x + 2*y*y + c*z*z == 113)).sum).sum

set_option maxRecDepth 6000 in
set_option maxHeartbeats 1200000 in
theorem obstruction113 : representations 8 = 32 ∧ representations 32 = 24 := by
  decide +kernel

theorem rank113 (r : ℕ) (necessary : 0 < r → representations 8 = 2 * representations 32) :
    r = 0 := by
  obtain ⟨ha,hb⟩ := obstruction113
  omega

variable {S A : ℤ → Type} [∀ d, AddCommGroup (S d)] [∀ d, AddCommGroup (A d)]
  [∀ d, Finite (S d)]
  (D : ∀ d, Data (S d) (A d))
  (R : ℤ → ℕ → ℕ)
  (link : ∀ d, d ≠ 0 → ∀ i, (D d).count i = 2^(R d i))
  (law : Depth.Distribution R)

include link in
theorem rank41 (lower : 2 ≤ (D 41).rank) (monsky : Nat.card (S 41) = 4) :
    (D 41).rank = 2 ∧ ∀ i, R 41 i = 2 := by
  have h (i : ℕ) := (D 41).count_bounds i
  have hr : (D 41).rank ≤ 2 := by
    apply (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp
    exact ((h 0).1.trans (h 0).2).trans (le_of_eq monsky)
  refine ⟨le_antisymm hr lower,fun i => ?_⟩
  have e := h i
  rw [link _ (by decide),monsky,le_antisymm hr lower] at e
  exact (Nat.pow_right_injective (by decide : 1 < 2)) (show 2^R 41 i = 2^2 by omega)

include law link in
theorem match_prefix (lower : 2 ≤ (D 41).rank) (monsky : Nat.card (S 41) = 4)
    (n : ℕ) :
    ∃ d, d ≠ 0 ∧ (D d).rank = 0 ∧
      (∀ i ≤ n, R d i = R 41 i) ∧
      Nat.card {a : A d // Primary a} = 2^(2*(n+1)) ∧
      (∀ a : {a : A d // Primary a}, (2^(n+1) : ℕ) • a.val = 0) ∧
      ∃ a : {a : A d // Primary a}, (2^n : ℕ) • a.val ≠ 0 := by
  obtain ⟨_,h41⟩ := rank41 D R link lower monsky
  obtain ⟨d,hd,hprof⟩ := Depth.plateau_exists law 1 n
  have flat (i : ℕ) (hi : i ≤ n) : R d i = 2 := by simp [hprof,Depth.profile,hi]
  have endval : (D d).count (n+1) = 1 := by
    simp [link d hd,hprof,Depth.profile]
  obtain ⟨rank,rest⟩ := (D d).plateau n 2 (by decide)
    (fun i hi => by rw [link d hd,flat i hi]) endval
  exact ⟨d,hd,rank,fun i hi => (flat i hi).trans (h41 i).symm,rest⟩

include law link in
/-- No decision of rank zero based solely on a finite prefix at 41 can
be correct on every twist, even with a different stopping time per input. -/
theorem no_local_decision (lower : 2 ≤ (D 41).rank) (monsky : Nat.card (S 41) = 4)
    (test : (ℕ → ℕ) → Prop)
    (local41 : ∃ n, ∀ d, d ≠ 0 → (∀ i ≤ n, R d i = R 41 i) → (test (R d) ↔ test (R 41))) :
    ¬ ∀ d, d ≠ 0 → (test (R d) ↔ (D d).rank = 0) := by
  intro correct
  obtain ⟨n,hn⟩ := local41
  obtain ⟨d,hd,hr,agree,_⟩ := match_prefix D R link law lower monsky n
  have hz := (correct 41 (by decide)).mp ((hn d hd agree).mp ((correct d hd).mpr hr))
  omega

end EllipticRank.Mirror
