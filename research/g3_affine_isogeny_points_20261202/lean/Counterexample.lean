/-
The coprimality hypothesis of the two-point reduction cannot be dropped.
The zero map on ZMod 2 has a kernel killed by 2, but on the whole group (order 2, so not coprime
to 2) the discrete-log transfer fails: 1 is not 0 • 0, yet their images (both 0) satisfy the
relation. Group-level only; no statement about curves.
-/
import Mathlib

namespace TwoPointReduction

/-- The kernel hypothesis holds for the zero map `ZMod 2 →+ ZMod 2` with `m = 2`. -/
theorem zero_map_kernel_torsion :
    ∀ x : ZMod 2, (0 : ZMod 2 →+ ZMod 2) x = 0 → (2 : ℕ) • x = 0 := by decide

/-- The zero map is not injective, so the conclusion of `injOn_of_coprime` fails on the even-order
subgroup `⊤`. -/
theorem zero_map_not_injOn : ¬ Set.InjOn (0 : ZMod 2 →+ ZMod 2) (⊤ : AddSubgroup (ZMod 2)) := by
  intro h
  have := @h 0 (by simp) 1 (by simp) rfl
  exact absurd this (by decide)

/-- The discrete-log transfer fails: `d₂ = 1`, `d₁ = 0`, `k = 0`. The relation `d₂ = k • d₁` is
false, but the relation between the images holds. -/
theorem dlog_transfer_fails_even :
    ¬ ((1 : ZMod 2) = (0 : ℤ) • (0 : ZMod 2) ↔
        (0 : ZMod 2 →+ ZMod 2) 1 = (0 : ℤ) • (0 : ZMod 2 →+ ZMod 2) 0) := by decide

end TwoPointReduction
