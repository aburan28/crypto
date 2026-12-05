import Mathlib.Algebra.Field.ZMod
import Mathlib.GroupTheory.Coset.Card
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.LinearAlgebra.Matrix.GeneralLinearGroup.Card
import Mathlib.Data.ZMod.Basic

set_option maxRecDepth 1000000

/-!
# A structural no-go for associative bilinear group laws

If a finite group `G` of order `n` embeds in `GL_d(F_p)`, then `n ∣ |GL_d(F_p)|`
by Lagrange. For the 20-bit harness curve (`p = 0xFFEE3`, `n = 0x1006DB`), the
order `n` does not divide `|GL_6(F_p)|`; in fact the multiplicative order of `p`
modulo `n` is `525165`, so every associative bilinear representation needs
dimension at least `525165`.

This rules out the `T^m` / associative-algebra route (Veronese, theta with
trivial cocycle, etc.) at the dimensions used by the harness.
-/

open Matrix

namespace GLNoGo

/-- `|GL_d(F_p)| = ∏_{i<d} (p^d - p^i)`. -/
def glCard (p d : ℕ) : ℕ := ∏ i : Fin d, (p ^ d - p ^ (i : ℕ))

/-- A group of prime order `n` embedding in `GL_d(F_p)` forces
`n ∣ |GL_d(F_p)|`. -/
theorem order_dvd_card_GL {p d n : ℕ} [Fact p.Prime] (hn : n.Prime)
    (f : Multiplicative (ZMod n) →* GL (Fin d) (ZMod p))
    (hf : Function.Injective f) :
    n ∣ Nat.card (GL (Fin d) (ZMod p)) := by
  haveI : NeZero n := ⟨hn.ne_zero⟩
  let H : Subgroup (GL (Fin d) (ZMod p)) := f.range
  have hH : Nat.card H = n := by
    have h1 : Nat.card H = Nat.card (Multiplicative (ZMod n)) := by
      exact (Nat.card_congr (Equiv.ofBijective f.rangeRestrict
        ⟨fun x y hxy => hf (Subtype.ext_iff.mp hxy), fun y => by
          obtain ⟨x, hx⟩ := y.2
          exact ⟨x, Subtype.ext hx⟩⟩)).symm
    have h2 : Nat.card (Multiplicative (ZMod n)) = n := by
      rw [Nat.card_congr Multiplicative.toAdd, Nat.card_eq_fintype_card, ZMod.card]
    exact h1.trans h2
  rw [← hH]
  exact Subgroup.card_subgroup_dvd_card H

/-- For `p = 0xFFEE3`, `n = 0x1006DB`, the order `n` does not divide
`|GL_6(F_p)|`. -/
theorem not_dvd_gl6 : ¬ (0x1006DB : ℕ) ∣ glCard 0xFFEE3 6 := by
  native_decide

/-- The cardinal formula in the concrete case. -/
theorem card_gl6 :
    Nat.card (GL (Fin 6) (ZMod 0xFFEE3)) = glCard 0xFFEE3 6 := by
  haveI : Fact (Nat.Prime 0xFFEE3) := ⟨by native_decide⟩
  have h := Matrix.card_GL_field (n := 6) (𝔽 := ZMod 0xFFEE3)
  rw [h, glCard]
  simp [ZMod.card]

/-- No injective group homomorphism from the order-`n` group into `GL_6(F_p)`. -/
theorem no_gl6_embedding :
    ¬ ∃ f : Multiplicative (ZMod 0x1006DB) →* GL (Fin 6) (ZMod 0xFFEE3),
      Function.Injective f := by
  haveI : Fact (Nat.Prime 0xFFEE3) := ⟨by native_decide⟩
  rintro ⟨f, hf⟩
  have hdvd := order_dvd_card_GL (p := 0xFFEE3) (d := 6) (n := 0x1006DB)
    (by native_decide : Nat.Prime 0x1006DB) f hf
  rw [card_gl6] at hdvd
  exact not_dvd_gl6 hdvd

end GLNoGo

/-- The multiplicative order of `p` modulo `n` for the harness curve. -/
theorem ord_20bit : orderOf (0xFFEE3 : ZMod 0x1006DB) = 525165 := by
  apply orderOf_eq_of_pow_and_pow_div_prime (n := 525165) (by norm_num)
  · native_decide
  · intro p hp hpd
    have hfac : 525165 = 3 * 5 * 157 * 223 := by norm_num
    rw [hfac] at hpd
    rcases hp.dvd_mul.mp hpd with h | h223
    · rcases hp.dvd_mul.mp h with h | h157
      · rcases hp.dvd_mul.mp h with h3 | h5
        · have hp3 : p = 3 := by
            rcases (Nat.dvd_prime (by decide : Nat.Prime 3)).mp h3 with h1 | h3
            · exact absurd h1 hp.ne_one
            · exact h3
          subst p; native_decide
        · have hp5 : p = 5 := by
            rcases (Nat.dvd_prime (by decide : Nat.Prime 5)).mp h5 with h1 | h5
            · exact absurd h1 hp.ne_one
            · exact h5
          subst p; native_decide
      · have hp157 : p = 157 := by
          rcases (Nat.dvd_prime (by decide : Nat.Prime 157)).mp h157 with h1 | h157
          · exact absurd h1 hp.ne_one
          · exact h157
        subst p; native_decide
    · have hp223 : p = 223 := by
        rcases (Nat.dvd_prime (by decide : Nat.Prime 223)).mp h223 with h1 | h223
        · exact absurd h1 hp.ne_one
        · exact h223
      subst p; native_decide
