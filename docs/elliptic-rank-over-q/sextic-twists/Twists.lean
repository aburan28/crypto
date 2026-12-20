import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.NormNum

namespace EllipticRank.Twists
open Module LinearMap
abbrev F := ZMod 2

variable {X H : Type} [AddCommGroup X] [AddCommGroup H] [Module F X] [Module F H]
    [FiniteDimensional F X]

theorem fixed (h m a strict : ℕ) (norm : X →ₗ[F] H) (primes : H →ₗ[F] X)
    (sectionLaw : ∀ z, norm (primes z) = z) (size : finrank F H = h)
    (old : strict+a=2) (duality : finrank F (ker norm) = strict+m) :
    finrank F X + a = h+2+m := by
  have eq := norm.finrank_range_add_finrank_ker
  rw [range_eq_top.mpr (fun z => ⟨primes z,sectionLaw z⟩),finrank_top,size] at eq
  omega

theorem estimates (x h m a s r e : ℕ)
    (dim : x+a=h+2+m)
    (jump : s+a=2+e) (transverse : a+e ≤ m)
    (parity : e%2=(m-a)%2) (kum : r ≤ s) :
    r ≤ s ∧ s + 2*h + 2 + m ≤ 2*x ∧ s%2 = m%2 ∧
    (m ≤ a+1 → s + 2*h + 2 + m = 2*x) ∧
    (m = 2 → a = 2 → s = 0 ∧ r = 0) := by
  omega

theorem dyadic (a b : Bool) :
    (if a then 7 else 1 : ℕ) % 8 = (if b then 5 else 1 : ℕ) % 8 →
    a = false ∧ b = false := by
  cases a <;> cases b <;> decide

theorem seven (x : ZMod 7) : x^3+x+9=(x-4)^2*(x-6) := by
  revert x
  decide

abbrev Row := Bool × Bool
def full (v : Row × Row) : Bool :=
  v.1 != (false,false) && v.2 != (false,false) && v.1 != v.2

theorem independent (u v : Row) :
    full (u,v) = true ↔ ∀ a b : Bool,
      ((a && u.1) ^^ (b && v.1)) = false →
      ((a && u.2) ^^ (b && v.2)) = false → a = false ∧ b = false := by
  revert u v
  decide

theorem count : (Finset.univ.filter (fun v : Row × Row => full v)).card = 6 := by
  decide

theorem density : (1:ℚ)/24 * (6/16) = 1/64 := by norm_num

theorem at257 :
    (35:ZMod 257)^3+35+9=0 ∧ (39:ZMod 257)^3+39+9=0 ∧
    (183:ZMod 257)^3+183+9=0 ∧
    (-35:ZMod 257)^128=1 ∧ (-39:ZMod 257)^128= -1 ∧
    (8-35:ZMod 257)^128= -1 ∧ (8-39:ZMod 257)^128=1 := by
  decide
end EllipticRank.Twists
