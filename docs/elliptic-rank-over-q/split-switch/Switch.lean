import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.FinCases

namespace EllipticRank.Switch
abbrev F := ZMod 2
abbrev V := F × F

def det (x y : V) := x.1*y.2-x.2*y.1
def graph (b : Bool) (x : V) : V := if b then x else 0

theorem reverse (y : V) (h : ∀ x, det x y = 0) : y = 0 := by
  have a := h (1,0)
  have b := h (0,1)
  simp [det] at a b
  exact Prod.ext b a

theorem choices (u v : V) :
    det (1,0) u = 0 → det (0,1) v = 0 → det (1,1) (u+v) = 0 →
    ∃ b : Bool, u = graph b (1,0) ∧ v = graph b (0,1) := by
  revert u v
  decide

theorem plane (f : V →ₗ[F] V) (h : ∀ x, det x (f x) = 0) :
    ∃ b : Bool, ∀ x, f x = graph b x := by
  have hs := h (1,1)
  rw [show ((1,1) : V) = (1,0)+(0,1) by decide,map_add] at hs
  obtain ⟨b,h1,h2⟩ := choices _ _ (h (1,0)) (h (0,1)) hs
  refine ⟨b,fun x => ?_⟩
  have e : x = x.1 • ((1,0) : V) + x.2 • ((0,1) : V) := by ext <;> simp
  conv => lhs; rw [e,map_add,map_smul,map_smul,h1,h2]
  cases b <;> simp [graph]

theorem meet (a b : Bool) (x : V) :
    graph a x = graph b x ↔ a = b ∨ x = 0 := by
  cases a <;> cases b <;> simp [graph,eq_comm]

variable {ι : Type} [Fintype ι]
def space (a b : ι → Bool) := {x : ι → V // ∀ i, graph (a i) (x i) = graph (b i) (x i)}

def restrict (a b : ι → Bool) : space a b ≃ ({i // a i = b i} → V) where
  toFun x i := x.val i.val
  invFun y := ⟨fun i => if h : a i = b i then y ⟨i,h⟩ else 0,by
    intro i
    rw [meet]
    by_cases h : a i = b i
    · exact Or.inl h
    · exact Or.inr (dite_eq_right h)⟩
  left_inv x := by
    apply Subtype.ext
    funext i
    by_cases h : a i = b i
    · simp [h]
    · simpa [h] using ((meet _ _ _).mp (x.property i)).resolve_left h |>.symm
  right_inv y := by
    funext i
    simp [i.property]

theorem size (a b : ι → Bool) :
    Nat.card (space a b) = 2 ^ (2 * Fintype.card {i // a i = b i}) := by
  classical
  rw [Nat.card_congr (restrict a b),Nat.card_eq_fintype_card,Fintype.card_fun,pow_mul]
  rw [show Fintype.card V = 2^2 by decide]

theorem extremes (a : ι → Bool) :
    Nat.card (space a a) = 2^(2*Fintype.card ι) ∧
    Nat.card (space a (fun i => !(a i))) = 1 := by
  simp [size]

end EllipticRank.Switch
