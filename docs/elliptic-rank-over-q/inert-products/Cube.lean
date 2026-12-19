import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Ring

namespace EllipticRank.Cube

abbrev F := ZMod 2

theorem twice (x : F) : x+x = 0 := by
  rw [← two_mul, show (2:F) = 0 by decide, zero_mul]

section Three
variable {V : Type} [AddCommGroup V] (T : V → V)
    (quad : ∀ x, T (T x) = x + T x) (two : ∀ x : V, x+x=0)

include quad in
theorem solve (x : V) : T (T x) - T x = x := by
  rw [quad,add_sub_cancel_right]

include quad two in
theorem kill (x : V) : x + T x + T (T x) = 0 := by rw [quad, two]

include quad two in
theorem cubeEntry (B : V → V → F)
    (inv : ∀ x y, B (T x) (T y) = B x y)
    (add : ∀ x y z, B x (y+z) = B x y + B x z)
    (x y : V) (g g₂ g₃ : F)
    (first : g₂ = g+g+B x (T y))
    (next : g₃ = g₂+g+B (x+T x) (T (T y))) :
    g₃ = g+B (T x) y := by
  have e : B (T x) y = B x y + B x (T y) := by
    rw [← inv (T x) y, ← inv (T (T x)) (T y)]
    have h : T (T (T x)) = x := by
      rw [quad (T x), quad x, add_comm (T x), add_assoc]
      rw [two,add_zero]
    rw [h, quad, add]
  rw [next, first, twice, zero_add, ← quad x, inv, inv, e]
  ring

end Three

section Fibers
variable {X A : Type} [AddCommGroup A] (f : X → A)

theorem equalFibers (shift : ∀ a : A, ∃ e : X ≃ X, ∀ x, f (e x) = f x + a)
    (u v : A) : Nonempty ({x // f x = u} ≃ {x // f x = v}) := by
  obtain ⟨e,he⟩ := shift (v-u)
  refine ⟨e.subtypeEquiv (fun x => ?_)⟩
  rw [he]
  constructor
  · intro h
    rw [h,add_comm,sub_add_cancel]
  · intro h
    exact add_right_cancel (h.trans (show v = u+(v-u) by rw [add_comm,sub_add_cancel]))

theorem anyProduct [Nonempty X]
    (shift : ∀ a : A, ∃ e : X ≃ X, ∀ x, f (e x) = f x + a)
    {I : Type} (s : Finset I) (p : I → X) :
    ∃ y : X, f y = ∑ i ∈ s, f (p i) := by
  obtain ⟨x⟩ := ‹Nonempty X›
  obtain ⟨e,he⟩ := shift ((∑ i ∈ s, f (p i)) - f x)
  exact ⟨e x, by rw [he, add_comm, sub_add_cancel]⟩

end Fibers

section Compare
variable {D : Type} (P L : D → F) (disjoint : D → D → Prop)

theorem bridge (p q w x y t : F) (h : p+w = y+t) (k : q+w = x+t) :
    p+x = q+y := by
  calc
    _ = p+w + (q+w) + q + x := by
      rw [show p+w + (q+w) + q = p+(w+w)+(q+q) by ring,twice,twice,add_zero,add_zero]
    _ = _ := by
      rw [h,k,show y+t+(x+t)+q+x = q+y+(t+t)+(x+x) by ring,twice,twice,add_zero,add_zero]

theorem commonOffset
    (aux : ∀ a b, disjoint a b → ∃ w t : F,
      P a + w = L b + t ∧ P b + w = L a + t)
    (fresh : ∀ a b, ∃ c, disjoint a c ∧ disjoint b c)
    (a b : D) : P a + L a = P b + L b := by
  have step (i j : D) (h : disjoint i j) : P i + L i = P j + L j := by
    obtain ⟨w,t,h₁,h₂⟩ := aux i j h
    exact bridge _ _ w _ _ t h₁ h₂
  obtain ⟨c,h,k⟩ := fresh a b
  exact (step a c h).trans (step b c k).symm

end Compare

section Dyadic

def g (x : ℤ) := x^4 + 4*x^2 + 12*x + 8
def f (u : ℤ) := 2*u^4 + 2*u^2 + 3*u + 1
def h (x : ℤ) := x^4 - 8*x^2 + 4*x + 4
def unitPart (u : ℤ) := 4*u^4-8*u^2+2*u+1

theorem first (u : ℤ) : g (2*u) = 8*f u := by unfold g f; ring

theorem second (u : ℤ) : h (2*u) = 4*unitPart u := by unfold h unitPart; ring

theorem root : f 9 % 16 = 0 ∧ (8*9^3+4*9+3 : ℤ) % 2 = 1 := by decide

theorem residues : unitPart 0 % 8 = 1 ∧ unitPart 1 % 8 = 7 ∧
    unitPart 2 % 8 = 5 ∧ unitPart 3 % 8 = 3 := by decide

theorem localFactor (k : ℤ) : -8*((9+16*k)+1) = 16*(-5-8*k) := by ring

theorem removeMinus {I : Type} (s : Finset I) (a b : I → F) :
    (∑ i ∈ s, a i) + (∑ i ∈ s, (a i+b i)) = ∑ i ∈ s, b i := by
  rw [Finset.sum_add_distrib, ← add_assoc, twice, zero_add]

end Dyadic

end EllipticRank.Cube
