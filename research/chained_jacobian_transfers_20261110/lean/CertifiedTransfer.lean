import Init.Grind.Module.Basic
import Init.Grind.Ring.Basic

/-!
A composable certificate for an explicit group transfer and its recovery map.

The source type is the admitted subgroup, so `norm` is scoped to exactly the
domain on which recovery is claimed.  Geometry, field/model identity, and the
construction of the two maps remain external hypotheses.  In particular,
these theorems do not turn a curve cover into a subgroup certificate.
-/
set_option autoImplicit false

namespace ChainedTransfer
open Lean.Grind

/-- A forward homomorphism, a reverse homomorphism, and their certified scalar
composition on the actual source subgroup. -/
structure CertifiedTransfer (A B : Type) [IntModule A] [IntModule B] where
  forward : A → B
  backward : B → A
  forward_zero : forward 0 = 0
  forward_add : ∀ x y, forward (x + y) = forward x + forward y
  forward_scalar : ∀ (n : Int) x, forward (n • x) = n • forward x
  backward_zero : backward 0 = 0
  backward_add : ∀ x y, backward (x + y) = backward x + backward y
  backward_scalar : ∀ (n : Int) y, backward (n • y) = n • backward y
  multiplier : Int
  norm : ∀ x, backward (forward x) = multiplier • x

namespace CertifiedTransfer

variable {A B C D : Type}
  [IntModule A] [IntModule B] [IntModule C] [IntModule D]

/-- Compose forward maps in path order and recovery maps in reverse order. -/
def comp (g : CertifiedTransfer B C) (f : CertifiedTransfer A B) :
    CertifiedTransfer A C where
  forward := fun x => g.forward (f.forward x)
  backward := fun z => f.backward (g.backward z)
  forward_zero := by rw [f.forward_zero, g.forward_zero]
  forward_add := by intro x y; rw [f.forward_add, g.forward_add]
  forward_scalar := by intro n x; rw [f.forward_scalar, g.forward_scalar]
  backward_zero := by rw [g.backward_zero, f.backward_zero]
  backward_add := by intro x y; rw [g.backward_add, f.backward_add]
  backward_scalar := by intro n x; rw [g.backward_scalar, f.backward_scalar]
  multiplier := g.multiplier * f.multiplier
  norm := by
    intro x
    rw [g.norm, f.backward_scalar, f.norm, IntModule.mul_zsmul]

theorem comp_forward_order (g : CertifiedTransfer B C)
    (f : CertifiedTransfer A B) (x : A) :
    (g.comp f).forward x = g.forward (f.forward x) := rfl

/-- The reverse certificate is applied in the reverse of forward path order. -/
theorem comp_backward_order (g : CertifiedTransfer B C)
    (f : CertifiedTransfer A B) (z : C) :
    (g.comp f).backward z = f.backward (g.backward z) := rfl

theorem comp_multiplier (g : CertifiedTransfer B C)
    (f : CertifiedTransfer A B) :
    (g.comp f).multiplier = g.multiplier * f.multiplier := rfl

theorem comp_norm (g : CertifiedTransfer B C)
    (f : CertifiedTransfer A B) (x : A) :
    (g.comp f).backward ((g.comp f).forward x) =
      (g.multiplier * f.multiplier) • x := by
  exact (g.comp f).norm x

/-- Forward composition is associative pointwise. -/
theorem comp_forward_assoc (h : CertifiedTransfer C D)
    (g : CertifiedTransfer B C) (f : CertifiedTransfer A B) (x : A) :
    ((h.comp g).comp f).forward x = (h.comp (g.comp f)).forward x := rfl

/-- Reverse composition is associative pointwise and keeps reverse order. -/
theorem comp_backward_assoc (h : CertifiedTransfer C D)
    (g : CertifiedTransfer B C) (f : CertifiedTransfer A B) (z : D) :
    ((h.comp g).comp f).backward z = (h.comp (g.comp f)).backward z := rfl

theorem comp_multiplier_assoc (h : CertifiedTransfer C D)
    (g : CertifiedTransfer B C) (f : CertifiedTransfer A B) :
    ((h.comp g).comp f).multiplier = (h.comp (g.comp f)).multiplier := by
  exact Int.mul_assoc h.multiplier g.multiplier f.multiplier

/-- Three recovery identities multiply, with recovery maps still applied in
the reverse of the three forward maps. -/
theorem three_hop_norm (h : CertifiedTransfer C D)
    (g : CertifiedTransfer B C) (f : CertifiedTransfer A B) (x : A) :
    f.backward (g.backward (h.backward
      (h.forward (g.forward (f.forward x))))) =
      ((h.multiplier * g.multiplier) * f.multiplier) • x := by
  exact ((h.comp g).comp f).norm x

/-- The executable recovery expression attached to a Bezout coefficient. -/
def recover (f : CertifiedTransfer A B) (u : Int) (y : B) : A :=
  u • f.backward y

/-- A Bezout coefficient recovers every element of the admitted source
subgroup.  Exact order is not required: an exponent relation is sufficient. -/
theorem recover_with_bezout (f : CertifiedTransfer A B)
    (r u v : Int) (hr : ∀ x : A, r • x = 0)
    (hbez : u * f.multiplier + v * r = 1) (x : A) :
    f.recover u (f.forward x) = x := by
  unfold recover
  calc
    u • f.backward (f.forward x) = (u * f.multiplier) • x := by
      rw [f.norm, IntModule.mul_zsmul]
    _ = (u * f.multiplier) • x + (v * r) • x := by
      rw [IntModule.mul_zsmul v r, hr, IntModule.zsmul_zero,
          AddCommMonoid.add_zero]
    _ = (u * f.multiplier + v * r) • x :=
      (IntModule.add_zsmul _ _ _).symm
    _ = x := by rw [hbez, IntModule.one_zsmul]

theorem injective_with_bezout (f : CertifiedTransfer A B)
    (r u v : Int) (hr : ∀ x : A, r • x = 0)
    (hbez : u * f.multiplier + v * r = 1) :
    Function.Injective f.forward := by
  intro x y hxy
  calc
    x = f.recover u (f.forward x) :=
      (f.recover_with_bezout r u v hr hbez x).symm
    _ = f.recover u (f.forward y) := by rw [hxy]
    _ = y := f.recover_with_bezout r u v hr hbez y

/-- Concrete recovery arithmetic for a multiplier-two transfer followed by a
multiplier-three transfer on an exponent-29 subgroup: the composed multiplier
is six and its inverse is five.  Identifying these multipliers with geometric
map degrees is a separate bridge obligation. -/
theorem recover_multiplier_two_then_three_order29
    (f : CertifiedTransfer A B) (g : CertifiedTransfer B C)
    (hf : f.multiplier = 2) (hg : g.multiplier = 3)
    (hr : ∀ x : A, (29 : Int) • x = 0) (x : A) :
    (g.comp f).recover 5 ((g.comp f).forward x) = x := by
  have hbez : (5 : Int) * (g.comp f).multiplier + (-1 : Int) * 29 = 1 := by
    rw [comp_multiplier, hg, hf]
    decide
  exact (g.comp f).recover_with_bezout 29 5 (-1) hr hbez x

end CertifiedTransfer
end ChainedTransfer

#print axioms ChainedTransfer.CertifiedTransfer.comp_norm
#print axioms ChainedTransfer.CertifiedTransfer.comp_backward_order
#print axioms ChainedTransfer.CertifiedTransfer.comp_forward_assoc
#print axioms ChainedTransfer.CertifiedTransfer.comp_backward_assoc
#print axioms ChainedTransfer.CertifiedTransfer.comp_multiplier_assoc
#print axioms ChainedTransfer.CertifiedTransfer.three_hop_norm
#print axioms ChainedTransfer.CertifiedTransfer.recover_with_bezout
#print axioms ChainedTransfer.CertifiedTransfer.injective_with_bezout
#print axioms ChainedTransfer.CertifiedTransfer.recover_multiplier_two_then_three_order29
