import Mathlib.Algebra.Field.ZMod
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace EllipticRank.Tail

abbrev F := ZMod 2

theorem twice (x : F) : x+x = 0 := by
  rw [← two_mul, show (2:F) = 0 by decide, zero_mul]

section Defect
variable {V : Type} [AddCommGroup V] (T : V → V) (P Q : V → V → F)

def defect (x y : V) := P x y + P (T x) y + P x (T y)
def radical (x : V) := ∀ y, P x y = 0

omit [AddCommGroup V] in
theorem fixedOffset (h : ∀ x y, defect T Q x y = 0) (x y : V) :
    defect T (fun a b => P a b + Q a b) x y = defect T P x y := by
  have e := h x y
  unfold defect at *
  calc
    _ = (P x y + P (T x) y + P x (T y)) + (Q x y + Q (T x) y + Q x (T y)) := by ring
    _ = _ := by rw [e, add_zero]

theorem hermitian (quad : ∀ x, T (T x) = x + T x)
    (add : ∀ x y z, P x (y+z) = P x y + P x z)
    (inv : ∀ x y, P (T x) (T y) = P x y) (x y : V) : defect T P x y = 0 := by
  have e := inv x (T y)
  rw [quad, add, inv] at e
  unfold defect
  rw [← e, add_comm (P x y), twice]

theorem balanced (quad : ∀ x, T (T x) = x + T x)
    (left : ∀ x y z, P (x+y) z = P x z + P y z)
    (right : ∀ x y z, P x (y+z) = P x y + P x z)
    (x y : V) : defect T P (T x) y = defect T P x (T y) := by
  unfold defect
  rw [quad,quad,left,right]
  calc
    _ = (P (T x) y + P (T x) y) + P x y + P (T x) (T y) := by ring
    _ = (P x (T y) + P x (T y)) + P x y + P (T x) (T y) := by rw [twice, twice]
    _ = _ := by ring

omit [AddCommGroup V] in
theorem coreIff {x : V} (h : radical P x) :
    radical (defect T P) x ↔ radical P (T x) := by
  simp [radical, defect, show ∀ y, P x y = 0 from h]

omit [AddCommGroup V] in
theorem isotropic (sym : ∀ x y, P x y = P y x) {x y : V}
    (hx : radical P x) (hy : radical P y) : defect T P x y = 0 := by
  unfold defect
  rw [hx, hx, sym (T x), hy, add_zero, add_zero]

end Defect

section Counts

/-- a is the ambient dimension over F4, d the F4 codimension of
the defect radical, c the dimension of the core, t the excess over F2. -/
theorem countExponent (a d c t : ℤ) :
    2*c*(a-d-c) + t*(2*a-2*c-t) - (c+t)*(2*a-c-t)
      = -(c^2 + 2*c*d) := by ring

theorem kernelCost (c j d : ℤ) (hc : 0 ≤ c) (hj : 0 ≤ j) (hd : 2*j ≤ d) :
    (c+j)^2 + j*(c+j-1) ≤ c^2 + 2*c*d + j*(2*j-1) := by
  nlinarith [mul_nonneg hc (sub_nonneg.mpr hd)]

theorem evenStep (m : ℕ) (hm : 2 ≤ m) :
    m^2 + 1 ≤ m*(m+1) ∧ m^2 + 1 ≤ 2*m-1 + (m-1)*m := by
  have h : (m-1)*m + m = m^2 := by
    rw [← Nat.succ_mul, show (m-1).succ = m by omega, pow_two]
  rw [Nat.mul_succ, ← pow_two]
  omega

theorem oddStep (m : ℕ) (hm : 1 ≤ m) :
    m*(m+1)+1 ≤ (m+1)^2 ∧ m*(m+1)+1 ≤ 2*m + m^2 := by
  constructor <;> nlinarith

theorem border (r k a b : ℕ) (h : k+1 ≤ a) (l : k+1 ≤ r+b) :
    2^k * (2^(r+b) + 2^a) ≤ (2:ℕ)^a * 2^(r+b) := by
  rw [Nat.mul_add, ← pow_add, ← pow_add, ← pow_add]
  have p : 2^(k+(r+b)) ≤ (2:ℕ)^(a+(r+b)-1) :=
    Nat.pow_le_pow_right (by decide) (by omega)
  have q : 2^(k+a) ≤ (2:ℕ)^(a+(r+b)-1) :=
    Nat.pow_le_pow_right (by decide) (by omega)
  have e : 2^(a+(r+b)-1) * 2 = (2:ℕ)^(a+(r+b)) := by
    rw [← pow_succ, Nat.sub_add_cancel (by omega)]
  omega

end Counts

section Reflection
variable {H V : Type} [AddCommGroup V]

theorem reflection (T R : V → V) (s : H → H) (x : H → V)
    (inv : ∀ v, R (T v) = T (T (R v)))
    (quad : ∀ v, T (T v) = v + T v)
    (inj : Function.Injective R) (zero : R 0 = 0)
    (hx : ∀ h, x (s h) = R (x h))
    (ht : ∀ h, T (x (s h)) = R (T (x h))) : ∀ h, x h = 0 := by
  intro h
  have e := ht h
  rw [hx, inv, quad] at e
  apply inj
  rw [zero]
  exact add_right_cancel (e.symm.trans (zero_add _).symm)

theorem binaryCost (n r : ℤ) :
    2*r*(n-r) - (n*(n-1) - (n-r)*(n-r-1)) = -r*(r-1) := by ring

end Reflection

end EllipticRank.Tail
