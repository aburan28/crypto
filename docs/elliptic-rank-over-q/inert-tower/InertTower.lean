import Mathlib.Algebra.Field.ZMod
import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

namespace EllipticRank.InertTower

abbrev F := ZMod 2

section Norm
variable {A B : Type} [AddCommGroup A] [AddCommGroup B]

theorem sameReduction (m : ℕ) (x y : A)
    (h : m • x = m • y) (hy : (2*m) • y = 0) :
    m • (x+y) = 0 ∧ m • (x-y) = 0 := by
  rw [smul_add, smul_sub, h, sub_self, ← two_nsmul, ← mul_smul]
  exact ⟨hy,rfl⟩

theorem pushPull (x y : A) :
    (x+y)+(x-y)=2 • x ∧ (x+y)-(x-y)=2 • y := by
  simp only [two_nsmul]
  constructor <;> abel

theorem reducedNorm (n : B →+ A) (t : ℕ) (w : B) (x : A)
    (h : n w=2 • x) : n (t • w)=(t*2) • x := by
  rw [map_nsmul, h, mul_smul]

theorem orthogonal (P : A →+ A →+ B) (x z : A) (hz : 2 • z=0) :
    P (2 • x) z = 0 := by
  rw [map_nsmul, AddMonoidHom.nsmul_apply, ← map_nsmul, hz, map_zero]

theorem scalePair (P : A →+ A →+ B) (x y : A) (t : ℕ) :
    P (2 • x) (t • y) = P x ((2*t) • y) := by
  rw [map_nsmul P, AddMonoidHom.nsmul_apply, ← map_nsmul, mul_smul]

theorem independent (P : B →+ B →+ F) (n : B →+ A)
    (x x' y y' : B) (hx : n x = n x') (hy : n y = n y')
    (hleft : ∀ z, n z=0 → P z y=0)
    (hright : ∀ z, n z=0 → P x' z=0) :
    P x y = P x' y' := by
  have h := hleft (x-x') (by rw [map_sub,hx,sub_self])
  have k := hright (y-y') (by rw [map_sub,hy,sub_self])
  rw [map_sub, AddMonoidHom.sub_apply, sub_eq_zero] at h
  rw [map_sub, sub_eq_zero] at k
  exact h.trans k

theorem projectedKernel (P : A →+ A →+ F) (n : B →+ A)
    (x z : B) (hz : n z = 0) : P (n x) (n z)=0 := by rw [hz,map_zero]

theorem commutator (x y : A) (t : A →+ A) :
    x + t y - x - y = t y - y := by abel

theorem simultaneous (P : B →+ B →+ F) (n : B →+ A)
    (x y u v : B) (hu : n u=0) (hv : n v=0)
    (h : ∀ z, n z=0 → P x z=0) (k : ∀ z, n z=0 → P z y=0) :
    P (x+u) (y+v) = P x y + P u v := by
  rw [map_add P, AddMonoidHom.add_apply, map_add, map_add, h v hv, k u hu,
    add_zero, zero_add]

end Norm

theorem shift (a b c d : F) :
    (a+b)*(c+d) = a*c + a*d + b*c + b*d := by ring

theorem toggle (a b c d : F) :
    a*c + b*d + b*c + a*d = (a+b)*(c+d) := by ring

theorem central (x y z w p q : F)
    (h : p + q = x*w + y*z) : p = q + x*w + y*z := by
  calc
    p = p+q+q := by rw [add_assoc, ← two_mul, show (2:F)=0 by decide, zero_mul, add_zero]
    _ = _ := by rw [h]; ring

theorem interval (n s t M : ℚ)
    (hn : 0 ≤ n) (hs : n*s^2≤M) (ht : n*t^2≤M) :
    n*(s^2-t^2)^2 ≤ 4*M*(s-t)^2 := by
  have h : n*(s+t)^2 ≤ 4*M := by
    nlinarith [mul_nonneg hn (sq_nonneg (s-t))]
  calc
    _ = n*(s+t)^2*(s-t)^2 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right h (sq_nonneg _)

theorem parityStep (n r : ℕ) (h : r≤n) (ha : (n-r)%2=0)
    (hd : r≠n) : r+2≤n := by omega

theorem plane (p : ℕ → ℚ) (base : p 0=1)
    (step : ∀ i, p (i+1)=p i/2) (m : ℕ) : p m=(1/2)^m := by
  induction m with
  | zero => rw [base,pow_zero]
  | succ i ih => rw [step,ih,pow_succ]; ring

end EllipticRank.InertTower
