import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.LinearAlgebra.LinearIndependent.Lemmas

namespace EllipticRank.Neighbor

def X (n x : ℚ) := x + 2*n^2/(x-n)
def Y (n x y : ℚ) := y*(1-2*n^2/(x-n)^2)
def U (n t : ℚ) := (t+n^2/(t+2*n))/4
def V (n t z : ℚ) := z*(1-n^2/(t+2*n)^2)/8

theorem forward {n x y : ℚ} (h : y^2 = x^3-n^2*x) (e : x-n ≠ 0) :
    Y n x y ^ 2 = X n x ^ 3 - 11*n^2*X n x - 14*n^3 := by
  unfold X Y
  rw [mul_pow,h]
  field_simp
  ring

theorem reverse {n t z : ℚ} (h : z^2 = t^3-11*n^2*t-14*n^3) (e : t+2*n ≠ 0) :
    V n t z ^ 2 = U n t ^ 3 - n^2*U n t := by
  unfold U V
  have e2 : t + n*2 ≠ 0 := by rwa [mul_comm n]
  field_simp [e,e2]
  rw [h]
  ring

theorem denom {n x : ℚ} (e : x-n ≠ 0) :
    (X n x + 2*n)*(x-n) = x*(x+n) := by
  unfold X
  field_simp
  ring

theorem composite {n x y : ℚ} (h : y^2 = x^3-n^2*x) (hy : y ≠ 0) :
    U n (X n x) = ((x^2+n^2)/(2*y))^2 := by
  have a : x*(x+n)*(x-n) ≠ 0 := by
    rw [show x*(x+n)*(x-n) = y^2 by rw [h]; ring]
    exact pow_ne_zero _ hy
  obtain ⟨b,c⟩ := mul_ne_zero_iff.mp a
  have d : X n x + 2*n ≠ 0 := by
    intro eq
    apply b
    rw [← denom c,eq,zero_mul]
  unfold U
  rw [div_pow, div_eq_div_iff (by norm_num) (pow_ne_zero 2 (mul_ne_zero (by norm_num) hy)),mul_pow,h]
  apply mul_left_cancel₀ d
  rw [← mul_assoc,mul_add,mul_div_cancel₀ _ d]
  unfold X
  field_simp [c]
  ring

variable {A B : Type*} [AddCommGroup A] [AddCommGroup B]

theorem transfer {ι : Type*} (f : A →+ B) (g : B →+ A)
    (comp : ∀ x, g (f x) = (2 : ℤ) • x)
    (p : ι → A) (hp : LinearIndependent ℤ p) :
    LinearIndependent ℤ (f ∘ p) := by
  rw [linearIndependent_iff'] at hp ⊢
  intro s w hw i hi
  have hh := congrArg g hw
  simp only [map_sum,map_zsmul,Function.comp_apply,comp,map_zero,smul_smul] at hh
  exact (mul_eq_zero.mp (hp s (fun j => w j * 2) hh i hi)).resolve_right (by decide)

theorem exponent (f : A →+ B) (g : B →+ A)
    (comp : ∀ x, g (f x) = (2 : ℕ) • x)
    (stop : ∀ y : B, (4 : ℕ) • y = 0 → (2 : ℕ) • y = 0)
    (k : ℕ) (x : A) (hx : (2^k : ℕ) • x = 0) : (4 : ℕ) • x = 0 := by
  have reduce : ∀ j : ℕ, ∀ y : B, (2^j : ℕ) • y = 0 → (2 : ℕ) • y = 0 := by
    intro j
    induction j with
    | zero => intro y h; simp at h; simp [h]
    | succ j ih =>
      intro y h
      apply stop
      rw [show 4 = 2 * (2 : ℕ) by decide,mul_smul]
      apply ih
      rw [← mul_smul,← pow_succ]
      exact h
  have eq := congrArg g (reduce k (f x) (by rw [← map_nsmul,hx,map_zero]))
  rw [map_nsmul,comp,map_zero,← mul_smul] at eq
  exact eq

end EllipticRank.Neighbor
