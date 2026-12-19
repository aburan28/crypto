import Mathlib.Algebra.Field.ZMod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

namespace EllipticRank.Polar

abbrev F := ZMod 2
abbrev R := ZMod 8

theorem mixed (x a c u v : R) :
    (1-2*u)*(1-2*v)*(x+2*a+2*c) - (1-2*u)*(x+2*a) -
    (1-2*v)*(x+2*c) + x = 4*(u*c+v*a+u*v*x) := by
  apply sub_eq_zero.mp
  calc
    _ = 8*(u*v*(a+c)-u*c-v*a) := by ring
    _ = 0 := by rw [show (8:R)=0 by decide, zero_mul]

theorem swapCup (u U a b A D : F) :
    (A+D+u*b)+(u+U)*(a+b) = A+u*a+(D+U*b)+U*a := by
  have two : (2:F)=0 := by decide
  linear_combination (u*b) * two

-- All letters at later arguments have been transported to the first fiber.
theorem primitive (u U v C D a A b B : F) :
    ((u+U)*(C+D+v*a)+u*C+U*D)*b +
      (v*a*B+C*U*b) + v*((A+U*a)*b+a*B) =
    (u*D+v*A+u*v*a)*b := by
  have two : (2:F)=0 := by decide
  linear_combination (u*C*b+U*D*b+U*v*a*b+C*U*b+v*a*B) * two

theorem localTerm (u v x X Y y b B h : F) :
    (u*(v*x+y+Y)+u*v*x+u*y+v*X)*b + (v*x+y+Y)*B + v*h =
    v*(h+x*B+X*b) + ((y+Y)*B+Y*u*b) := by
  have two : (2:F)=0 := by decide
  linear_combination (u*v*x*b+u*y*b) * two

theorem localPrimitive (x u X Y b B : F) :
    (x+Y)*B + x*B + x*u*b + X*b =
    Y*B + (X+u*x)*b := by
  have two : (2:F)=0 := by decide
  linear_combination (x*B) * two

theorem displacement (p q r s t z : F)
    (h : p+q=r) (k : s+t=z) :
    (p+s)+(q+t)=r+z := by rw [← h, ← k]; ring

theorem jump (s r t p q x y : F)
    (h : s+r=t+p*y+x*(q+y)) :
    s+r=t+p*y+x*q+x*y := by rw [h]; ring

theorem rectangle (p q x y : F) :
    p+(p+x)+(p+y)+(p+x+y+q) = q := by
  have two : (2:F)=0 := by decide
  linear_combination (2*p+x+y) * two

theorem notConstant (f : Bool → Bool → F)
    (h : f false false + f true false + f false true + f true true = 1) :
    ¬ ∃ c, ∀ i j, f i j=c := by
  rintro ⟨c,hc⟩
  simp only [hc] at h
  have hz : c+c+c+c=0 := by
    have two : (2:F)=0 := by decide
    linear_combination (2*c) * two
  rw [hz] at h
  exact zero_ne_one h

theorem thresholds (n a b c : ℚ)
    (hn : 0 ≤ n)
    (h : n*b^2 ≤ c) (h' : n*a^2 ≤ c) :
    n*(b^2-a^2)^2 ≤ 4*c*(b-a)^2 := by
  have h1 : n*(a+b)^2 ≤ 4*c := by
    nlinarith [mul_nonneg hn (sq_nonneg (a-b))]
  calc
    _ = n*(a+b)^2*(b-a)^2 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right h1 (sq_nonneg _)

theorem fractions :
    (1:ℚ)/2 + (1/2)*(1/2) = 3/4 ∧
    (1:ℚ)/4*2=1/2 := by norm_num

end EllipticRank.Polar
