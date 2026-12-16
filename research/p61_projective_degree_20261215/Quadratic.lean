import Std
open Lean.Grind

namespace BinarySum
variable {R : Type u} [CommRing R]

def cubic (a b x : R) := x^3+a*x+b
def middle (a b x y : R) := (x*y+a)*(x+y)+2*b
def last (a b x y : R) := (x*y-a)^2-4*b*(x+y)

/-- Clear the chord denominator without cancelling at coincident inputs. -/
theorem chord (a b x y u v : R) (hu : u^2 = cubic a b x) (hv : v^2 = cubic a b y) :
    (u-v)^2-(x+y)*(x-y)^2 = middle a b x y - 2*u*v := by
  unfold cubic at hu hv
  unfold middle
  grind

theorem norm (a b x y : R) :
    middle a b x y ^ 2 - 4*cubic a b x*cubic a b y = (x-y)^2*last a b x y := by
  unfold middle cubic last
  grind

theorem pair (a b x y u v X Z : R) (hu : u^2 = cubic a b x) (hv : v^2 = cubic a b y) :
    (x-y)^2 * ((x-y)^2*X^2 - 2*middle a b x y*X*Z + last a b x y*Z^2) =
    ((x-y)^2*X-(middle a b x y-2*u*v)*Z) *
    ((x-y)^2*X-(middle a b x y+2*u*v)*Z) := by
  have h := norm a b x y
  rw [← hu, ← hv] at h
  grind

theorem diagonal (a b x : R) :
    2*middle a b x x = 4*cubic a b x ∧
    last a b x x = (3*x^2+a)^2 - 8*x*cubic a b x := by
  unfold middle last cubic
  constructor <;> grind

variable {K : Type u} [Field K]

/-- The normalized finite charts. No hypothesis of distinctness. -/
theorem regular (a b x y : K) (odd : (4:K) ≠ 0)
    (simple : ∀ t, cubic a b t = 0 → 3*t^2+a ≠ 0) :
    ¬ ((x-y)^2 = 0 ∧ 2*middle a b x y = 0 ∧ last a b x y = 0) := by
  rintro ⟨hd,hm,hl⟩
  have he := Field.of_pow_eq_zero _ _ hd
  have eq : x = y := by grind
  subst y
  rw [(diagonal a b x).1] at hm
  have zero := (Field.of_mul_eq_zero hm).resolve_left odd
  rw [(diagonal a b x).2,zero] at hl
  exact simple x zero (Field.of_pow_eq_zero _ 2 (by grind))

/-- One input is (1:0), and the other is (u:v). This includes (1:0) twice. -/
theorem axis (u v X Z : R) :
    v^2*X^2-2*u*v*X*Z+u^2*Z^2 = (v*X-u*Z)^2 := by grind

theorem axisRegular (u v : K) (h : u ≠ 0 ∨ v ≠ 0) :
    ¬ (v^2 = 0 ∧ u^2 = 0) := by
  rintro ⟨hv,hu⟩
  exact h.elim (fun q => q (Field.of_pow_eq_zero _ _ hu))
    (fun q => q (Field.of_pow_eq_zero _ _ hv))

/-- If two monic scaled cubics have the same coefficients, their labels agree.
Here u and v are the reciprocals of the two nonzero labels. -/
theorem distinct (a b u v : K) (ha : a ≠ 0) (hb : b ≠ 0) (hu : u ≠ 0)
    (h₂ : a*u^2 = a*v^2) (h₃ : b*u^3 = b*v^3) : u = v := by
  have s := (Field.of_mul_eq_zero (a:=a) (b:=u^2-v^2) (by grind)).resolve_left ha
  have t := (Field.of_mul_eq_zero (a:=b) (b:=u^3-v^3) (by grind)).resolve_left hb
  have e : u^2*(u-v) = 0 := by grind
  have := (Field.of_mul_eq_zero e).resolve_left (fun q => hu (Field.of_pow_eq_zero _ _ q))
  grind

#print axioms distinct
#print axioms chord
#print axioms norm
#print axioms pair
#print axioms diagonal
#print axioms regular
#print axioms axis
#print axioms axisRegular
end BinarySum
