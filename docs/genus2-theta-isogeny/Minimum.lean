import Std

namespace ThetaMinimum

/-- Local minima under the adjacent real-unit moves satisfy the trace bound. -/
theorem reduceTrace (x y d : Nat) (hmove : x + 132*y ≤ 23*x)
    (hnorm : x*x = d + 33*(y*y)) : x*x ≤ 12*d := by
  have h : 6*y ≤ x := by omega
  have hsq := Nat.mul_le_mul h h
  rw [show 6*y*(6*y) = 36*(y*y) by rw [Nat.mul_mul_mul_comm]] at hsq
  omega

def casesXY (x y d : Nat) : Prop :=
  (d = 4 ∧ x = 2 ∧ y = 0) ∨ (d = 12 ∧ x = 12 ∧ y = 2) ∨
  (d = 16 ∧ x = 4 ∧ y = 0) ∨ (d = 16 ∧ x = 7 ∧ y = 1) ∨
  (d = 36 ∧ x = 6 ∧ y = 0)

instance (x y d : Nat) : Decidable (casesXY x y d) := by unfold casesXY; infer_instance

theorem smallNorm : ∀ i : Fin 21, ∀ j : Fin 4,
    let x := i.val
    let y := j.val
    let d := x*x - 33*(y*y)
    0 < d → d ≤ 36 → d % 4 = 0 → casesXY x y d := by decide

/-- Elliptic exclusions apply only up to degree fifteen. -/
def component (m : Nat) : Prop :=
  m > 15 ∨ m = 0 ∨ m = 5 ∨ m = 7 ∨ m = 11 ∨ m = 15

/-- Arithmetic lower bound conditional on the geometric constraints.
    y is the absolute value of the second coefficient, m ≤ n. -/
theorem minimum (d x y m n : Nat)
    (hd : 0 < d) (hu : d ≤ 36) (h4 : d % 4 = 0)
    (hnorm : x*x = d + 33*(y*y)) (hmove : x + 132*y ≤ 23*x)
    (hs : m+n = 2*x) (hord : m ≤ n) (hgap : (x-m)*(x-m) ≤ d)
    (hm : component m) (hn : component n) (h7 : ¬(m=7 ∧ n=7)) :
    d = 36 ∧ m = 5 ∧ n = 7 := by
  have hbound := reduceTrace x y d hmove hnorm
  have hx : x < 21 := by
    apply Classical.byContradiction
    intro h
    have le : 21 ≤ x := by omega
    have := Nat.mul_le_mul le le
    omega
  have hy : y < 4 := by omega
  have hc := smallNorm ⟨x,hx⟩ ⟨y,hy⟩
  have he : x*x-33*(y*y) = d := by omega
  dsimp at hc
  rw [he] at hc
  have hxy := hc hd hu h4
  have h6 : x-m ≤ 6 := by
    apply Classical.byContradiction
    intro h
    have le : 7 ≤ x-m := by omega
    have := Nat.mul_le_mul le le
    omega
  have h3 : d = 12 → x-m ≤ 3 := by
    intro h
    apply Classical.byContradiction
    intro hh
    have le : 4 ≤ x-m := by omega
    have := Nat.mul_le_mul le le
    omega
  unfold casesXY at hxy
  unfold component at hm hn
  omega

end ThetaMinimum
