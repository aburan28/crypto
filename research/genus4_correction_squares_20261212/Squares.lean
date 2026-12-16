import Init
namespace Squares
set_option maxHeartbeats 1000000

-- Binary coordinates apply to the stabilizer S, not to all shears.
abbrev V (I : Type) := I → Bool
variable {I : Type}
def add (x y : V I) : V I := fun i => xor (x i) (y i)
def boundary (a : V I → V I) (x : V I) := add x (a x)
def target (a : V I → V I) (u x : V I) := add u (boundary a x)

theorem shift (u v w : V I) : add u v = w ↔ v = add u w := by
  constructor
  · rintro rfl
    funext i
    simp [add]
  · rintro rfl
    funext i
    simp [add]

-- Translate by the target u of any one solution.
theorem criterion (a : V I → V I) (u t : V I) :
    (∃ x, target a u x = t) ↔ (∃ x, boundary a x = add u t) := by
  simp only [target, shift u _ t]

variable (a : V I → V I)
variable (linear : ∀ x y, a (add x y) = add (a x) (a y))
variable (invol : ∀ x, a (a x) = x)

include linear in
theorem boundaryAdd (x y : V I) :
    boundary a (add x y) = add (boundary a x) (boundary a y) := by
  unfold boundary
  rw [linear]
  funext i
  simp only [add]
  cases x i <;> cases y i <;> cases a x i <;> cases a y i <;> rfl

include linear invol in
theorem imageFixed (x : V I) : a (boundary a x) = boundary a x := by
  unfold boundary
  rw [linear, invol]
  funext i
  simp only [add]
  cases x i <;> cases a x i <;> rfl

-- Two roots have the same square precisely for a fixed difference.
include linear in
theorem fiber (u x y : V I) : target a u x = target a u y ↔
    a (add x y) = add x y := by
  rw [linear]
  constructor
  · intro e
    funext i
    have h := congrFun e i
    simp only [target, boundary, add] at h ⊢
    cases hx : x i <;> cases hy : y i <;>
      cases ha : a x i <;> cases hb : a y i <;> cases hu : u i <;> simp_all
  · intro e
    funext i
    have h := congrFun e i
    simp only [target, boundary, add] at h ⊢
    cases hx : x i <;> cases hy : y i <;>
      cases ha : a x i <;> cases hb : a y i <;> cases hu : u i <;> simp_all

include linear invol in
theorem descends (u x s : V I) :
    target a u (add x (boundary a s)) = target a u x := by
  rw [fiber a linear]
  have cancel : add (add x (boundary a s)) x = boundary a s := by
    funext i
    simp only [add]
    cases x i <;> cases boundary a s i <;> rfl
  rw [cancel, imageFixed a linear invol]

-- Mod-four calculations for the separating functional. In the
-- second case p1 maps to p1 + p3, and p3 is fixed and short.
theorem firstSigned (x : Nat) : (x + 3*3*x)%4 = (2*x)%4 := by omega
theorem firstPlusThird (x y z w : Nat) (shortY : (2*y)%4=0)
    (shortW : (2*w)%4=0) :
    (x + (x+y+z+w) + y + (y+w))%4 = (2*x+y+z)%4 := by omega
theorem counts :
    128*16 + 128*8 + 1024 + 1536*4 = 10240 ∧
    425984 - 10240 = 415744 ∧
    128*4 + 128*16 + 1024*64 + 1536*4 = 74240 ∧
    512 + 73728 + 40448 = 114688 ∧
    512 + 114176 + 311296 = 425984 ∧
    114688 - 10240 = 104448 := by decide +kernel
end Squares
#print axioms Squares.shift
#print axioms Squares.criterion
#print axioms Squares.boundaryAdd
#print axioms Squares.imageFixed
#print axioms Squares.fiber
#print axioms Squares.descends
#print axioms Squares.firstSigned
#print axioms Squares.firstPlusThird
#print axioms Squares.counts
