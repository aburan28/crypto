import Std

/-! Label cancellation and the two one-sided charges at positive scale.
All equalities involving roots are given after clearing denominators. -/
namespace LayerLoss
open Std Lean.Grind OrderedRing
variable {R I : Type} [CommRing R]

/-- A,B are normalized sums on one label, T the label root.
This includes the absent label with A = B = T = 0. -/
theorem label_balance {U A B T p r : R}
    (root : T = (1-U)*A + U*B)
    (face : p = (1-U)*A*T) (light : r = U*B*T) :
    p-r = (1-U)*(1-U)*(A*A) - U*U*(B*B) := by
  rw [face, light, root]
  grind

def sumRows (f : I → R) : List I → R
  | [] => 0
  | i :: is => f i + sumRows f is

theorem horizontal (is : List I) (U : R) (A B T p r : I → R)
    (root : ∀ i, T i = (1-U)*A i + U*B i)
    (face : ∀ i, p i = (1-U)*A i*T i)
    (light : ∀ i, r i = U*B i*T i) :
    sumRows p is - sumRows r is =
      (1-U)*(1-U)*sumRows (fun i => A i*A i) is -
        U*U*sumRows (fun i => B i*B i) is := by
  induction is with
  | nil => simp only [sumRows]; grind
  | cons i is ih =>
    have := label_balance (root i) (face i) (light i)
    simp only [sumRows]
    grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem square_nn (x : R) : 0 ≤ x*x := by
  by_cases hx : 0 ≤ x
  · exact mul_nonneg hx hx
  · have h : x ≤ 0 := by grind
    exact mul_nonneg_of_nonpos_of_nonpos h h

theorem energy_nn (is : List I) (B : I → R) :
    0 ≤ sumRows (fun i => B i*B i) is := by
  induction is with
  | nil => simp only [sumRows]; grind
  | cons i is ih =>
    have := square_nn (B i)
    simp only [sumRows]
    grind

/-- The cross total C is counted once by each layer. -/
theorem aggregate (is : List I) (A B T p r : I → R) {C U a : R}
    (root : ∀ i, T i = (1-U)*A i + U*B i)
    (face : ∀ i, p i = (1-U)*A i*T i)
    (light : ∀ i, r i = U*B i*T i)
    (heavyRows : sumRows p is + C = 1-U)
    (lightRows : sumRows r is + C = U)
    (pos : 0 < 1-U) (odds : a*(1-U) = U) :
    1 - sumRows (fun i => A i*A i) is =
      a*a*(1 - sumRows (fun i => B i*B i) is) := by
  have h := horizontal is U A B T p r root face light
  have v := mul_pos pos pos
  have eq : (1-U)*(1-U)*(1 - sumRows (fun i => A i*A i) is) =
      (1-U)*(1-U)*(a*a*(1 - sumRows (fun i => B i*B i) is)) := by
    have regroup : ∀ z : R, (1-U)*(1-U)*(a*a*z) = U*U*z := by
      intro z
      have e : (1-U)*(1-U)*(a*a*z) = (a*(1-U))*(a*(1-U))*z := by grind
      rw [e, odds]
    rw [regroup]
    grind
  apply Std.le_antisymm
  · apply Classical.byContradiction
    intro hlt
    have := mul_lt_mul_of_pos_left (Std.not_le.mp hlt) v
    grind
  · apply Classical.byContradiction
    intro hlt
    have := mul_lt_mul_of_pos_left (Std.not_le.mp hlt) v
    grind

theorem face_budget (is : List I) (A B T p r : I → R) {C U a : R}
    (root : ∀ i, T i = (1-U)*A i + U*B i)
    (face : ∀ i, p i = (1-U)*A i*T i)
    (light : ∀ i, r i = U*B i*T i)
    (heavyRows : sumRows p is + C = 1-U)
    (lightRows : sumRows r is + C = U)
    (pos : 0 < 1-U) (odds : a*(1-U) = U) :
    1 - sumRows (fun i => A i*A i) is ≤ a*a := by
  rw [aggregate is A B T p r root face light heavyRows lightRows pos odds]
  have := mul_nonneg (square_nn a) (energy_nn is B)
  grind

theorem heavy_loss {a h F G : R} (scale : 0 ≤ a) (nonneg : 0 ≤ G)
    (balance : F+a*G = (1+a)*h) : 0 ≤ h-F+a*h := by
  have := mul_nonneg scale nonneg
  grind

/-- Set z = 0 for the same site. Otherwise z is the shared off-diagonal cost. -/
theorem contact {x y z H : R} (row : x*x+z ≤ H) (other : y*y+z ≤ H) :
    x*y+z ≤ H := by
  have := square_nn (x-y)
  grind

theorem light_average (is : List I) (l y z : I → R) {x H : R}
    (nn : ∀ i, 0 ≤ l i) (row : ∀ i, x*x+z i ≤ H)
    (other : ∀ i, y i*y i+z i ≤ H) :
    sumRows (fun i => l i*(x*y i+z i)) is ≤ H*sumRows l is := by
  induction is with
  | nil => simp only [sumRows]; grind
  | cons i is ih =>
    have := mul_le_mul_of_nonneg_left (contact (row i) (other i)) (nn i)
    simp only [sumRows]
    grind

theorem light_loss (is : List I) (l y z : I → R) {x H a m F G : R}
    (nn : ∀ i, 0 ≤ l i) (unit : sumRows l is = 1)
    (row : ∀ i, x*x+z i ≤ H) (other : ∀ i, y i*y i+z i ≤ H)
    (mass : 0 ≤ m) (scale : 0 ≤ a) (budget : H ≤ 2)
    (output : G = m*sumRows (fun i => l i*(x*y i+z i)) is)
    (balance : F+a*G = (1+a)*m) : m-F ≤ a*m := by
  have h := light_average is l y z nn row other
  rw [unit] at h
  have g := mul_le_mul_of_nonneg_left h mass
  have hm := mul_le_mul_of_nonneg_left budget mass
  have := mul_le_mul_of_nonneg_left (show G ≤ 2*m by grind) scale
  grind

/- Rows of a table of root contributions, indexed by label in the
second coordinate. Zero entries can pad any missing incidence. -/
variable {J : Type}

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem sum_add (is : List I) (f g : I → R) :
    sumRows (fun i => f i + g i) is = sumRows f is + sumRows g is := by
  induction is <;> simp only [sumRows, *] <;> grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem sum_scale (is : List I) (f : I → R) (t : R) :
    sumRows (fun i => f i*t) is = sumRows f is*t := by
  induction is <;> simp only [sumRows, *] <;> grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem grouped (is : List I) (js : List J) (b : I → J → R) (A : J → R) :
    sumRows (fun i => sumRows (fun j => b i j*A j) js) is =
    sumRows (fun j => sumRows (fun i => b i j) is*A j) js := by
  induction is with
  | nil =>
    simp only [sumRows, Semiring.zero_mul]
    induction js with
    | nil => rfl
    | cons j js ih => simp only [sumRows]; grind
  | cons i is ih =>
    have distrib : ∀ x y z : R, (x+y)*z = x*z+y*z := by intros; grind
    simp only [sumRows, distrib, sum_add, ih]

theorem row_budget (is : List I) (js : List J) (b : I → J → R)
    (A B T p r : J → R) {C U a : R}
    (labels : ∀ j, sumRows (fun i => b i j) is = A j)
    (root : ∀ j, T j = (1-U)*A j + U*B j)
    (face : ∀ j, p j = (1-U)*A j*T j)
    (light : ∀ j, r j = U*B j*T j)
    (heavyRows : sumRows p js + C = 1-U)
    (lightRows : sumRows r js + C = U)
    (pos : 0 < 1-U) (odds : a*(1-U) = U) :
    1 - sumRows (fun i => sumRows (fun j => b i j*A j) js) is ≤ a*a := by
  rw [grouped]
  simp only [labels]
  exact face_budget js A B T p r root face light heavyRows lightRows pos odds

/- Normalized row identity from horizontal roots and the two cross credits.
For a face row put X = 0, for a light row put Y = 0. -/
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem row_mix (js : List J) (b A B T : J → R) {U X Y m a : R}
    (root : ∀ j, T j = (1-U)*A j + U*B j)
    (row : m = sumRows (fun j => b j*T j) js + (1-U)*X + U*Y)
    (odds : a*(1-U) = U) :
    (sumRows (fun j => b j*A j) js + X) +
      a*(sumRows (fun j => b j*B j) js + Y) = (1+a)*m := by
  have e : (fun j => b j*T j) =
      (fun j => (b j*A j)*(1-U)+(b j*B j)*U) := by
    funext j
    rw [root]
    grind
  rw [e, sum_add, sum_scale, sum_scale] at row
  generalize sumRows (fun j => b j*A j) js = f at row ⊢
  generalize sumRows (fun j => b j*B j) js = g at row ⊢
  grind

end LayerLoss

namespace CubeIncidence

def step (i j : Nat) : Int × Int × Int :=
  let bit := fun k v : Nat => Int.ofNat (v / 2^k % 2)
  (bit 0 j - bit 0 i, bit 1 j - bit 1 i, bit 2 j - bit 2 i)

def lightPairs : List (Nat × Nat) := [(4,5),(4,6),(5,6)]
def face := List.range 4
def shifts := List.range 4

theorem unique_steps :
    (lightPairs.flatMap fun (u,v) => [step u v, step v u]).Nodup := by decide +kernel

/-- Compare the native bit test with full enumeration of directed
differences. Keep the order of the five links in the checker. -/
def links (s : Nat) := lightPairs.flatMap fun (u,v) =>
  face.filterMap fun i =>
    let d := u ^^^ v
    if (i ^^^ s ^^^ u) &&& d == 0 then some (i,i ^^^ d,u,v) else none

def enumLinks (s : Nat) (cross : Bool) := lightPairs.flatMap fun (u,v) =>
  face.flatMap fun i => face.filterMap fun j =>
    let a := i ^^^ s
    let b := j ^^^ s
    let same := if cross then step a u == step b v else step a b == step u v
    if same then some (i,j,u,v) else none

set_option maxRecDepth 4096 in
theorem all_links : shifts.all (fun s => links s == enumLinks s false &&
    links s == enumLinks s true && (links s).length == 5) = true := by decide +kernel

/-- Slot layout in check.cpp, enumerated on the canonical half of
the symmetric table. -/
def slots : List Nat :=
  let loops := (List.range 7).flatMap fun i =>
    ((List.range 7).drop i).map fun j => 1+i*(13-i)/2+j
  let heavy := face.flatMap fun i =>
    (face.drop (i+1)).map fun j => 28+i*(5-i)/2+j
  let light := lightPairs.map fun (i,j) => i+j+30
  let cross := face.flatMap fun i => [4,5,6].map fun j => 49+3*i+j-4
  loops ++ heavy ++ light ++ [42,43] ++ (List.range 5).map (44+·) ++
    cross ++ (List.range 5).map (61+·)

theorem slot_layout : slots = (List.range 34).map (1+·) ++ (List.range 27).map (39+·) := by decide +kernel

end CubeIncidence
