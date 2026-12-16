import Std

namespace SignedDegree

variable {X : Type u}

/-- Final values for every orientation, including repeated occurrences. -/
def finals (plus minus : X → X → X) (start : X) : List X → List X
  | [] => [start]
  | x :: xs => finals plus minus (plus start x) xs ++
               finals plus minus (minus start x) xs

/-- Only the degrees at the ends of the full sign paths must agree.
No invariance of a partial sum is assumed. -/
theorem degree_sum (plus minus : X → X → X) (d : X → Nat)
    (parallelogram : ∀ a b, d (plus a b) + d (minus a b) = 2 * (d a + d b))
    (start : X) (xs : List X) (D : Nat)
    (uniform : ∀ y ∈ finals plus minus start xs, d y = D) :
    D = d start + (xs.map d).sum := by
  induction xs generalizing start with
  | nil =>
    rw [List.map_nil, List.sum_nil, Nat.add_zero]
    exact (uniform start List.mem_cons_self).symm
  | cons x xs ih =>
    rw [finals] at uniform
    have pos := ih (plus start x)
      (fun y hy => uniform y (List.mem_append.mpr (.inl hy)))
    have neg := ih (minus start x)
      (fun y hy => uniform y (List.mem_append.mpr (.inr hy)))
    rw [List.map_cons, List.sum_cons, ← Nat.add_assoc]
    apply Nat.mul_left_cancel (by decide : 0 < 2)
    calc
      2 * D = D + D := Nat.two_mul D
      _ = (d (plus start x) + (xs.map d).sum) +
          (d (minus start x) + (xs.map d).sum) := by
        exact (congrArg (fun y => y + D) pos).trans
          (congrArg (fun y => d (plus start x) + (xs.map d).sum + y) neg)
      _ = (d (plus start x) + d (minus start x)) +
          ((xs.map d).sum + (xs.map d).sum) := Nat.add_add_add_comm _ _ _ _
      _ = 2 * (d start + d x + (xs.map d).sum) := by
        rw [parallelogram, ← Nat.two_mul, Nat.mul_add 2 (d start + d x)]

private theorem leaf_sum (d weight : X → Nat) (sheets : Nat) (xs : List X)
    (leaf : ∀ x ∈ xs, 2 * d x = sheets * (weight x)^2) :
    2 * (xs.map d).sum = sheets * (xs.map (fun x => (weight x)^2)).sum := by
  induction xs with
  | nil => rw [List.map_nil, List.map_nil, List.sum_nil, Nat.mul_zero, Nat.mul_zero]
  | cons x xs ih =>
    have tail := ih (fun y hy => leaf y (List.mem_cons_of_mem x hy))
    rw [List.map_cons, List.map_cons, List.sum_cons, List.sum_cons,
      Nat.mul_add, Nat.mul_add sheets, leaf x List.mem_cons_self, tail]

/-- Weighted leaves at a degree-zero start. Doubling avoids natural division. -/
theorem weighted (plus minus : X → X → X) (d weight : X → Nat)
    (parallelogram : ∀ a b, d (plus a b) + d (minus a b) = 2 * (d a + d b))
    (start : X) (xs : List X) (D sheets : Nat)
    (uniform : ∀ y ∈ finals plus minus start xs, d y = D)
    (leaf : ∀ x ∈ xs, 2 * d x = sheets * (weight x)^2)
    (initial : d start = 0) :
    2 * D = sheets * (xs.map (fun x => (weight x)^2)).sum := by
  rw [degree_sum plus minus d parallelogram start xs D uniform, initial, Nat.zero_add]
  exact leaf_sum d weight sheets xs leaf

#print axioms degree_sum
#print axioms weighted

end SignedDegree

namespace FiberBound

/-- I and Z count moving branches. T is additional vanishing at zero,
not another collection of branches. X is the surviving count. -/
theorem exterior {U B E C I Z T X D : Nat}
    (inf : U ≤ 2*I+C) (zero : B ≤ Z+C) (extra : E ≤ T+C)
    (divisor : X+I+Z+T ≤ D) :
    2*X+U+2*B+2*E ≤ 2*D+5*C := by omega

variable {α : Type u} {β : Type v}

/-- Row-wise linearity of the doubled inequality. -/
theorem sumPairs {xs : List α} {U B E C X V : α → Nat}
    (bound : ∀ i ∈ xs, 2*X i + U i + 2*B i + 2*E i ≤ V i + 5*C i) :
    2*(xs.map X).sum + (xs.map U).sum + 2*(xs.map B).sum + 2*(xs.map E).sum ≤
      (xs.map V).sum + 5*(xs.map C).sum := by
  induction xs with
  | nil => simp
  | cons i xs ih =>
    have hd := bound i List.mem_cons_self
    have tl := ih fun j hj => bound j (List.mem_cons_of_mem _ hj)
    simp only [List.map_cons, List.sum_cons]
    omega

def grid (xs : List α) (ys : List β) (A : α → β → Nat) :=
  (xs.map (fun i => (ys.map (A i)).sum)).sum

theorem productBound {xs : List α} {ys : List β} {U B E C X V : α → β → Nat}
    (bound : ∀ i ∈ xs, ∀ j ∈ ys, 2*X i j+U i j+2*B i j+2*E i j ≤ V i j+5*C i j) :
    2*grid xs ys X + grid xs ys U + 2*grid xs ys B + 2*grid xs ys E ≤
      grid xs ys V + 5*grid xs ys C :=
  sumPairs (xs:=xs) (U:=fun i => (ys.map (U i)).sum) (B:=fun i => (ys.map (B i)).sum)
    (E:=fun i => (ys.map (E i)).sum) (C:=fun i => (ys.map (C i)).sum)
    (X:=fun i => (ys.map (X i)).sum) (V:=fun i => (ys.map (V i)).sum)
    (fun i hi => sumPairs (bound i hi))

private theorem linear (xs : List α) (s g : α → Nat) (a b : Nat) :
    (xs.map (fun i => s i * (a+b*g i))).sum =
      (xs.map s).sum*a + (xs.map (fun i => s i*g i)).sum*b := by
  induction xs with
  | nil => simp
  | cons i xs ih =>
    rw [List.map_cons, List.sum_cons, ih]
    simp only [List.map_cons, List.sum_cons]
    grind

theorem sheets (xs : List α) (s : α → Nat) :
    grid xs xs (fun i j => s i*s j) = (xs.map s).sum ^ 2 := by
  have scale (a : Nat) : (xs.map (fun j => a*s j)).sum = (xs.map s).sum*a := by
    simpa [Nat.mul_comm] using linear xs s (fun _ => 0) a 0
  unfold grid
  simp only [scale]
  rw [Nat.pow_two]

theorem totalDegree (xs : List α) (s g : α → Nat) :
    grid xs xs (fun i j => s i*s j*(g i+g j)) =
      2*(xs.map s).sum*(xs.map (fun i => s i*g i)).sum := by
  have row (i : α) :
      (xs.map (fun j => s i*s j*(g i+g j))).sum =
        s i*((xs.map (fun j => s j*g j)).sum+(xs.map s).sum*g i) := by
    have eq : (fun j => s i*s j*(g i+g j)) = (fun j => s j*(s i*g i+s i*g j)) := by
      funext j; grind
    rw [eq, linear]
    grind
  unfold grid
  simp only [row]
  rw [linear]
  grind

/-- Sum the local bounds over two ordered halves of the same shape.
U is represented by s i*s j. The square weight of the leaves is g i+g j. -/
theorem aggregate {xs : List α} {s g : α → Nat} {B E C I Z T X D : α → α → Nat}
    (inf : ∀ i ∈ xs, ∀ j ∈ xs, s i*s j ≤ 2*I i j + C i j)
    (zero : ∀ i ∈ xs, ∀ j ∈ xs, B i j ≤ Z i j+C i j)
    (extra : ∀ i ∈ xs, ∀ j ∈ xs, E i j ≤ T i j+C i j)
    (divisor : ∀ i ∈ xs, ∀ j ∈ xs, X i j+I i j+Z i j+T i j ≤ D i j)
    (family : ∀ i ∈ xs, ∀ j ∈ xs,
      ∃ (Y : Type v) (plus minus : Y → Y → Y) (d weight : Y → Nat)
        (start : Y) (leaves : List Y),
        (∀ a b, d (plus a b) + d (minus a b) = 2*(d a+d b)) ∧
        (∀ y ∈ SignedDegree.finals plus minus start leaves, d y = D i j) ∧
        (∀ y ∈ leaves, 2*d y = (s i*s j)*(weight y)^2) ∧
        d start = 0 ∧ (leaves.map (fun y => (weight y)^2)).sum = g i+g j) :
    2*grid xs xs X + (xs.map s).sum^2 + 2*grid xs xs B + 2*grid xs xs E ≤
      2*(xs.map s).sum*(xs.map (fun i => s i*g i)).sum + 5*grid xs xs C := by
  rw [← sheets, ← totalDegree]
  apply productBound
  intro i hi j hj
  obtain ⟨Y,plus,minus,d,w,start,leaves,law,uniform,leaf,initial,square⟩ := family i hi j hj
  have degrees := SignedDegree.weighted plus minus d w law start leaves (D i j) (s i*s j)
    uniform leaf initial
  rw [square] at degrees
  rw [← degrees]
  exact exterior (inf i hi j hj) (zero i hi j hj) (extra i hi j hj) (divisor i hi j hj)

/-- The mixed four-label example has four constant orientations. -/
theorem mixed : 24 + 6 + 2 + 0 = 32 ∧
    2*24 + 16 + 2*6 + 2*4 = 2*32 + 5*4 ∧ 32 < 24+8+6 := by decide

theorem ceiling {x f g b e c n : Nat}
    (h : 2*x+f^2+2*b+2*e ≤ 2*f*g+5*c)
    (cert : 2*f*g+5*c ≤ 2*n+f^2+2*b+2*e) : x ≤ n := by omega

/-- The five combinatorial counts are external inputs in this specialization. -/
theorem p61 {x : Nat}
    (h : 2*x + 287455245334065600960^2 +
      2*17245283381799699868965476609842869638400 +
      2*14941329299480794196847329186702681760 ≤
      2*287455245334065600960*2025973262878574829120 +
      5*1430674605549708521694720) :
    x ≤ 523801157574885009535641136061160863411040 :=
  ceiling h (by decide +kernel)

#print axioms exterior
#print axioms sumPairs
#print axioms productBound
#print axioms sheets
#print axioms totalDegree
#print axioms aggregate
#print axioms mixed
#print axioms ceiling
#print axioms p61
end FiberBound
