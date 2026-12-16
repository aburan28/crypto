import Fibers

namespace Projective

/-- The degree of the reduced multiplication map on the x-line.
The hypothesis is the binary quadratic product identity on degrees. -/
theorem multiples (e : Nat → Nat) (z : e 0 = 0) (o : e 1 = 1)
    (rec : ∀ n, e (n+2) + e n = 2*e (n+1)+2) (n : Nat) :
    e n = n^2 ∧ e (n+1) = (n+1)^2 := by
  induction n with
  | zero => exact ⟨z,o⟩
  | succ n ih =>
    refine ⟨ih.2, ?_⟩
    have eq := rec n
    rw [ih.1,ih.2] at eq
    have h : (n+2)^2 + n^2 = 2*(n+1)^2+2 := by grind
    exact Nat.add_right_cancel (eq.trans h.symm)

/-- Pairs are (degree in output coordinates, degree in the parameter).
Each resultant uses two rows of the previous form and d rows of the new one. -/
def step (p : Nat × Nat) (m : Nat) : Nat × Nat :=
  (2*p.1, 2*p.2 + p.1*(2*m^2))

theorem degrees (d g : Nat) (xs : List Nat) :
    xs.foldl step (d,d*g) =
    (d*2^xs.length, d*2^xs.length*(g+(xs.map (fun x => x^2)).sum)) := by
  induction xs generalizing d g with
  | nil => simp
  | cons m xs ih =>
    rw [List.foldl_cons, show step (d,d*g) m = (2*d, (2*d)*(g+m^2)) by
      unfold step; simp only; congr 1; grind, ih]
    rw [List.length_cons, List.map_cons, List.sum_cons, Nat.pow_succ]
    congr 1 <;> grind

/-- Orders of surviving pairs. The local factorization and the order at the
identity supply the lower bounds in the fields below. -/
structure Data (U B E C X V : Nat) where
  first : Nat
  more : List Nat
  masks : U = 2*2^more.length
  weights : V = U*(first^2+(more.map (fun x => x^2)).sum)
  infinity : List Nat
  sheets : U = C + 2*infinity.length
  inf : ∀ q ∈ infinity, 1 ≤ q
  -- At s=0 split the tied factors into ordinary and extra vanishing.
  ties : List Nat
  tangent : List Nat
  count : B = C + 2*(ties.length+tangent.length)
  extra : E = C + 2*tangent.length
  ordinary : ∀ q ∈ ties, 2 ≤ q
  double : ∀ q ∈ tangent, 4 ≤ q
  sampled : List Nat
  actual : X ≤ 2*sampled.length
  regular : ∀ q ∈ sampled, 2 ≤ q
  -- The selected orders refer to disjoint factors within each fiber.
  roots : sampled.sum + infinity.sum + ties.sum + tangent.sum ≤
    (more.foldl step (1,1*first^2)).2

theorem orderBudget (xs : List Nat) (q : Nat) (h : ∀ t ∈ xs, q ≤ t) :
    q*xs.length ≤ xs.sum := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have hd := h a List.mem_cons_self
    have tl := ih fun t ht => h t (List.mem_cons_of_mem _ ht)
    rw [List.length_cons, Nat.mul_succ, List.sum_cons]
    omega

theorem degreeTotal {U B E C X V : Nat} (p : Data U B E C X V) :
    2*(p.more.foldl step (1,1*p.first^2)).2 = V := by
  rw [degrees]
  exact Eq.trans (by simp only [Nat.one_mul, Nat.mul_assoc])
    ((congrArg (fun q => q*(p.first^2+(p.more.map (fun x => x^2)).sum))
      p.masks.symm).trans p.weights.symm)

/-- This uses no degree function on maps or parallelogram premise. -/
theorem estimate {U B E C X V : Nat} (p : Data U B E C X V) :
    2*X+U+2*B+2*E ≤ V+5*C := by
  let D := (p.more.foldl step (1,1*p.first^2)).2
  have vd : 2*D = V := degreeTotal p
  have i := orderBudget _ _ p.inf
  have a := orderBudget _ _ p.ordinary
  have t := orderBudget _ _ p.double
  have s := orderBudget _ _ p.regular
  have sh := p.sheets
  have bc := p.count
  have ec := p.extra
  have q := p.actual
  have r : p.sampled.sum+p.infinity.sum+p.ties.sum+p.tangent.sum ≤ D := p.roots
  rw [← vd]
  exact FiberBound.exterior (I:=p.infinity.length) (Z:=2*(p.ties.length+p.tangent.length))
    (T:=2*p.tangent.length) (by omega) (by omega) (by omega) (by omega)

open FiberBound

theorem gridBound {α : Type u} (xs : List α) (s g : α → Nat) (B E C X : α → α → Nat)
    (data : ∀ i ∈ xs, ∀ j ∈ xs, Nonempty
      (Data (s i*s j) (B i j) (E i j) (C i j) (X i j) (s i*s j*(g i+g j)))) :
    2*grid xs xs X+(xs.map s).sum^2+2*grid xs xs B+2*grid xs xs E ≤
      2*(xs.map s).sum*(xs.map (fun i => s i*g i)).sum+5*grid xs xs C := by
  rw [← sheets, ← totalDegree]
  apply productBound
  intro i hi j hj
  obtain ⟨p⟩ := data i hi j hj
  exact estimate p

#print axioms orderBudget
#print axioms degreeTotal
#print axioms multiples
#print axioms degrees
#print axioms estimate
#print axioms gridBound
end Projective
