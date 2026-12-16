import Orders
open FiberBound

namespace Projective

/-- A capacity check for the two lists of exterior root multiplicities.
X is allowed to equal the entire exterior degree here. It need not count
only the rational events of a particular odd-order model. -/
def mixed : Data 16 6 4 4 24 64 where
  first := 1
  more := [1,1,1]
  masks := by decide
  weights := by decide
  infinity := [1,1,1,1,1,1]
  ties := [2]
  tangent := []
  sampled := List.replicate 12 2
  sheets := by decide
  count := by decide
  extra := by decide
  actual := by decide
  inf := by decide
  ordinary := by decide
  double := by decide
  regular := by decide
  roots := by decide

def distinct : Data 16 6 2 0 16 64 where
  first := 1
  more := [1,1,1]
  masks := by decide
  weights := by decide
  infinity := List.replicate 8 1
  ties := [2,2]
  tangent := [4]
  sampled := List.replicate 8 2
  sheets := by decide
  count := by decide
  extra := by decide
  actual := by decide
  inf := by decide
  ordinary := by decide
  double := by decide
  regular := by decide
  roots := by decide

theorem controls : 2*24+16+2*6+2*4 ≤ 64+5*4 ∧
    2*16+16+2*6+2*2 ≤ 64+5*0 ∧ 64+5*0 < 2*24+16+2*6+2*4 :=
  ⟨estimate mixed, estimate distinct, by decide⟩

/-- Plain leaves for the less restrictive bound of #8355. -/
theorem fourteen :
    (List.replicate 13 1).foldl step (1,1) = (8192,114688) ∧
    2*114688 = 14*4^7 := by decide +kernel

/-- Ignore endpoint improvements for the uniform family. No inequality
between the number of constant signs and other ties is needed. -/
theorem plain {B E C X : Nat} (p : Data 16384 B E C X 229376) :
    2*X ≤ 229376 := by
  have s := orderBudget _ _ p.regular
  have q := p.actual
  have r := p.roots
  have deg := degreeTotal p
  omega

theorem family {α : Type u} (xs : List α) (B E C X : α → Nat)
    (data : ∀ i ∈ xs, Nonempty (Data 16384 (B i) (E i) (C i) (X i) 229376))
    (h p total : Nat) (size : xs.length = h^14) (gap : h^7 ≤ p-1)
    (lifts : total ≤ 2*(xs.map X).sum) :
    total ≤ (p-1)*(14*4^7*h^7) := by
  have aux : ∀ ys : List α, (∀ i ∈ ys, 2*X i ≤ 229376) →
      2*(ys.map X).sum ≤ ys.length*229376 := by
    intro ys
    induction ys with
    | nil => simp
    | cons i ys ih =>
      intro f
      have hd := f i List.mem_cons_self
      have tl := ih fun j hj => f j (List.mem_cons_of_mem _ hj)
      rw [List.length_cons,List.map_cons,List.sum_cons,Nat.succ_mul,Nat.mul_add]
      omega
  have t := aux xs (fun i hi => (data i hi).elim plain)
  rw [size,show h^14*229376 = h^7*(14*4^7*h^7) by
    rw [show 14 = 7+7 from rfl, Nat.pow_add]; grind] at t
  exact Nat.le_trans lifts (Nat.le_trans t (Nat.mul_le_mul_right _ gap))

/-- The first inequality uses the actual number of rational parameter
preimages, at most two per sampled signed event. The five combinatorial
totals are inputs supplied by #8402. -/
theorem p61Mean {α : Type u} (xs : List α) (s g : α → Nat) (B E C X : α → α → Nat)
    (data : ∀ i ∈ xs, ∀ j ∈ xs, Nonempty
      (Data (s i*s j) (B i j) (E i j) (C i j) (X i j) (s i*s j*(g i+g j))))
    (f : (xs.map s).sum = 287455245334065600960)
    (q : (xs.map (fun i => s i*g i)).sum = 2025973262878574829120)
    (c : grid xs xs C = 1430674605549708521694720)
    (b : grid xs xs B = 17245283381799699868965476609842869638400)
    (e : grid xs xs E = 14941329299480794196847329186702681760)
    (total : Nat) (lifts : total ≤ 2*grid xs xs X) :
    total ≤ 2*523801157574885009535641136061160863411040 ∧
    total ≤ (2^61-2)*(197071*420^7) ∧
    total ≤ (2^61-2)*(28*4^7*420^7) := by
  have joint := gridBound xs s g B E C X data
  rw [f,q,c,b,e] at joint
  have bound := Nat.le_trans lifts (Nat.mul_le_mul_left 2 (FiberBound.p61 joint))
  exact ⟨bound, Nat.le_trans bound (by decide +kernel), Nat.le_trans bound (by decide +kernel)⟩

/-- Rounding down is insufficient for the degree certificate, even though
the actual sample count could be far smaller. -/
theorem rounding : (2:Nat)^61 > 2 ∧
    (2^61-2)*(197070*420^7) < 2*523801157574885009535641136061160863411040 := by
  decide +kernel

#print axioms plain
#print axioms family
#print axioms controls
#print axioms fourteen
#print axioms p61Mean
#print axioms rounding
end Projective
