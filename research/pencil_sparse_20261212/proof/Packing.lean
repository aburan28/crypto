import Std

-- Adapt the finite dual argument of PR #8009 through obstruction.
namespace Packing

abbrev Pt := Nat × Nat
abbrev Arc := Pt × Pt

-- Dual coordinates index face centers including one exterior layer.
def Start (m n : Nat) (u : Pt) : Prop :=
  (u.2 = 0 ∧ 1 ≤ u.1 ∧ u.1 ≤ m) ∨
  (u.1 = m + 1 ∧ 1 ≤ u.2 ∧ u.2 ≤ n)

def Finish (m n : Nat) (u : Pt) : Prop :=
  (u.1 = 0 ∧ 1 ≤ u.2 ∧ u.2 ≤ n) ∨
  (u.2 = n + 1 ∧ 1 ≤ u.1 ∧ u.1 ≤ m)

def UnitStep (u v : Pt) : Prop :=
  (u.1 = v.1 ∧ v.2 = u.2 + 1) ∨ (u.2 = v.2 ∧ u.1 = v.1 + 1) ∨
  (u.1 = v.1 ∧ u.2 = v.2 + 1) ∨ (u.2 = v.2 ∧ v.1 = u.1 + 1)

-- North and west cross outgoing primal edges.
def charge (u v : Pt) : Nat := if v.2 > u.2 ∨ v.1 < u.1 then 1 else 0

-- Origins in reverse order. The freshness check prevents duplicate tails.
inductive Walk (arcs : List Arc) (s : Pt) : Pt → List Pt → Nat → Prop
  | nil : Walk arcs s s [] 0
  | step {u v xs k} : Walk arcs s u xs k → (u,v) ∈ arcs → u ∉ xs →
      Walk arcs s v (u :: xs) (k + charge u v)

variable {arcs : List Arc} {m n : Nat} {s u v : Pt} {xs : List Pt} {k : Nat}

theorem truncate (w : Walk arcs s u xs k) (h : v ∈ xs) :
    ∃ ys j, Walk arcs s v ys j ∧ v ∉ ys := by
  induction w with
  | nil => simp at h
  | step path _ fresh ih =>
    rcases List.mem_cons.mp h with rfl | tail
    · exact ⟨_, _, path, fresh⟩
    · exact ih tail

def Reach (m n : Nat) (arcs : List Arc) (v : Pt) : Prop :=
  ∃ s xs k, Start m n s ∧ Walk arcs s v xs k ∧ v ∉ xs

theorem advance (h : Reach m n arcs u) (a : (u,v) ∈ arcs) :
    Reach m n arcs v := by
  obtain ⟨s, xs, k, start, path, hu⟩ := h
  have w := path.step a hu
  by_cases mem : v ∈ u :: xs
  · obtain ⟨ys, j, p, fresh⟩ := truncate w mem
    exact ⟨s, ys, j, start, p, fresh⟩
  · exact ⟨s, _, _, start, w, mem⟩

def flux (arcs : List Arc) (f : Pt → Int) : Int :=
  (arcs.map (fun a => f a.1 - f a.2)).sum

theorem nonpositive (f : Pt → Int) (mono : ∀ a ∈ arcs, f a.1 ≤ f a.2) :
    flux arcs f ≤ 0 := by
  induction arcs with
  | nil => simp [flux]
  | cons a rest ih =>
    have one := mono a (by simp)
    have tail := ih (fun e he => mono e (by simp [he]))
    change f a.1 - f a.2 + flux rest f ≤ 0
    omega

-- The mixed boundary satisfies this identity by telescoping around faces.
def Balance (m n : Nat) (arcs : List Arc) : Prop :=
  ∀ f : Pt → Int, (∀ x, Start m n x → f x = 1) →
    (∀ x, Finish m n x → f x = 0) → flux arcs f = 1

theorem crossing (bal : Balance m n arcs) :
    ∃ v, Finish m n v ∧ Reach m n arcs v := by
  classical
  apply Classical.byContradiction
  intro no
  let f := fun x => if Reach m n arcs x then (1 : Int) else 0
  have pos : flux arcs f = 1 := by
    apply bal
    · intro x hx
      have yes : Reach m n arcs x := ⟨x, [], 0, hx, .nil, by simp⟩
      simp [f, yes]
    · intro x hx
      have neg : ¬ Reach m n arcs x := fun h => no ⟨x, hx, h⟩
      simp [f, neg]
  have neg : flux arcs f ≤ 0 := by
    apply nonpositive
    intro a ha
    by_cases h : Reach m n arcs a.1
    · have h' : Reach m n arcs a.2 := advance h ha
      simp [f, h, h']
    · simp [f, h]
      split <;> omega
  omega

theorem drift (unit : ∀ a ∈ arcs, UnitStep a.1 a.2) (w : Walk arcs s v xs k) :
    xs.Nodup ∧ k ≤ xs.length ∧
    xs.length + v.2 + s.1 = 2*k + s.2 + v.1 ∧
    s.1 ≤ v.1 + k ∧ v.2 ≤ s.2 + k := by
  induction w with
  | nil => simp
  | @step x y l j path a fresh ih =>
    refine ⟨List.nodup_cons.mpr ⟨fresh, ih.1⟩, ?_⟩
    have dirs : UnitStep x y := unit (x,y) a
    rw [List.length_cons]
    unfold UnitStep at dirs
    unfold charge
    split <;> omega

-- A balanced cut forces a simple dual trail, a bounded set of possible
-- origins for each length and at least a third of its steps charged.
theorem obstruction (bal : Balance m n arcs)
    (unit : ∀ a ∈ arcs, UnitStep a.1 a.2) (wide : m ≤ 2*n) (tall : n ≤ 2*m) :
    ∃ s v xs k, Start m n s ∧ Finish m n v ∧ Walk arcs s v xs k ∧
      xs.Nodup ∧ v ∉ xs ∧ 0 < xs.length ∧ xs.length ≤ 3*k ∧
      ((s.2 = 0 ∧ s.1 ≤ 2*xs.length) ∨
       (s.1 = m+1 ∧ n+1 ≤ s.2 + 2*xs.length)) := by
  obtain ⟨v, last, s, xs, k, first, path, fresh⟩ := crossing bal
  obtain ⟨nd, bound, eq, x, y⟩ := drift unit path
  refine ⟨s, v, xs, k, first, last, path, nd, fresh, ?_⟩
  unfold Start at first
  unfold Finish at last
  omega

-- From here the sparse case requires disjoint groups of potential coupons.
def trace : Pt → List Pt → List Arc
  | _, [] => []
  | v, u :: tail => (u,v) :: trace u tail

def Picked (es : List Arc) (v : Pt) (xs : List Pt) (arcs : List Arc) :=
  ∀ e ∈ es, e ∈ trace v xs ∧ e ∈ arcs ∧ charge e.1 e.2 = 1 ∧ e.1 ∈ xs

theorem collect (w : Walk arcs s v xs k) :
    ∃ es : List Arc, es.length = k ∧ es.Pairwise (fun a b => a.1 ≠ b.1) ∧
      Picked es v xs arcs := by
  induction w with
  | nil => exact ⟨[], rfl, .nil, by simp [Picked]⟩
  | @step x y l j path a fresh ih =>
    obtain ⟨es, size, diff, pick⟩ := ih
    have keep : Picked es y (x :: l) arcs := by
      intro e he
      obtain ⟨t, m, c, h⟩ := pick e he
      exact ⟨List.mem_cons_of_mem _ t, m, c, List.mem_cons_of_mem _ h⟩
    by_cases h : charge x y = 1
    · refine ⟨(x,y) :: es, by simp [size,h], List.pairwise_cons.mpr ⟨?_,diff⟩, ?_⟩
      · intro e he eq
        change x = e.1 at eq
        exact fresh (eq.symm ▸ (pick e he).2.2.2 : x ∈ l)
      · intro e he
        rcases List.mem_cons.mp he with rfl | tail
        · exact ⟨by simp [trace], a, h, by simp⟩
        · exact keep e tail
    · have z : charge x y = 0 := by unfold charge at h ⊢; split <;> simp_all
      exact ⟨es, by simp [size,z], diff, keep⟩

theorem half (es : List Arc) (f : Arc → Bool) :
    ∃ ys : List Arc, ys.Sublist es ∧ es.length ≤ 2*ys.length ∧
      ∃ c, ∀ e ∈ ys, f e = c := by
  have sum : (es.filter f).length + (es.filter (fun e => !(f e))).length = es.length := by
    induction es with
    | nil => rfl
    | cons e es ih => cases h : f e <;> simp [h] <;> omega
  by_cases h : es.length ≤ 2*(es.filter f).length
  · exact ⟨_, List.filter_sublist, h, true, fun _ he => (List.mem_filter.mp he).2⟩
  · refine ⟨es.filter (fun e => !(f e)), List.filter_sublist, by omega, false, ?_⟩
    intro e he
    simpa using (List.mem_filter.mp he).2

def north (e : Arc) := decide (e.1.2 < e.2.2)
def oddRow (e : Arc) := decide (e.1.2 % 2 = 1)

-- Block index and physical row relative to a translated rectangle.
def uses (e : Arc) (c : Pt) : Prop :=
  if north e then c.1 + 1 = e.1.1 + e.1.2 ∧ c.2 = e.1.2
  else c.1 + 2 = e.1.1 + e.1.2 ∧ (c.2 = e.1.2 ∨ c.2 + 1 = e.1.2)

theorem separate {e f : Arc} (hne : e.1 ≠ f.1)
    (orient : north e = north f) (parity : oddRow e = oddRow f) :
    ∀ c, uses e c → ¬ uses f c := by
  intro c he hf
  unfold oddRow at parity
  simp only [decide_eq_decide] at parity
  unfold uses at he hf
  rw [orient] at he
  by_cases h : north f = true <;> simp [h] at he hf <;>
    apply hne <;> apply Prod.ext <;> omega

theorem packing (bal : Balance m n arcs)
    (unit : ∀ a ∈ arcs, UnitStep a.1 a.2) (wide : m ≤ 2*n) (tall : n ≤ 2*m) :
    ∃ s v xs k es, Start m n s ∧ Finish m n v ∧ Walk arcs s v xs k ∧
      xs.Nodup ∧ v ∉ xs ∧ 0 < xs.length ∧
      ((s.2 = 0 ∧ s.1 ≤ 2*xs.length) ∨
       (s.1 = m+1 ∧ n+1 ≤ s.2 + 2*xs.length)) ∧
      Picked es v xs arcs ∧ xs.length ≤ 12*es.length ∧
      es.Pairwise (fun e f => e.1 ≠ f.1 ∧ ∀ c, uses e c → ¬ uses f c) := by
  obtain ⟨s,v,xs,k,first,last,path,nd,fresh,pos,len,loc⟩ := obstruction bal unit wide tall
  obtain ⟨all,sz,uniq,ok⟩ := collect path
  obtain ⟨ys,sub₁,b₁,d,same₁⟩ := half all north
  obtain ⟨es,sub₂,b₂,b,same₂⟩ := half ys oddRow
  have sub := sub₂.trans sub₁
  refine ⟨s,v,xs,k,es,first,last,path,nd,fresh,pos,loc,
    fun e he => ok e (sub.subset he), by omega, ?_⟩
  apply (uniq.sublist sub).imp_of_mem
  intro e f he hf diff
  exact ⟨diff, separate diff
    ((same₁ e (sub₂.subset he)).trans (same₁ f (sub₂.subset hf)).symm)
    ((same₂ e he).trans (same₂ f hf).symm)⟩

end Packing

#print axioms Packing.obstruction
#print axioms Packing.collect
#print axioms Packing.half
#print axioms Packing.separate
#print axioms Packing.packing
