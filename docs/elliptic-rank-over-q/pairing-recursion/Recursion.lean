import Forms
import Mean
import Twist

namespace EllipticRank.Recursion
open Twist
variable {I : Type}
abbrev Matrix (I : Type) := I → I → F
abbrev Data (I : Type) := Matrix I × Matrix I
abbrev Space (I : Type) := I → V

def ca (x y z w : V) := x.1*w.1 + y.1*z.1
def cz (x y z w : V) := (x.1+x.2)*w.2 + (y.1+y.2)*z.2

theorem localZero (x y : V) (e : cz x y x y = 0) : x = 0 ∨ y = 0 ∨ x = y := by
  revert x y
  decide

theorem corner (x y z w : V) (nx : x ≠ 0) (ny : y = 0) (nw : w ≠ 0)
    (a : ca x y z w = 0) (b : cz x y z w = 0) (c : cz z w x y = 0) : False := by
  subst y
  obtain ⟨a₁,a₂⟩ := x
  obtain ⟨b₁,b₂⟩ := w
  rcases binary a₁ with rfl|rfl <;> rcases binary a₂ with rfl|rfl <;>
    rcases binary b₁ with rfl|rfl <;> rcases binary b₂ with rfl|rfl <;>
      simp [ca,cz,Prod.mk_eq_zero] at *

theorem separate (x y : Space I) (nx : x ≠ 0) (ny : y ≠ 0) (ne : y ≠ x) :
    ∃ i j, ca (x i) (y i) (x j) (y j) = 1 ∨ cz (x i) (y i) (x j) (y j) = 1 := by
  by_contra! h
  have a i j := (binary _).resolve_right (h i j).1
  have b i j := (binary _).resolve_right (h i j).2
  obtain ⟨i,hi⟩ := Function.ne_iff.mp ne
  rcases localZero _ _ (b i i) with e|e|e
  · obtain ⟨j,hj⟩ := Function.ne_iff.mp nx
    apply corner (y i) (x i) (y j) (x j) (fun t => hi (t.trans e.symm)) e hj
    · simpa [ca,add_comm] using a i j
    · simpa [cz,add_comm] using b i j
    · simpa [cz,add_comm] using b j i
  · obtain ⟨j,hj⟩ := Function.ne_iff.mp ny
    exact corner _ _ _ _ (fun t => hi (e.trans t.symm)) e hj (a i j) (b i j) (b j i)
  · exact hi e.symm

variable [Fintype I]

def form (d : Data I) (x y : Space I) : F :=
  ∑ i, ∑ j, (d.1 i j * ca (x i) (y i) (x j) (y j) +
    d.2 i j * cz (x i) (y i) (x j) (y j))

theorem plus (d e : Data I) (x y : Space I) :
    form (d+e) x y = form d x y + form e x y := by
  simp only [form,Prod.fst_add,Prod.snd_add,Pi.add_apply,add_mul,Finset.sum_add_distrib]
  abel

theorem additive (d : Data I) (x y z : Space I) :
    form d x (y+z) = form d x y + form d x z := by
  unfold form
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  simp only [Pi.add_apply,ca,cz,Prod.fst_add,Prod.snd_add]
  ring

theorem dep (d : Data I) (x y : Space I) (h : x=0 ∨ y=0 ∨ y=x) :
    form d x y = 0 := by
  have t : ∀ v : F, v+v=0 := by decide
  rcases h with rfl|rfl|rfl <;> simp [form,ca,cz,t]

theorem toggle (x y : Space I) (nx : x ≠ 0) (ny : y ≠ 0) (ne : y ≠ x) :
    ∃ e : Data I ≃ Data I, ∀ d, form (e d) x y = form d x y + 1 := by
  classical
  obtain ⟨i,j,h⟩ := separate x y nx ny ne
  let u : Matrix I := fun k l => if k = i then (if l = j then 1 else 0) else 0
  have hit : ∃ e : Data I, form e x y = 1 := by
    rcases h with h|h
    · exact ⟨(u,0),by simp [form,u,h]⟩
    · exact ⟨(0,u),by simp [form,u,h]⟩
  obtain ⟨e,he⟩ := hit
  exact ⟨Equiv.addRight e,fun d => by change form (d+e) x y = _; rw [plus,he]⟩

open scoped Classical in
theorem mean [DecidableEq I] :
    (∑ d : Data I, Mean.size form d) * Fintype.card (Space I) =
      (3*(Fintype.card (Space I) : ℤ)-2)*Fintype.card (Data I) :=
  Mean.moment form additive dep toggle

abbrev Vec (I : Type) := I → F

def block (M : Matrix (Option I)) : Matrix I := fun i j => M (some i) (some j)
def col (M : Matrix (Option I)) : Vec I := fun i => M (some i) none
def row (M : Matrix (Option I)) : Vec I := fun i => M none (some i)

def join (M : Matrix I) (u v : Vec I) (a : F) : Matrix (Option I)
  | some i, some j => M i j
  | some i, none => u i
  | none, some j => v j
  | none, none => a

def sums (M : Matrix I) : Vec I := fun i => ∑ j, M i j
def total (v : Vec I) := ∑ i, v i

variable [DecidableEq I]

def diag (v : Vec I) : Matrix I := fun i j => if i=j then v i else 0

theorem sumDiag (K : Matrix I) (d : Vec I) : sums (K + diag d) = sums K + d := by
  funext i
  simp [sums,diag,Finset.sum_add_distrib]

-- The old matrices occupy the leading blocks. The free bottom row
-- and corner of A randomize its representative without changing C.
def step (K : Matrix I) (p : Data (Option I)) : Data (Option I) :=
  let M := K + diag (col p.2)
  let u := sums M
  let b := row p.2
  (join (block p.1) (col p.1 + row p.1) (row p.1) (p.1 none none),
   join (block p.2 + M) u (b+u) (p.2 none none + total u + total b))

def back (K : Matrix I) (p : Data (Option I)) : Data (Option I) :=
  let u := col p.2
  let b := row p.2 - u
  let d := u - sums K
  (join (block p.1) (col p.1 - row p.1) (row p.1) (p.1 none none),
   join (block p.2 - (K + diag d)) d b (p.2 none none - total b - total u))

omit [Fintype I] [DecidableEq I] in
theorem rebuild (M : Matrix (Option I)) :
    join (block M) (col M) (row M) (M none none) = M := by
  funext i j
  cases i <;> cases j <;> rfl

omit [Fintype I] [DecidableEq I] in
theorem unpack (M : Matrix I) (u v : Vec I) (a : F) :
    block (join M u v a) = M ∧ col (join M u v a) = u ∧
    row (join M u v a) = v ∧ join M u v a none none = a := by
  exact ⟨rfl,rfl,rfl,rfl⟩

def transition (K : Matrix I) : Data (Option I) ≃ Data (Option I) where
  toFun := step K
  invFun := back K
  left_inv := by
    intro p
    simp only [step,back,unpack,sumDiag,add_sub_cancel_right,add_sub_cancel_left,rebuild]
  right_inv := by
    intro p
    simp only [step,back,unpack,sumDiag,sub_add_cancel,add_sub_cancel,rebuild]

theorem preservedMean (K : Matrix I) :
    (∑ d, Mean.size form (step K d)) * Fintype.card (Space (Option I)) =
      (3*(Fintype.card (Space (Option I)) : ℤ)-2)*Fintype.card (Data (Option I)) := by
  rw [← mean (I:=Option I)]
  exact congrArg (fun s : ℤ => s * Fintype.card (Space (Option I)))
    (Equiv.sum_comp (transition K) (Mean.size form))

-- The restrictions against the two torsion representatives give
-- these scalar equations at each old index.
theorem border (x y z b c u : F)
    (rX : u+x=0) (rY : y=b) (sX : z+u+x=c) :
    x=u ∧ y=b ∧ z=c ∧ x+y=u+b := by
  have t : ∀ a b : F, a+b=0 → a=b := by decide
  have h := t _ _ rX
  rw [add_assoc,rX,add_zero] at sX
  exact ⟨h.symm,rY,sX,by rw [h,rY]⟩

theorem last (w a u b : F) (rs : u + u + (b+u) + w = a) :
    w = a+u+b := by
  revert w a u b
  decide

-- Distinct old coordinates arise in mixed products of three squares.
def outer (v : Vec I) : Matrix I := fun i j => v i * v j

omit [Fintype I] [DecidableEq I] in
theorem polar (v w : Vec I) (i j : I) :
    (outer (v+w) - outer v - outer w) i j = v i*w j+w i*v j := by
  simp only [Pi.sub_apply,Pi.add_apply,outer]
  ring

omit [DecidableEq I] in
theorem sym (d : Data I) (x y : Space I) : form d x y = form d y x := by
  unfold form
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  simp only [ca,cz]
  ring

def pairing (d : Data I) : Forms.Form (Space I) :=
  ⟨{ toFun := fun x => {
        toFun := form d x
        map_add' := additive d x
        map_smul' := by
          intro c y
          rcases binary c with rfl|rfl <;> simp [dep d x 0 (Or.inr (Or.inl rfl))] }
     map_add' := by
       intro x y
       apply LinearMap.ext
       intro z
       change form d (x+y) z = form d x z + form d y z
       rw [sym,additive,sym d z x,sym d z y]
     map_smul' := by
       intro c x
       apply LinearMap.ext
       intro z
       change form d (c • x) z = c * form d x z
       rcases binary c with rfl|rfl <;> simp [dep d 0 z (Or.inl rfl)] },
    fun x => dep d x x (Or.inr (Or.inr rfl))⟩

attribute [local instance] Forms.formFinite

omit [DecidableEq I] in
theorem parity (d : Data I) : Forms.null (pairing d) % 2 = 0 := by
  by_contra ne
  let f := fun j : ℕ => if j = Forms.null (pairing d) then (1:ℝ) else 0
  have dim : Module.finrank F (Space I) = Fintype.card I * 2 := by
    simp [Space,V,Module.finrank_pi_fintype,Module.finrank_prod]
  have a := Forms.average _ dim f
  have z := Border.linear (Fintype.card I*2) (Border.tuples 0) (Border.tuples 0) 0 0
  have hz : Border.avg (Fintype.card I*2) (fun _ => 0) = 0 := by simpa using z
  rw [Border.agree _ _ (fun _ => 0) (by
    intro j _ h
    simp [f,show j ≠ Forms.null (pairing d) by omega]),hz,mul_zero] at a
  have h : 0 < ∑ C : Forms.Form (Space I), f (Forms.null C) := by
    apply Finset.sum_pos' (fun C _ => by unfold f; split <;> norm_num)
    exact ⟨pairing d,Finset.mem_univ _,by simp [f]⟩
  exact (ne_of_gt h) a

theorem size (d : Data I) : Mean.size form d = (2:ℤ)^Forms.null (pairing d) := by
  classical
  let K := LinearMap.ker (pairing d).val
  have h (x : Space I) : (∀ y, form d x y = 0) ↔ x ∈ K := by
    rw [LinearMap.mem_ker]
    exact ⟨fun a => LinearMap.ext a,fun e y => LinearMap.congr_fun e y⟩
  have eq : Mean.size form d = Fintype.card K := by
    unfold Mean.size
    rw [Fintype.card_subtype]
    simp [h]
  rw [eq,Module.card_eq_pow_finrank (K:=F),show Fintype.card F = 2 by decide]
  simp [K,Forms.null]

theorem third :
    (Fintype.card (Data I) : ℤ) ≤
      3 * ∑ d : Data I, if Forms.null (pairing d) = 0 then (1:ℤ) else 0 := by
  have cost (d : Data I) :
      (4:ℤ) ≤ Mean.size form d + 3 * (if Forms.null (pairing d) = 0 then 1 else 0) := by
    rw [size]
    split
    · rename_i h
      simp [h]
    · have p := parity d
      have h : 2 ≤ Forms.null (pairing d) := by omega
      simpa using pow_le_pow_right₀ (by norm_num : (1:ℤ) ≤ 2) h
  have s := Finset.sum_le_sum (s:=Finset.univ) fun d _ => cost d
  simp only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,Finset.sum_add_distrib,
    ← Finset.mul_sum] at s
  have le : (∑ d : Data I, Mean.size form d) ≤ 3 * Fintype.card (Data I) := by
    apply le_of_mul_le_mul_right _ (by positivity : (0:ℤ) < Fintype.card (Space I))
    rw [mean]
    nlinarith [Int.natCast_nonneg (Fintype.card (Data I))]
  linarith

end EllipticRank.Recursion
