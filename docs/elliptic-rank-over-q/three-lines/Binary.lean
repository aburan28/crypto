import Lines
import Forms
import Mathlib.Tactic.FinCases

namespace EllipticRank.Binary
open Twist EllipticRank.Uniform EllipticRank.Lines Module
open scoped Classical
noncomputable section
variable {U : Type} [AddCommGroup U] [Module F U]

def embed (i : Ix) (u : U) : U × U :=
  if i = 0 then (u,0) else if i = 1 then (0,u) else (u,u)

def ev (a : Dual F U) (x : U × U) : V := (a x.1,a x.2)

theorem separate (x y : U × U) (h : ∀ a, ev a x = ev a y) : x = y := by
  apply Prod.ext
  · apply sub_eq_zero.mp
    apply (Module.forall_dual_apply_eq_zero_iff F _).mp
    intro a
    rw [map_sub,sub_eq_zero]
    exact congrArg Prod.fst (h a)
  · apply sub_eq_zero.mp
    apply (Module.forall_dual_apply_eq_zero_iff F _).mp
    intro a
    rw [map_sub,sub_eq_zero]
    exact congrArg Prod.snd (h a)

theorem frame : Frame (ev (U:=U)) embed := by
  constructor
  · intro i x y
    fin_cases i <;> simp [embed]
  · intro i
    fin_cases i <;> simp [embed]
  · intro i x y e
    fin_cases i <;> simpa [embed] using e
  · intro i j u v eq h
    fin_cases i <;> fin_cases j <;> simp [embed,Prod.mk_eq_zero] at * <;> grind
  · rintro i j ne ⟨x,y⟩
    fin_cases i <;> fin_cases j <;> try exact (ne rfl).elim
    · exact ⟨x,y,by simp [embed]⟩
    · exact ⟨x-y,y,by simp [embed]⟩
    · exact ⟨y,x,by simp [embed]⟩
    · exact ⟨y-x,x,by simp [embed]⟩
    · exact ⟨y,x-y,by simp [embed]⟩
    · exact ⟨x,y-x,by simp [embed]⟩
  · intro x y nx ny ne s
    have nz (w : U × U) (n : w ≠ 0) : (fun a => ev a w) ≠ 0 := by
      intro e
      exact n (separate _ _ fun a => by simpa [ev] using congrFun e a)
    have lin (w : U × U) (a b : Dual F U) : ev (a+b) w = ev a w + ev b w := rfl
    obtain ⟨⟨p,q⟩,nv,h⟩ := line _ _ (lin x) (lin y) (nz x nx) (nz y ny)
      (fun e => ne (separate _ _ (congrFun e))) s
    rcases binary p with rfl|rfl <;> rcases binary q with rfl|rfl
    · exact (nv rfl).elim
    · have k (z : U × U) (hz : ∀ a, ev a z = 0 ∨ ev a z = (0,1)) :
          z = embed 1 z.2 := by
        apply separate
        intro a
        rcases hz a with e|e <;> simp [ev,embed] at e ⊢ <;> exact e.1
      exact ⟨1,_,_,k x (fun a => (h a).1),k y (fun a => (h a).2)⟩
    · have k (z : U × U) (hz : ∀ a, ev a z = 0 ∨ ev a z = (1,0)) :
          z = embed 0 z.1 := by
        apply separate
        intro a
        rcases hz a with e|e <;> simp [ev,embed] at e ⊢ <;> exact e.2
      exact ⟨0,_,_,k x (fun a => (h a).1),k y (fun a => (h a).2)⟩
    · have k (z : U × U) (hz : ∀ a, ev a z = 0 ∨ ev a z = (1,1)) :
          z = embed 2 z.1 := by
        apply separate
        intro a
        rcases hz a with e|e <;> simp [ev,embed] at e ⊢ <;> exact e.2.trans e.1.symm
      exact ⟨2,_,_,k x (fun a => (h a).1),k y (fun a => (h a).2)⟩

variable [Fintype U] [FiniteDimensional F U]

def form (B : Forms.Form (U × U)) : Pair (U × U) := fun x y => B.val x y

omit [Fintype U] [FiniteDimensional F U] in
theorem alt (B : Forms.Form (U × U)) : Alt (form B) := by
  refine ⟨fun x y z => map_add (B.val x) y z,?_,B.property⟩
  intro x y
  exact (Forms.skew B x y).trans ((show ∀ a : F, -a=a by decide) _)

attribute [local instance] Forms.formFinite Forms.dualFinite

theorem sizes (B : Forms.Form (U × U)) :
    (radical (form B)).card = 1 ∨ (radical (form B)).card = 4 ∨
    16 ≤ (radical (form B)).card := by
  let n := finrank F U
  have dim : finrank F (U × U) = 2*n := by rw [finrank_prod,two_mul]
  have even : Forms.null B % 2 = 0 := by
    by_contra ne
    let f := fun j : ℕ => if j = Forms.null B then (1:ℝ) else 0
    have a := Forms.average _ dim f
    have z := Border.linear (2*n) (Border.tuples 0) (Border.tuples 0) 0 0
    have hz : Border.avg (2*n) (fun _ => 0) = 0 := by simpa using z
    rw [Border.agree _ _ (fun _ => 0) (by
      intro j _ h
      simp [f,show j ≠ Forms.null B by omega]),hz,mul_zero] at a
    have h : 0 < ∑ C : Forms.Form (U × U), f (Forms.null C) := by
      apply Finset.sum_pos' (fun C _ => by unfold f; split <;> norm_num)
      exact ⟨B,Finset.mem_univ _,by simp [f]⟩
    exact (ne_of_gt h) a
  let K := LinearMap.ker B.val
  have eq : (radical (form B)).card = Fintype.card K := by
    rw [Fintype.card_subtype]
    unfold radical
    congr 1
    ext x
    simp only [Finset.mem_filter,Finset.mem_univ,true_and,rad,form,K,LinearMap.mem_ker]
    exact ⟨fun h => LinearMap.ext h,fun e y => by rw [e]; rfl⟩
  rw [eq,Module.card_eq_pow_finrank (K:=F),show Fintype.card F = 2 by decide]
  change 2 ^ Forms.null B = 1 ∨ 2 ^ Forms.null B = 4 ∨ 16 ≤ 2 ^ Forms.null B
  by_cases lo : Forms.null B < 4
  · rcases show Forms.null B = 0 ∨ Forms.null B = 2 by omega with h|h <;> simp [h]
  · exact Or.inr (Or.inr (Nat.pow_le_pow_right (by decide : 0 < 2) (Nat.le_of_not_lt lo)))

variable {X : Type} [Fintype X]

def restrict (B : Forms.Form (U × U)) (i : Ix) (u v : U) :=
  form B (embed i u) (embed i v)

theorem fixed (D : X → Forms.Form (U × U)) (T : Dual F U → X ≃ X)
    (change : ∀ a h x y, form (D (T a h)) x y =
      form (D h) x y + symp (ev a x) (ev a y))
    (same : ∀ h k, restrict (D h) = restrict (D k)) :
    11 * (Fintype.card X : ℤ) ≤ 126 * ∑ h, bit (good (form (D h))) := by
  cases isEmpty_or_nonempty X with
  | inl e => simp
  | inr e =>
    obtain ⟨k⟩ := e
    let R := restrict (D k)
    have a (i) : Alt (R i) := by
      constructor
      · intro u v w
        unfold R restrict
        rw [frame.add,(alt _).add]
      · exact fun u v => (alt _).sym _ _
      · exact fun u => (alt _).diag _
    have two (x : U × U) : x+x=0 := by
      rw [← two_smul F x,show (2:F) = 0 by decide,zero_smul]
    refine EllipticRank.Uniform.uniform (fun h => form (D h)) ev T
      (fun h => (alt _).sym) (fun h => (alt _).add) (fun _ _ _ => rfl)
      (by intro b x y; simp [ev]) change (weight embed R) (weightPos _ _)
      (budget frame R a (Fintype.card_prod _ _)) ?_
    intro h
    apply cost frame R (alt _) _ two (sizes (D h))
    intro i u v
    change restrict (D h) i u v = restrict (D k) i u v
    rw [same h k]

theorem fraction (D : X → Forms.Form (U × U)) (T : Dual F U → X ≃ X)
    (change : ∀ a h x y, form (D (T a h)) x y =
      form (D h) x y + symp (ev a x) (ev a y)) :
    11 * (Fintype.card X : ℤ) ≤ 126 * ∑ h, bit (good (form (D h))) := by
  let r := fun h => restrict (D h)
  have inv (a : Dual F U) (h : X) : r (T a h) = r h := by
    funext i x y
    unfold r restrict
    rw [change]
    fin_cases i <;> simp [ev,embed,symp]
  let ok := fun h => bit (good (form (D h)))
  have each (b : Ix → Pair U) :
      (∑ _ : {h // r h = b}, (11:ℤ)) ≤ 126 * ∑ h : {h // r h = b}, ok h.val := by
    let t := fun a => Equiv.subtypeEquiv (p:=fun h => r h = b) (q:=fun h => r h = b)
      (T a) (fun h => by rw [inv])
    have z := fixed (fun h : {h // r h = b} => D h.val) t
      (fun a h => change a h.val) (fun h k => h.property.trans k.property.symm)
    simpa only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_comm _ (11:ℤ)] using z
  have z := Finset.sum_le_sum (s:=Finset.univ) fun b _ => each b
  rw [← Finset.mul_sum,Fintype.sum_fiberwise r (fun _ => (11:ℤ)),
    Fintype.sum_fiberwise r ok] at z
  simpa only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_comm _ (11:ℤ)] using z

theorem subgroup {G : Type} [Group G] (H : Subgroup G) [Fintype H]
    (D : H → Forms.Form (U × U)) (B : Pair (U × U))
    (p : U × U → G → V) (γ : U × U → U × U → G → F)
    (zero : ∀ h : H, ∀ x, p x h.val = 0)
    (cup : ∀ x y a b, γ x y (a*b) = γ x y a + γ x y b + symp (p x a) (p y b))
    (rep : ∀ a : Dual F U, ∃ g : G, g^2 ∈ H ∧ ∀ x, p x g = ev a x)
    (res : ∀ h : H, ∀ x y, form (D h) x y = B x y + γ x y h.val)
    (rank : H → ℕ) (bound : ∀ h, rank h ≤ Forms.null (D h)) :
    11 * (Fintype.card H : ℤ) ≤ 126 * ∑ h, bit (rank h = 0) := by
  choose g hg he using rep
  let T := fun a => Equiv.mulLeft (⟨g a ^ 2,hg a⟩ : H)
  have change (a : Dual F U) (h : H) (x y : U × U) :
      form (D (T a h)) x y = form (D h) x y + symp (ev a x) (ev a y) := by
    rw [res,res]
    change B x y + γ x y (g a ^ 2 * h.val) = _
    rw [cup,Twist.square_value _ _ _ (cup x y),zero,he,he]
    simp [symp,add_comm,add_left_comm,add_assoc]
  apply le_trans (fraction D T change)
  apply mul_le_mul_of_nonneg_left _ (by decide)
  apply Finset.sum_le_sum
  intro h _
  by_cases ok : good (form (D h))
  · have ker : LinearMap.ker (D h).val = ⊥ := by
      apply eq_bot_iff.mpr
      intro x hx
      apply ok
      intro y
      have e : (D h).val x = 0 := hx
      rw [form,e]
      rfl
    have z := bound h
    rw [Forms.null,ker,finrank_bot] at z
    simp [bit,ok,Nat.eq_zero_of_le_zero z]
  · simp only [bit,ok,ite_false]
    split <;> decide

end
end EllipticRank.Binary
