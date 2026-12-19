import Border
import Mathlib.LinearAlgebra.Matrix.BilinearForm
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.FieldTheory.Finiteness
import Mathlib.Tactic.Module

namespace EllipticRank.Forms
open Module LinearMap
noncomputable section
abbrev F := ZMod 2
variable {V : Type} [AddCommGroup V] [Module F V]

abbrev Form (W : Type) [AddCommGroup W] [Module F W] :=
  {A : W →ₗ[F] Dual F W // ∀ x, A x x = 0}

theorem skew (A : Form V) (x y : V) : A.val x y = - A.val y x := by
  have e := A.property (x+y)
  simp only [map_add,LinearMap.add_apply,A.property,zero_add,add_zero] at e
  exact eq_neg_of_add_eq_zero_left ((add_comm _ _).trans e)

def extend (A : Form V) (l : Dual F V) : Form (V × F) :=
  ⟨LinearMap.mk₂ F (fun x y => A.val x.1 y.1 + y.2*l x.1 - x.2*l y.1)
    (by intros; simp [add_mul,mul_add]; ring)
    (by intros; simp; ring)
    (by intros; simp [add_mul,mul_add]; ring)
    (by intros; simp; ring), by intro x; simp [A.property]⟩

def strip (B : Form (V × F)) : Form V :=
  ⟨LinearMap.mk₂ F (fun x y => B.val (x,0) (y,0))
    (by intro x y z; rw [show (x+y,(0:F)) = (x,0)+(y,0) by simp,map_add,LinearMap.add_apply])
    (by intro c x y; rw [show (c • x,(0:F)) = c • (x,(0:F)) by simp,map_smul,LinearMap.smul_apply])
    (by intro x y z; rw [show (y+z,(0:F)) = (y,0)+(z,0) by simp,map_add])
    (by intro c x y; rw [show (c • y,(0:F)) = c • (y,(0:F)) by simp,map_smul]),
    fun x => B.property (x,0)⟩

def column (B : Form (V × F)) : Dual F V :=
  ⟨⟨fun x => B.val (x,0) (0,1),
    by intro x y; rw [show (x+y,(0:F)) = (x,0)+(y,0) by simp,map_add,LinearMap.add_apply]⟩,
    by intro c x; change B.val (c • x,0) (0,1) = c • B.val (x,0) (0,1); rw [show (c • x,(0:F)) = c • (x,(0:F)) by simp,map_smul,LinearMap.smul_apply]⟩

def split : Form V × Dual F V ≃ Form (V × F) where
  toFun p := extend p.1 p.2
  invFun B := (strip B,column B)
  left_inv := by
    rintro ⟨A,l⟩
    apply Prod.ext
    · apply Subtype.ext
      ext x y
      change A.val x y + 0*l x - 0*l y = A.val x y
      simp
    · ext x
      change A.val x 0 + 1*l x - 0*l 0 = l x
      simp
  right_inv B := by
    apply Subtype.ext
    apply LinearMap.ext
    rintro ⟨x,t⟩
    apply LinearMap.ext
    rintro ⟨y,s⟩
    change B.val (x,0) (y,0) + s*B.val (x,0) (0,1) - t*B.val (y,0) (0,1) = B.val (x,t) (y,s)
    have dec (u : V) (a : F) : (u,a) = (u,0) + a • ((0,1) : V × F) := by simp
    conv_rhs => rw [dec x t,dec y s]
    simp only [map_add,LinearMap.add_apply,map_smul,LinearMap.smul_apply,smul_eq_mul,B.property,
      skew B (0,1) (y,0)]
    ring


def null (A : Form V) := finrank F (ker A.val)

theorem rad (A : Form V) (l : Dual F V) (x : V) (t : F) :
    (x,t) ∈ ker (extend A l).val ↔ A.val x = t • l ∧ l x = 0 := by
  rw [mem_ker]
  constructor
  · intro h
    have e (y : V) (s : F) : A.val x y + s*l x - t*l y = 0 :=
      LinearMap.congr_fun h (y,s)
    constructor
    · ext y
      simpa using sub_eq_zero.mp (e y 0)
    · simpa using e 0 1
  · rintro ⟨h,z⟩
    apply LinearMap.ext
    rintro ⟨y,s⟩
    change A.val x y + s*l x - t*l y = 0
    simp [h,z]

theorem annih (A : Form V) (u x : V) (hx : x ∈ ker A.val) : A.val u x = 0 := by
  rw [skew,mem_ker.mp hx]
  simp

def up (A : Form V) (u : V) :
    ((ker A.val) × F) ≃ₗ[F] ker (extend A (A.val u)).val where
  toFun p := ⟨(p.1.val+p.2 • u,p.2), (rad _ _ _ _).mpr (by
    simp only [map_add,map_smul,mem_ker.mp p.1.property,annih A u _ p.1.property,A.property]
    simp)⟩
  invFun p := (⟨p.val.1-p.val.2 • u, by
    rw [mem_ker,map_sub,map_smul,((rad _ _ _ _).mp p.property).1,sub_self]⟩,p.val.2)
  left_inv p := by simp
  right_inv p := by simp
  map_add' p q := by
    apply Subtype.ext
    apply Prod.ext
    · change (p.1.val+q.1.val)+(p.2+q.2) • u = (p.1.val+p.2 • u)+(q.1.val+q.2 • u)
      rw [add_smul,add_add_add_comm]
    · rfl
  map_smul' c p := by
    apply Subtype.ext
    apply Prod.ext
    · change c • p.1.val+(c*p.2) • u = c • (p.1.val+p.2 • u)
      rw [smul_add,mul_smul]
    · rfl

def restricted (A : Form V) (l : Dual F V) : Dual F (ker A.val) :=
  l.comp (ker A.val).subtype

theorem lastZero (A : Form V) (l : Dual F V) (h : restricted A l ≠ 0)
    (p : ker (extend A l).val) : p.val.2 = 0 := by
  by_contra ht
  apply h
  apply LinearMap.ext
  intro z
  have e := annih A p.val.1 z.val z.property
  rw [((rad _ _ _ _).mp p.property).1,LinearMap.smul_apply,smul_eq_mul] at e
  exact (mul_eq_zero.mp e).resolve_left ht

def down (A : Form V) (l : Dual F V) (h : restricted A l ≠ 0) :
    ker (restricted A l) ≃ₗ[F] ker (extend A l).val where
  toFun p := ⟨(p.val.val,0),(rad _ _ _ _).mpr
    ⟨by rw [zero_smul]; exact mem_ker.mp p.val.property,mem_ker.mp p.property⟩⟩
  invFun p := ⟨⟨p.val.1,by
    rw [mem_ker,((rad _ _ _ _).mp p.property).1,lastZero _ _ h p,zero_smul]⟩,
    ((rad _ _ _ _).mp p.property).2⟩
  left_inv _ := rfl
  right_inv p := by
    apply Subtype.ext
    exact Prod.ext rfl (lastZero _ _ h p).symm
  map_add' p q := by exact Subtype.ext (Prod.ext rfl (add_zero (0:F)).symm)
  map_smul' c p := by exact Subtype.ext (Prod.ext rfl (show c • (0:F) = 0 from smul_zero c).symm)

variable [FiniteDimensional F V]

open scoped Classical in
theorem jump (A : Form V) (l : Dual F V) :
    null (extend A l) = if l ∈ (ker A.val).dualAnnihilator then null A + 1 else null A - 1 := by
  split
  next h =>
    rw [dualAnnihilator_ker_eq_range_flip] at h
    obtain ⟨u,hu⟩ := h
    have e : l = A.val (-u) := by
      rw [← hu,map_neg]
      ext x
      exact skew A x u
    rw [e]
    exact (up A (-u)).finrank_eq.symm.trans (by rw [finrank_prod,finrank_self]; rfl)
  next h =>
    have nz : restricted A l ≠ 0 := by
      intro e
      apply h
      rw [Submodule.mem_dualAnnihilator]
      exact fun x hx => LinearMap.congr_fun e ⟨x,hx⟩
    have d := Module.Dual.finrank_ker_add_one_of_ne_zero nz
    exact (down A l nz).finrank_eq.symm.trans (by unfold null; omega)

local instance dualFinite : Fintype (Dual F V) := by
  letI := Module.finite_of_finite F (M:=Dual F V)
  exact Fintype.ofFinite _

local instance formFinite : Fintype (Form V) := by
  letI := Module.finite_of_finite F (M:=V →ₗ[F] Dual F V)
  exact Fintype.ofFinite _

theorem columnSum (A : Form V) (f : ℕ → ℝ) :
    ∑ l : Dual F V, f (null (extend A l)) =
    (Fintype.card (Dual F V) : ℝ) * Border.step f (null A) := by
  classical
  let S := (ker A.val).dualAnnihilator
  let x := f (null A + 1)
  let y := f (null A - 1)
  have e (l : Dual F V) :
      f (null (extend A l)) = (if l ∈ S then (1:ℝ) else 0) * (x-y) + y := by
    rw [jump]
    unfold S x y
    split <;> ring
  have count : Fintype.card (Dual F V) = Fintype.card S * 2^null A := by
    rw [Module.card_eq_pow_finrank (K:=F),Module.card_eq_pow_finrank (K:=F) (V:=S),
      Subspace.dual_finrank_eq, ZMod.card,← pow_add]
    congr 1
    exact (Subspace.finrank_add_finrank_dualAnnihilator_eq (ker A.val)).symm.trans (Nat.add_comm _ _)
  simp_rw [e]
  rw [Finset.sum_add_distrib,← Finset.sum_mul,Finset.sum_boole,Finset.sum_const,
    Finset.card_univ,← Fintype.card_subtype (fun l => l ∈ S),nsmul_eq_mul]
  change (Fintype.card S : ℝ)*(x-y) + (Fintype.card (Dual F V) : ℝ)*y =
    (Fintype.card (Dual F V) : ℝ) * ((x+(2^(null A)-1)*y)/2^(null A))
  rw [count,Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat]
  field_simp
  ring

variable {W : Type} [AddCommGroup W] [Module F W]

omit [FiniteDimensional F V] in
def pull (e : W ≃ₗ[F] V) (A : Form V) : Form W :=
  ⟨LinearMap.mk₂ F (fun x y => A.val (e x) (e y))
    (by intros; simp) (by intros; simp) (by intros; simp) (by intros; simp),
    fun x => A.property _⟩

omit [FiniteDimensional F V] in
def changeSpace (e : W ≃ₗ[F] V) : Form V ≃ Form W where
  toFun := pull e
  invFun := pull e.symm
  left_inv A := by
    apply Subtype.ext
    ext x y
    change A.val (e (e.symm x)) (e (e.symm y)) = A.val x y
    simp
  right_inv A := by
    apply Subtype.ext
    ext x y
    change A.val (e.symm (e x)) (e.symm (e y)) = A.val x y
    simp

omit [FiniteDimensional F V] in
def pullRad (e : W ≃ₗ[F] V) (A : Form V) :
    ker (pull e A).val ≃ₗ[F] ker A.val where
  toFun x := ⟨e x.val,by
    rw [mem_ker]
    apply LinearMap.ext
    intro y
    obtain ⟨z,rfl⟩ := e.surjective y
    exact LinearMap.congr_fun (mem_ker.mp x.property) z⟩
  invFun x := ⟨e.symm x.val,by
    rw [mem_ker]
    apply LinearMap.ext
    intro y
    change A.val (e (e.symm x.val)) (e y) = 0
    rw [e.apply_symm_apply,mem_ker.mp x.property]
    rfl⟩
  left_inv _ := Subtype.ext (e.symm_apply_apply _)
  right_inv _ := Subtype.ext (e.apply_symm_apply _)
  map_add' _ _ := Subtype.ext (map_add e _ _)
  map_smul' _ _ := Subtype.ext (map_smul e _ _)

theorem average (n : ℕ) (hn : finrank F V = n) (f : ℕ → ℝ) :
    ∑ A : Form V, f (null A) = (Fintype.card (Form V) : ℝ) * Border.avg n f := by
  induction n generalizing V f with
  | zero =>
    have h (A : Form V) : null A = 0 := by
      have e := finrank_range_add_finrank_ker A.val
      unfold null
      omega
    simp [h,Border.avg]
  | succ n ih =>
    let U := Fin n → F
    have dim : finrank F U = n := by simp [U]
    let e := LinearEquiv.ofFinrankEq (R:=F) V (U × F) (by
      rw [hn,finrank_prod,finrank_self,dim])
    let E : Form U × Dual F U ≃ Form V := split.trans (changeSpace e)
    have tr : ∑ A : Form V, f (null A) =
        ∑ p : Form U × Dual F U, f (null (extend p.1 p.2)) := by
      symm
      apply Fintype.sum_equiv E
      intro p
      exact congrArg f (pullRad e (extend p.1 p.2)).finrank_eq.symm
    rw [tr,Fintype.sum_prod_type]
    simp_rw [columnSum]
    rw [← Finset.mul_sum,ih dim (Border.step f),← Fintype.card_congr E,
      Fintype.card_prod,Nat.cast_mul,Border.avg]
    ring

theorem law (i j : ℕ) (h : finrank F V = 2*i) :
    (Fintype.card {A : Form V // null A = 2*j} : ℝ) =
      (Fintype.card (Form V) : ℝ) * Border.kernel.P i j := by
  classical
  have e := average (2*i) h (Border.hit j)
  simp only [Border.hit,Finset.sum_boole] at e
  rw [Fintype.card_subtype]
  exact e

open scoped Matrix
abbrev Alt (n : ℕ) := {M : Matrix (Fin n) (Fin n) F // ∀ x, x ⬝ᵥ M *ᵥ x = 0}

def coords (n : ℕ) : Alt n ≃ Form (Fin n → F) where
  toFun M := ⟨Matrix.toBilin' M.val,fun x => by rw [Matrix.toBilin'_apply']; exact M.property x⟩
  invFun A := ⟨Matrix.toBilin'.symm A.val,fun x => by
    rw [← Matrix.toBilin'_apply',LinearEquiv.apply_symm_apply]; exact A.property x⟩
  left_inv _ := Subtype.ext (LinearEquiv.symm_apply_apply _ _)
  right_inv _ := Subtype.ext (LinearEquiv.apply_symm_apply _ _)

theorem matrixRad {n : ℕ} (M : Alt n) :
    ker (coords n M).val = ker M.val.mulVecLin := by
  ext x
  rw [mem_ker,mem_ker]
  change (coords n M).val x = 0 ↔ M.val *ᵥ x = 0
  have e (y : Fin n → F) : (coords n M).val y x = y ⬝ᵥ M.val *ᵥ x :=
    Matrix.toBilin'_apply' M.val y x
  constructor
  · intro h
    funext i
    have he := e (Pi.single i 1)
    rw [skew, h] at he
    simpa using he.symm
  · intro h
    apply LinearMap.ext
    intro y
    rw [skew,e,h]
    simp

theorem matrixLaw (i j : ℕ) :
    (Fintype.card {M : Alt (2*i) // finrank F (ker M.val.mulVecLin) = 2*j} : ℝ) =
      (Fintype.card (Alt (2*i)) : ℝ) * Border.kernel.P i j := by
  classical
  let E := coords (2*i)
  have eq : {M : Alt (2*i) // finrank F (ker M.val.mulVecLin) = 2*j} ≃
      {A : Form (Fin (2*i) → F) // null A = 2*j} :=
    E.subtypeEquiv (fun M => by unfold null E; rw [matrixRad])
  rw [Fintype.card_congr eq,Fintype.card_congr E]
  exact law i j (by simp)

theorem allSizes (n j : ℕ) :
    (Fintype.card {M : Alt n // finrank F (ker M.val.mulVecLin) = j} : ℝ) =
      (Fintype.card (Alt n) : ℝ) * Border.avg n (fun s => if s=j then 1 else 0) := by
  classical
  let E := coords n
  have eq : {M : Alt n // finrank F (ker M.val.mulVecLin) = j} ≃
      {A : Form (Fin n → F) // null A = j} :=
    E.subtypeEquiv (fun M => by unfold null E; rw [matrixRad])
  rw [Fintype.card_congr eq,Fintype.card_congr E,Fintype.card_subtype]
  have e := average n (V:=Fin n → F) (by simp) (fun s => if s=j then 1 else 0)
  simpa only [Finset.sum_boole] using e

theorem parity (n j : ℕ) (h : j%2 ≠ n%2) :
    Fintype.card {M : Alt n // finrank F (ker M.val.mulVecLin) = j} = 0 := by
  have e := allSizes n j
  have hz : Border.avg n (fun _ => 0) = 0 := by
    have a := Border.linear n (Border.tuples 0) (Border.tuples 0) 0 0
    simpa using a
  rw [Border.agree n _ (fun _ => 0) (by
    intro s _ hs
    simp [show s ≠ j by omega]),hz,mul_zero] at e
  exact_mod_cast e

theorem rowSum (i : ℕ) :
    ∑ j ∈ Finset.range (i+1), Border.kernel.P i j = 1 := by
  have e := Border.spectrum i (Border.tuples 0)
  rw [Border.ones] at e
  simpa [Border.tuples,Border.poly,Border.kernel] using e

end
end EllipticRank.Forms
