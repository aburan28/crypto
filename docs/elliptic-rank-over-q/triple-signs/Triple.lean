import Mathlib.LinearAlgebra.LinearIndependent.Lemmas
import Mathlib.Algebra.Field.ZMod
import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point
import Mathlib.Tactic.NormNum.IsSquare
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Abel

namespace EllipticRank.Triple
open WeierstrassCurve.Affine
open WeierstrassCurve.Affine.Point

def n : ℚ := 719688001
def curve : WeierstrassCurve.Affine ℚ := ⟨0,0,0,-n^2,0⟩
abbrev G := curve.Point

def px : ℚ := -22102539492243062078382719232/31645628849069463361
def py : ℚ := 816699398794440551004792998748146404499952/178020737270713303181774608609
def qx : ℚ := 122281126173902596967978689/166866107033535361
def qy : ℚ := 254743462147514129710596593543485774560/68163550056940409816120641

theorem onP : curve.Nonsingular px py := by
  norm_num [nonsingular_iff',equation_iff,curve,n,px,py]

theorem onQ : curve.Nonsingular qx qy := by
  norm_num [nonsingular_iff',equation_iff,curve,n,qx,qy]

def P : G := .some _ _ onP
def Q : G := .some _ _ onQ

def value : G → ℚ
  | .zero => 1
  | .some x _ _ => x-n

theorem eqn {x y : ℚ} (h : curve.Nonsingular x y) : y^2 = x^3-n^2*x := by
  simpa [equation_iff,curve,sub_eq_add_neg] using h.1

theorem double (R : G) : IsSquare (value (R+R)) := by
  cases R with
  | zero => exact IsSquare.one
  | some x y h =>
    by_cases e : y = curve.negY x y
    · rw [add_self_of_Y_eq e]
      exact IsSquare.one
    rw [add_self_of_Y_ne e,value]
    have hy : y ≠ 0 := by intro z; apply e; simp [curve,negY,z]
    refine ⟨(x^2-2*n*x-n^2)/(2*y),?_⟩
    rw [slope,ite_eq_left rfl,ite_eq_right e]
    simp only [addX,curve,negY,mul_zero,zero_mul,
      sub_zero,add_zero]
    rw [show y - -y = 2*y by ring]
    field_simp
    linear_combination (-8*x-4*n) * eqn h

def avoids (x y : ℚ) :=
  ¬ IsSquare (x-n) ∧ ∀ t : ℚ, t = 0 ∨ t = n ∨ t = -n →
    x ≠ t ∧ ¬ IsSquare ((y/(x-t))^2-x-t-n)

theorem avoidP : avoids px py := by
  constructor
  · norm_num [px,n]
  · rintro t (rfl|rfl|rfl) <;> norm_num [px,py,n]

theorem avoidQ : avoids qx qy := by
  constructor
  · norm_num [qx,n]
  · rintro t (rfl|rfl|rfl) <;> norm_num [qx,qy,n]

def sx : ℚ := -1407907646592677278197441433640618067217/41387319986744194223094684757969
def sy : ℚ := -1116382330132845402835484689973685117807083194735217698215168/266256952699112332791839595887991060813215996953

theorem avoidSum : avoids sx sy := by
  constructor
  · norm_num [sx,n]
  · rintro t (rfl|rfl|rfl) <;> norm_num [sx,sy,n]

theorem roots {x y : ℚ} (h : curve.Nonsingular x y)
    (ht : (Point.some x y h : G) + .some x y h = 0) :
    y = 0 ∧ (x = 0 ∨ x = n ∨ x = -n) := by
  have a : y = curve.negY x y := by
    by_contra ne
    rw [add_self_of_Y_ne ne] at ht
    exact some_ne_zero _ ht
  simp [negY,curve] at a
  have b : y=0 := by linarith
  have e : x * (x-n) * (x+n) = 0 := by linear_combination -eqn h + y*b
  rw [mul_eq_zero,mul_eq_zero,sub_eq_zero,add_eq_zero_iff_eq_neg,or_assoc] at e
  exact ⟨b,e⟩

def blocked (R : G) := ∀ T : G, T+T=0 → ¬ IsSquare (value (R+T))

theorem block {x y : ℚ} (h : curve.Nonsingular x y) (a : avoids x y) :
    blocked (.some x y h) := by
  intro T ht
  cases T with
  | zero => exact a.1
  | some t v hv =>
    obtain ⟨rfl,b⟩ := roots hv ht
    obtain ⟨ne,z⟩ := a.2 t b
    rw [add_of_X_ne ne,value,slope,ite_eq_right ne]
    simpa [curve,addX] using z

theorem blockSum : blocked (P+Q) := by
  have ne : px ≠ qx := by norm_num [px,qx]
  rw [P,Q,add_of_X_ne ne]
  apply block
  have ex : curve.addX px qx (curve.slope px qx py qy) = sx := by
    norm_num [slope,ne,addX,curve,px,qx,py,qy,sx]
  have ey : curve.addY px qx py (curve.slope px qx py qy) = sy := by
    norm_num [slope,ne,addY,negY,negAddY,addX,curve,px,qx,py,qy,sy]
  rw [ex,ey]
  exact avoidSum

theorem noFour (R : G) (ht : (R+R)+(R+R) = 0) : R+R = 0 := by
  have sq := double R
  cases R with
  | zero => rfl
  | some x y h =>
    by_cases e : y = curve.negY x y
    · exact add_self_of_Y_eq e
    rw [add_self_of_Y_ne e] at ht sq ⊢
    have hy : y ≠ 0 := by intro z; apply e; simp [curve,negY,z]
    have a : IsSquare (curve.addX x x (curve.slope x x y y)) := by
      refine ⟨(x^2+n^2)/(2*y),?_⟩
      rw [slope,ite_eq_left rfl,ite_eq_right e]
      simp only [addX,curve,negY,mul_zero,zero_mul,sub_zero,add_zero]
      rw [show y - -y = 2*y by ring]
      field_simp
      linear_combination (-8*x) * eqn h
    rw [value] at sq
    rcases (roots _ ht).2 with k|k|k
    · rw [k] at sq; norm_num [n] at sq
    · rw [k] at a; norm_num [n] at a
    · rw [k] at sq; norm_num [n] at sq

theorem halves (a b : ℤ) (h : (a • P + b • Q) + (a • P + b • Q) = 0) :
    a%2=0 ∧ b%2=0 ∧
    ((a/2) • P + (b/2) • Q) + ((a/2) • P + (b/2) • Q) = 0 := by
  let R := (a/2) • P + (b/2) • Q
  let S := (a%2) • P + (b%2) • Q
  let T := a • P + b • Q
  have eq : R+R+S = T := by
    unfold R S T
    rw [show (a/2) • P + (b/2) • Q + ((a/2) • P + (b/2) • Q) + ((a%2) • P + (b%2) • Q) =
        ((a/2) • P + (a/2) • P + (a%2) • P) + ((b/2) • Q + (b/2) • Q + (b%2) • Q) by abel]
    rw [← add_zsmul,← add_zsmul,← add_zsmul,← add_zsmul,
      show a/2+a/2+a%2=a by omega,show b/2+b/2+b%2=b by omega]
  have nb : ¬blocked S := by
    intro bad
    apply bad (-T) (by rw [← neg_add,h,_root_.neg_zero])
    rw [← eq,show S + -(R+R+S) = -R + -R by abel]
    exact double _
  have ra : a%2=0 ∨ a%2=1 := by omega
  have rb : b%2=0 ∨ b%2=1 := by omega
  unfold S at nb eq
  rcases ra with ha|ha <;> rcases rb with hb|hb <;>
    simp only [ha,hb,zero_zsmul,one_zsmul,zero_add,add_zero] at nb eq
  · exact ⟨ha,hb,noFour R (by rw [eq]; exact h)⟩
  · exact (nb (block onQ avoidQ)).elim
  · exact (nb (block onP avoidP)).elim
  · exact (nb blockSum).elim

theorem independent (a b : ℤ) (h : a • P + b • Q = 0) : a = 0 ∧ b = 0 := by
  suffices ∀ m : ℕ, ∀ i j : ℤ, i.natAbs + j.natAbs = m →
      (i • P + j • Q) + (i • P + j • Q) = 0 → i = 0 ∧ j = 0 from
    this _ a b rfl (by rw [h,zero_add])
  intro m
  induction m using Nat.strong_induction_on with
  | h m ih =>
    intro i j size e
    by_cases z : m = 0
    · omega
    obtain ⟨ri,rj,half⟩ := halves i j e
    obtain ⟨hi,hj⟩ := ih ((i/2).natAbs + (j/2).natAbs) (by omega) _ _ rfl half
    omega

theorem rankTwo : LinearIndependent ℤ ![P,Q] := by
  apply Fintype.linearIndependent_iff.mpr
  intro f h i
  rw [Fin.sum_univ_two] at h
  obtain ⟨a,b⟩ := independent (f 0) (f 1) h
  exact ((show ∀ j : Fin 2, j = 0 ∨ j = 1 by decide) i).elim (fun e => e.symm ▸ a) (fun e => e.symm ▸ b)

abbrev F := ZMod 2
variable {I : Type} [Fintype I] [DecidableEq I]

-- A=1, all pair bits zero and all distinct triple bits t.
def entry (t : F) (i j : I) : F :=
  if i=j then 1 else ∑ _k ∈ (Finset.univ.erase i).erase j, t

theorem coeff (t : F) {i j : I} (h : i ≠ j) :
    entry t i j = (Fintype.card I : F) * t := by
  have mem : j ∈ (Finset.univ.erase i) := by simp [Ne.symm h]
  have a := Finset.card_pos.mpr ⟨j,mem⟩
  rw [Finset.card_erase_of_mem (Finset.mem_univ i),Finset.card_univ] at a
  rw [entry,ite_eq_right h,Finset.sum_const,Finset.card_erase_of_mem mem,
    Finset.card_erase_of_mem (Finset.mem_univ i),Finset.card_univ,nsmul_eq_mul]
  rw [Nat.cast_sub a,Nat.cast_sub (by omega : 1 ≤ Fintype.card I),Nat.cast_one]
  rw [sub_sub,show (1:F)+1=0 by decide,sub_zero]

def kernel (t : F) (x : I → F) := ∀ i, ∑ j, entry t i j * x j = 0

theorem identity {t : F} (h : (Fintype.card I : F)*t = 0) (x : I → F) :
    kernel t x ↔ x = 0 := by
  have e (i j : I) : entry t i j = if i=j then 1 else 0 := by
    by_cases a : i=j
    · simp [entry,a]
    · rw [coeff t a,h,ite_eq_right a]
  simp [kernel,e,funext_iff]

theorem allOnes {t : F} (h : (Fintype.card I : F)*t = 1) [Nonempty I] (x : I → F) :
    kernel t x ↔ ∑ j, x j = 0 := by
  have e (i j : I) : entry t i j = 1 := by
    by_cases a : i=j
    · simp [entry,a]
    · rw [coeff t a,h]
  simp [kernel,e]

end EllipticRank.Triple
