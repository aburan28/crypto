module
public import Mathlib.Algebra.Algebra.Equiv
public import Mathlib.Algebra.Ring.Commute
public import Mathlib.Algebra.Ring.Int.Units
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination
public import Mathlib.FieldTheory.Galois.Basic
public import Mathlib.FieldTheory.SplittingField.Construction
public import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point
public import IntegralProjector
public import CurveSquaresAPI002
public import Mathlib.GroupTheory.PGroup
public import Mathlib.Algebra.CharP.Algebra
public import Mathlib.Algebra.Ring.Int.Parity
public import Mathlib.RingTheory.Etale.Kaehler
public import Mathlib.RingTheory.Etale.Field
public import Mathlib.Algebra.Polynomial.Derivation
public import Mathlib.RingTheory.Localization.FractionRing
public section
namespace ActualRootSign
variable {K L : Type*} [Field K] [Field L] [Algebra K L]

theorem root_ne_zero (a:K) (y:L) (ha:a≠0) (hroot:y^2=algebraMap K L a) : y≠0 := by
  intro hy
  have h : algebraMap K L a=0 := by rw [←hroot,hy,zero_pow (by decide)]
  exact ((isUnit_iff_ne_zero.mpr ha).map (algebraMap K L)).ne_zero h

theorem automorphism_root_eq_or_neg (a:K) (y:L) (hroot:y^2=algebraMap K L a)
    (σ : L ≃ₐ[K] L) : σ y=y ∨ σ y=-y := by
  apply sq_eq_sq_iff_eq_or_eq_neg.mp
  calc (σ y)^2=σ (y^2) := (map_pow σ y 2).symm
    _=σ (algebraMap K L a) := congrArg σ hroot
    _=algebraMap K L a := σ.commutes a
    _=y^2 := hroot.symm

noncomputable def signValue (y:L) (σ : L ≃ₐ[K] L) : ℤˣ := by
  classical
  exact if σ y=y then 1 else -1

theorem signValue_spec (a:K) (y:L) (hroot:y^2=algebraMap K L a)
    (σ : L ≃ₐ[K] L) : σ y=((signValue y σ:ℤ):L)*y := by
  classical
  unfold signValue
  split_ifs with h
  · simpa using h
  · have hn := (automorphism_root_eq_or_neg a y hroot σ).resolve_left h
    simpa using hn

theorem sign_cast_injective (h2 : (2:L)≠0) :
    Function.Injective (fun s:ℤˣ=>((s:ℤ):L)) := by
  intro s t h
  rcases Int.units_eq_one_or s with rfl | rfl <;>
    rcases Int.units_eq_one_or t with rfl | rfl
  · rfl
  · have he : (1:L)=-1 := by simpa using h
    exfalso
    apply h2
    linear_combination he
  · have he : (-1:L)=1 := by simpa using h
    exfalso
    apply h2
    linear_combination -he
  · rfl

theorem eigen_sign_unique (y:L) (hy:y≠0) (h2 : (2:L)≠0) {s t:ℤˣ}
    (he : ((s:ℤ):L)*y=((t:ℤ):L)*y) : s=t :=
  sign_cast_injective h2 (mul_right_cancel₀ hy he)

theorem signValue_mul (a:K) (y:L) (hy:y≠0) (hroot:y^2=algebraMap K L a)
    (h2 : (2:L)≠0) (σ τ : L ≃ₐ[K] L) :
    signValue y (σ*τ)=signValue y σ*signValue y τ := by
  apply eigen_sign_unique y hy h2
  calc ((signValue y (σ*τ):ℤ):L)*y=(σ*τ) y := (signValue_spec a y hroot _).symm
    _=σ (τ y) := AlgEquiv.mul_apply _ _ _
    _=σ (((signValue y τ:ℤ):L)*y) := congrArg σ (signValue_spec a y hroot τ)
    _=((signValue y τ:ℤ):L)*σ y := by rw [map_mul,map_intCast]
    _=((signValue y τ:ℤ):L)*(((signValue y σ:ℤ):L)*y) := by rw [signValue_spec a y hroot σ]
    _=((signValue y σ*signValue y τ:ℤˣ):ℤ)*y := by
      simp only [Units.val_mul,Int.cast_mul]
      ring

noncomputable def rootSignCharacter (a:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L a) (h2 : (2:L)≠0) : (L ≃ₐ[K] L) →* ℤˣ where
  toFun := signValue y
  map_one' := by
    classical
    simp [signValue]
  map_mul' := signValue_mul a y hy hroot h2

theorem rootSignCharacter_spec (a:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L a) (h2 : (2:L)≠0) (σ : L ≃ₐ[K] L) :
    σ y=(((rootSignCharacter a y hy hroot h2) σ:ℤ):L)*y :=
  signValue_spec a y hroot σ
theorem base_root_sign_trivial (a c:K) (hy:algebraMap K L c≠0)
    (hroot:(algebraMap K L c)^2=algebraMap K L a) (h2:(2:L)≠0) :
    rootSignCharacter a (algebraMap K L c) hy hroot h2=1 := by
  classical
  apply MonoidHom.ext
  intro σ
  change signValue (algebraMap K L c) σ=1
  simp [signValue]

theorem rootSigns_eq_iff_fixed_product (a b:K) (y z:L) (hy:y≠0) (hz:z≠0)
    (hya:y^2=algebraMap K L a) (hzb:z^2=algebraMap K L b) (h2:(2:L)≠0) :
    rootSignCharacter a y hy hya h2=rootSignCharacter b z hz hzb h2 ↔
    ∀ σ:L≃ₐ[K] L,σ (y*z)=y*z := by
  constructor
  · intro hχ σ
    have hc := congrArg (fun χ:(L≃ₐ[K] L)→*ℤˣ=>χ σ) hχ
    change signValue y σ=signValue z σ at hc
    have ey := signValue_spec a y hya σ
    have ez := signValue_spec b z hzb σ
    rw [←hc] at ez
    have hs : ((signValue y σ:ℤ):L)*((signValue y σ:ℤ):L)=1 := by
      rcases Int.units_eq_one_or (signValue y σ) with h | h <;> simp [h]
    calc σ (y*z)=σ y*σ z := map_mul σ y z
      _=(((signValue y σ:ℤ):L)*((signValue y σ:ℤ):L))*(y*z) := by rw [ey,ez]; ring
      _=y*z := by rw [hs,one_mul]
  · intro hfix
    apply MonoidHom.ext
    intro σ
    change signValue y σ=signValue z σ
    apply sign_cast_injective h2
    let c:L := ((signValue y σ:ℤ):L)
    let d:L := ((signValue z σ:ℤ):L)
    change c=d
    have ey : σ y=c*y := signValue_spec a y hya σ
    have ez : σ z=d*z := signValue_spec b z hzb σ
    have hd : d*d=1 := by
      dsimp [d]
      rcases Int.units_eq_one_or (signValue z σ) with h | h <;> simp [h]
    have hcd : c*d=1 := by
      apply mul_right_cancel₀ (mul_ne_zero hy hz)
      calc (c*d)*(y*z)=σ (y*z) := by rw [map_mul,ey,ez]; ring
        _=y*z := hfix σ
        _=1*(y*z) := (one_mul _).symm
    calc c=c*(d*d) := by rw [hd,mul_one]
      _=(c*d)*d := by ring
      _=d := by rw [hcd,one_mul]

theorem rootSigns_eq_iff_square_product [FiniteDimensional K L] [IsGalois K L]
    (a b:K) (y z:L) (hy:y≠0) (hz:z≠0)
    (hya:y^2=algebraMap K L a) (hzb:z^2=algebraMap K L b) (h2:(2:L)≠0) :
    rootSignCharacter a y hy hya h2=rootSignCharacter b z hz hzb h2 ↔ IsSquare (a*b) := by
  rw [rootSigns_eq_iff_fixed_product a b y z hy hz hya hzb h2]
  constructor
  · intro hfix
    have hm : y*z ∈ Set.range (algebraMap K L) :=
      (IsGalois.mem_range_algebraMap_iff_fixed (y*z)).mpr hfix
    obtain ⟨c,hc⟩ := hm
    refine ⟨c,?_⟩
    apply (algebraMap K L).injective
    calc algebraMap K L (a*b)=(algebraMap K L a)*(algebraMap K L b) := map_mul _ _ _
      _=(y*z)*(y*z) := by rw [←hya,←hzb]; ring
      _=algebraMap K L (c*c) := by rw [map_mul,hc]
  · rintro ⟨c,hc⟩
    have he : (y*z)^2=(algebraMap K L c)^2 := by
      calc (y*z)^2=y^2*z^2 := mul_pow _ _ _
        _=algebraMap K L (a*b) := by rw [hya,hzb,map_mul]
        _=algebraMap K L (c*c) := congrArg (algebraMap K L) hc
        _=(algebraMap K L c)^2 := by rw [map_mul,pow_two]
    intro σ
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp he with h | h
    · rw [h,σ.commutes]
    · rw [h,map_neg,σ.commutes]

theorem rootSigns_ne_of_nonsquare_product [FiniteDimensional K L] [IsGalois K L]
    (a b:K) (y z:L) (hy:y≠0) (hz:z≠0)
    (hya:y^2=algebraMap K L a) (hzb:z^2=algebraMap K L b) (h2:(2:L)≠0)
    (hn:¬IsSquare (a*b)) :
    rootSignCharacter a y hy hya h2≠rootSignCharacter b z hz hzb h2 := by
  intro h
  exact hn ((rootSigns_eq_iff_square_product a b y z hy hz hya hzb h2).mp h)

theorem rootSign_nontrivial_of_nonsquare [FiniteDimensional K L] [IsGalois K L]
    (a:K) (y:L) (hy:y≠0) (hya:y^2=algebraMap K L a) (h2:(2:L)≠0)
    (hn:¬IsSquare a) : rootSignCharacter a y hy hya h2≠1 := by
  have hroot1 : (1:L)^2=algebraMap K L (1:K) := by simp
  have hc1 : rootSignCharacter (1:K) (1:L) one_ne_zero hroot1 h2=1 := by
    apply MonoidHom.ext
    intro σ
    change signValue (1:L) σ=1
    classical
    simp [signValue]
  have hne := rootSigns_ne_of_nonsquare_product a 1 y 1 hy one_ne_zero hya hroot1 h2
    (by simpa only [mul_one] using hn)
  rw [hc1] at hne
  exact hne

open Polynomial
noncomputable def quadratic (a:K) : K[X] := X^2-C a
noncomputable def radicalPolynomial (S:Finset K) : K[X] := ∏ a ∈ S,quadratic a
abbrev RadicalField (S:Finset K) := (radicalPolynomial S).SplittingField

theorem quadratic_monic (a:K) : (quadratic a).Monic :=
  monic_X_pow_sub_C a (by decide)

theorem quadratic_coprime (a b:K) (hab:a≠b) : IsCoprime (quadratic a) (quadratic b) := by
  refine ⟨C ((b-a)⁻¹),-C ((b-a)⁻¹),?_⟩
  calc C ((b-a)⁻¹)*quadratic a + -C ((b-a)⁻¹)*quadratic b
      =C ((b-a)⁻¹*(b-a)) := by simp only [quadratic,map_mul,map_sub]; ring
    _=1 := by rw [inv_mul_cancel₀ (sub_ne_zero.mpr (Ne.symm hab)),map_one]

theorem radicalPolynomial_monic (S:Finset K) : (radicalPolynomial S).Monic :=
  monic_prod_of_monic S quadratic (fun a _=>quadratic_monic a)

theorem radicalPolynomial_separable (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0) :
    (radicalPolynomial S).Separable := by
  apply separable_prod'
  · intro a ha b hb hab
    exact quadratic_coprime a b hab
  · intro a ha
    apply separable_X_pow_sub_C a h2
    intro he
    exact h0 (he ▸ ha)

theorem radicalField_finiteDimensional (S:Finset K) : FiniteDimensional K (RadicalField S) := by
  infer_instance

theorem radicalField_isGalois (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0) :
    IsGalois K (RadicalField S) :=
  IsGalois.of_separable_splitting_field (radicalPolynomial_separable S h0 h2)

theorem radicalField_root_exists (S:Finset K) (a:K) (ha:a∈S) :
    ∃ y:RadicalField S,y^2=algebraMap K (RadicalField S) a := by
  have hdiv : quadratic a ∣ radicalPolynomial S := Finset.dvd_prod_of_mem quadratic ha
  have hpn : radicalPolynomial S≠0 := (radicalPolynomial_monic S).ne_zero
  have hpmap : (radicalPolynomial S).map (algebraMap K (RadicalField S))≠0 := map_ne_zero hpn
  have hdivmap := (map_dvd_map' (algebraMap K (RadicalField S))).mpr hdiv
  have hs := (Polynomial.SplittingField.splits (radicalPolynomial S)).of_dvd hpmap hdivmap
  have hdeg : ((quadratic a).map (algebraMap K (RadicalField S))).degree≠0 := by
    apply degree_ne_of_natDegree_ne
    rw [natDegree_map]
    simp only [quadratic,natDegree_X_pow_sub_C]
    decide
  obtain ⟨y,hy⟩ := hs.exists_eval_eq_zero hdeg
  refine ⟨y,sub_eq_zero.mp ?_⟩
  simpa [quadratic] using hy

noncomputable def chosenRadical (S:Finset K) (a:S) : RadicalField S :=
  Classical.choose (radicalField_root_exists S a.val a.property)

theorem chosenRadical_sq (S:Finset K) (a:S) :
    (chosenRadical S a)^2=algebraMap K (RadicalField S) a.val :=
  Classical.choose_spec (radicalField_root_exists S a.val a.property)

theorem chosenRadical_ne_zero (S:Finset K) (h0:(0:K)∉S) (a:S) : chosenRadical S a≠0 := by
  apply root_ne_zero a.val (chosenRadical S a) _ (chosenRadical_sq S a)
  intro h
  exact h0 (h ▸ a.property)

theorem radicalField_char_ne_two (S:Finset K) (h2:(2:K)≠0) : (2:RadicalField S)≠0 := by
  intro h
  apply h2
  apply (algebraMap K (RadicalField S)).injective
  rw [map_ofNat,map_zero]
  exact h

theorem radicalAut_finite (S:Finset K) : Finite (RadicalField S≃ₐ[K] RadicalField S) := by
  infer_instance

noncomputable def radicalCharacter (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0) (a:S) :
    (RadicalField S≃ₐ[K] RadicalField S)→*ℤˣ :=
  rootSignCharacter a.val (chosenRadical S a) (chosenRadical_ne_zero S h0 a)
    (chosenRadical_sq S a) (radicalField_char_ne_two S h2)

theorem radicalCharacter_spec (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (a:S) (σ:RadicalField S≃ₐ[K] RadicalField S) :
    σ (chosenRadical S a)=(((radicalCharacter S h0 h2 a σ):ℤ):RadicalField S)*chosenRadical S a :=
  rootSignCharacter_spec a.val (chosenRadical S a) (chosenRadical_ne_zero S h0 a)
    (chosenRadical_sq S a) (radicalField_char_ne_two S h2) σ

theorem radicalCharacter_ne (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (a b:S) (hn:¬IsSquare (a.val*b.val)) :
    radicalCharacter S h0 h2 a≠radicalCharacter S h0 h2 b := by
  let : IsGalois K (RadicalField S) := radicalField_isGalois S h0 h2
  exact rootSigns_ne_of_nonsquare_product a.val b.val (chosenRadical S a) (chosenRadical S b)
    (chosenRadical_ne_zero S h0 a) (chosenRadical_ne_zero S h0 b)
    (chosenRadical_sq S a) (chosenRadical_sq S b) (radicalField_char_ne_two S h2) hn

theorem radicalCharacter_nontrivial (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (a:S) (hn:¬IsSquare a.val) : radicalCharacter S h0 h2 a≠1 := by
  let : IsGalois K (RadicalField S) := radicalField_isGalois S h0 h2
  exact rootSign_nontrivial_of_nonsquare a.val (chosenRadical S a) (chosenRadical_ne_zero S h0 a)
    (chosenRadical_sq S a) (radicalField_char_ne_two S h2) hn

open WeierstrassCurve.Affine
open scoped Classical
noncomputable def shortModel (a b:K) : WeierstrassCurve.Affine K := ⟨0,0,0,a,b⟩

noncomputable def pointAutMap (W:WeierstrassCurve.Affine K) (σ:L≃ₐ[K] L) :
    (W.baseChange L).Point →+ (W.baseChange L).Point :=
  WeierstrassCurve.Affine.Point.map (W':=W) σ.toAlgHom

theorem pointAutMap_one (W:WeierstrassCurve.Affine K) (P:(W.baseChange L).Point) :
    pointAutMap W (1:L≃ₐ[K] L) P=P := by cases P <;> rfl

theorem pointAutMap_mul (W:WeierstrassCurve.Affine K) (σ τ:L≃ₐ[K] L)
    (P:(W.baseChange L).Point) : pointAutMap W (σ*τ) P=pointAutMap W σ (pointAutMap W τ P) := by
  cases P <;> rfl

theorem rootPoint_nonsingular (a b x:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L (x^3+a*x+b)) (h2:(2:L)≠0) :
    ((shortModel a b).baseChange L).Nonsingular (algebraMap K L x) y := by
  apply (nonsingular_iff' _ _).mpr
  constructor
  · rw [equation_iff]
    simpa [shortModel,WeierstrassCurve.baseChange,WeierstrassCurve.map] using hroot
  · right
    simpa [shortModel,WeierstrassCurve.baseChange,WeierstrassCurve.map] using mul_ne_zero h2 hy

noncomputable def rootPoint (a b x:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L (x^3+a*x+b)) (h2:(2:L)≠0) :
    ((shortModel a b).baseChange L).Point :=
  Point.some _ _ (rootPoint_nonsingular a b x y hy hroot h2)

theorem rootPoint_ne_zero (a b x:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L (x^3+a*x+b)) (h2:(2:L)≠0) :
    rootPoint a b x y hy hroot h2≠0 := Point.some_ne_zero _

theorem rootPoint_eigen (a b x:K) (y:L) (hy:y≠0)
    (hroot:y^2=algebraMap K L (x^3+a*x+b)) (h2:(2:L)≠0) (σ:L≃ₐ[K] L) :
    pointAutMap (shortModel a b) σ (rootPoint a b x y hy hroot h2)=
      (rootSignCharacter (x^3+a*x+b) y hy hroot h2 σ:ℤ) • rootPoint a b x y hy hroot h2 := by
  have he := rootSignCharacter_spec (x^3+a*x+b) y hy hroot h2 σ
  rcases Int.units_eq_one_or (rootSignCharacter (x^3+a*x+b) y hy hroot h2 σ) with h | h
  · simp only [h,Units.val_one,Int.cast_one,one_mul] at he
    simp only [h,Units.val_one,one_zsmul]
    unfold pointAutMap rootPoint
    rw [Point.map_some,Point.some.injEq]
    exact ⟨σ.commutes x,he⟩
  · simp only [h,Units.val_neg,Units.val_one,Int.cast_neg,Int.cast_one,neg_one_mul] at he
    simp only [h,Units.val_neg,Units.val_one,neg_one_smul]
    unfold pointAutMap rootPoint
    rw [Point.map_some,Point.neg_some,Point.some.injEq]
    constructor
    · exact σ.commutes x
    · simpa [WeierstrassCurve.Affine.negY,shortModel,WeierstrassCurve.baseChange,
        WeierstrassCurve.map] using he

noncomputable def radicalPoint (a b x:K) (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (hx:x^3+a*x+b∈S) : ((shortModel a b).baseChange (RadicalField S)).Point :=
  rootPoint a b x (chosenRadical S ⟨x^3+a*x+b,hx⟩)
    (chosenRadical_ne_zero S h0 _) (chosenRadical_sq S _) (radicalField_char_ne_two S h2)

theorem radicalPoint_eigen (a b x:K) (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (hx:x^3+a*x+b∈S) (σ:RadicalField S≃ₐ[K] RadicalField S) :
    pointAutMap (shortModel a b) σ (radicalPoint a b x S h0 h2 hx)=
      (radicalCharacter S h0 h2 ⟨x^3+a*x+b,hx⟩ σ:ℤ) • radicalPoint a b x S h0 h2 hx :=
  rootPoint_eigen a b x (chosenRadical S ⟨x^3+a*x+b,hx⟩)
    (chosenRadical_ne_zero S h0 _) (chosenRadical_sq S _) (radicalField_char_ne_two S h2) σ

theorem actual_relation_annihilator_eq {I:Type*} [Fintype I]
    (a b:K) (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (x:I→K) (hx:∀i,x i^3+a*x i+b∈S) (n:I→ℤ)
    (hrel:∑ i:I,n i • radicalPoint a b (x i) S h0 h2 (hx i)=0)
    (j:I) (hns:∀i,i≠j → ¬IsSquare ((x i^3+a*x i+b)*(x j^3+a*x j+b))) :
    ((Nat.card (RadicalField S≃ₐ[K] RadicalField S):ℤ)*n j) •
      radicalPoint a b (x j) S h0 h2 (hx j)=0 := by
  let G := RadicalField S≃ₐ[K] RadicalField S
  let : Fintype G := Fintype.ofFinite G
  let ψ : I→G→*ℤˣ := fun i=>radicalCharacter S h0 h2 ⟨x i^3+a*x i+b,hx i⟩
  let ρ : G→((shortModel a b).baseChange (RadicalField S)).Point →+
      ((shortModel a b).baseChange (RadicalField S)).Point := pointAutMap (shortModel a b)
  let P : I→((shortModel a b).baseChange (RadicalField S)).Point :=
    fun i=>radicalPoint a b (x i) S h0 h2 (hx i)
  have heigen : ∀g i,ρ g (P i)=(ψ i g:ℤ) • P i := by
    intro g i
    exact radicalPoint_eigen a b (x i) S h0 h2 (hx i) g
  have hsep : ∀i,i≠j → ψ i≠ψ j := by
    intro i hij
    exact radicalCharacter_ne S h0 h2 _ _ (hns i hij)
  have H := IntegralSignProjector.projected_relation ψ ρ P n heigen hrel j hsep
  rw [←mul_smul] at H
  simpa only [Nat.card_eq_fintype_card] using H

theorem actual_relation_nonzero_annihilator {I:Type*} [Fintype I]
    (a b:K) (S:Finset K) (h0:(0:K)∉S) (h2:(2:K)≠0)
    (x:I→K) (hx:∀i,x i^3+a*x i+b∈S) (n:I→ℤ)
    (hrel:∑ i:I,n i • radicalPoint a b (x i) S h0 h2 (hx i)=0)
    (j:I) (hns:∀i,i≠j → ¬IsSquare ((x i^3+a*x i+b)*(x j^3+a*x j+b)))
    (hn:n j≠0) : ∃k:ℤ,k≠0 ∧ k • radicalPoint a b (x j) S h0 h2 (hx j)=0 := by
  refine ⟨(Nat.card (RadicalField S≃ₐ[K] RadicalField S):ℤ)*n j,?_,
    actual_relation_annihilator_eq a b S h0 h2 x hx n hrel j hns⟩
  apply mul_ne_zero _ hn
  let : Fintype (RadicalField S≃ₐ[K] RadicalField S) := Fintype.ofFinite _
  rw [Nat.card_eq_fintype_card]
  exact_mod_cast (Fintype.card_ne_zero : Fintype.card (RadicalField S≃ₐ[K] RadicalField S)≠0)

end ActualRootSign
#print axioms ActualRootSign.root_ne_zero
#print axioms ActualRootSign.automorphism_root_eq_or_neg
#print axioms ActualRootSign.signValue_spec
#print axioms ActualRootSign.sign_cast_injective
#print axioms ActualRootSign.eigen_sign_unique
#print axioms ActualRootSign.signValue_mul
#print axioms ActualRootSign.rootSignCharacter_spec

#print axioms ActualRootSign.base_root_sign_trivial

#print axioms ActualRootSign.rootSigns_eq_iff_fixed_product

#print axioms ActualRootSign.rootSigns_eq_iff_square_product

#print axioms ActualRootSign.rootSigns_ne_of_nonsquare_product

#print axioms ActualRootSign.rootSign_nontrivial_of_nonsquare

#print axioms ActualRootSign.quadratic_monic

#print axioms ActualRootSign.quadratic_coprime

#print axioms ActualRootSign.radicalPolynomial_monic

#print axioms ActualRootSign.radicalPolynomial_separable

#print axioms ActualRootSign.radicalField_finiteDimensional

#print axioms ActualRootSign.radicalField_isGalois

#print axioms ActualRootSign.radicalField_root_exists

#print axioms ActualRootSign.chosenRadical_sq

#print axioms ActualRootSign.chosenRadical_ne_zero

#print axioms ActualRootSign.radicalField_char_ne_two

#print axioms ActualRootSign.radicalAut_finite

#print axioms ActualRootSign.radicalCharacter_spec

#print axioms ActualRootSign.radicalCharacter_ne

#print axioms ActualRootSign.radicalCharacter_nontrivial

#print axioms ActualRootSign.pointAutMap_one

#print axioms ActualRootSign.pointAutMap_mul

#print axioms ActualRootSign.rootPoint_nonsingular

#print axioms ActualRootSign.rootPoint_ne_zero

#print axioms ActualRootSign.rootPoint_eigen

#print axioms ActualRootSign.radicalPoint_eigen

#print axioms ActualRootSign.actual_relation_annihilator_eq

#print axioms ActualRootSign.actual_relation_nonzero_annihilator

namespace ActualScaledFamily
open Polynomial ActualRootSign
open scoped Classical
variable {B:Type*} [Field B]
abbrev RationalField (B:Type*) [Field B] := FractionRing B[X]
noncomputable def constants : B →+* RationalField B := (algebraMap B[X] (RationalField B)).comp C
noncomputable def coordinate (t:B) : RationalField B := algebraMap B[X] (RationalField B) (C t*X)
noncomputable def radicand (a b t:B) : RationalField B :=
  coordinate t^3+constants a*coordinate t+constants b

theorem radicand_eq_polynomial (a b t:B) : radicand a b t=
    algebraMap B[X] (RationalField B) ((CoverageSquareClass.cubic a b).comp (C t*X)) := by
  rw [CoverageSquareClass.cubic_formula]
  simp [radicand,coordinate,constants]

theorem radicand_not_square (a b t:B) (ht:t≠0) : ¬IsSquare (radicand a b t) := by
  rw [radicand_eq_polynomial]
  exact CoverageSquareClass.scaled_cubic_fraction_not_square a b t ht

theorem radicand_ne_zero (a b t:B) (ht:t≠0) : radicand a b t≠0 := by
  intro h
  apply radicand_not_square a b t ht
  rw [h]
  exact ⟨0,by simp⟩

theorem radicand_pair_not_square (a b t u:B) (ha:a≠0) (ht:t≠0) (hu:u≠0)
    (hne:u≠t) (hneg:u≠-t) [(CoverageSquareClass.shortCurve a b).IsElliptic] :
    ¬IsSquare (radicand a b t*radicand a b u) := by
  intro hs
  apply CoverageSquareClass.scaled_pair_fraction_not_square (F:=RationalField B) a b t u ha ht hu hne hneg
  rw [map_mul,←radicand_eq_polynomial,←radicand_eq_polynomial]
  exact hs

noncomputable def radicandSet (a b:B) (T:Finset B) : Finset (RationalField B) := T.image (radicand a b)

theorem radicandSet_nonzero (a b:B) (T:Finset B) (hT:∀t∈T,t≠0) :
    (0:RationalField B)∉radicandSet a b T := by
  intro h
  obtain ⟨t,ht,he⟩ := Finset.mem_image.mp h
  exact radicand_ne_zero a b t (hT t ht) he

theorem rationalField_char_ne_two (h2:(2:B)≠0) : (2:RationalField B)≠0 := by
  intro h
  apply h2
  apply constants.injective
  rw [map_ofNat,map_zero]
  exact h
noncomputable def familyPoint (a b:B) (T:Finset B) (hT:∀t∈T,t≠0) (h2:(2:B)≠0) (t:T) :
    ((shortModel (constants a) (constants b)).baseChange (RadicalField (radicandSet a b T))).Point :=
  radicalPoint (constants a) (constants b) (coordinate t.val) (radicandSet a b T)
    (radicandSet_nonzero a b T hT) (rationalField_char_ne_two h2)
    (by exact Finset.mem_image.mpr ⟨t.val,t.property,rfl⟩)

theorem familyPoint_ne_zero (a b:B) (T:Finset B) (hT:∀t∈T,t≠0) (h2:(2:B)≠0) (t:T) :
    familyPoint a b T hT h2 t≠0 := WeierstrassCurve.Affine.Point.some_ne_zero _

theorem actual_scaled_family_annihilator_eq (a b:B) [(CoverageSquareClass.shortCurve a b).IsElliptic]
    (ha:a≠0) (T:Finset B) (hT:∀t∈T,t≠0) (hopp:∀t∈T,∀u∈T,u≠-t) (h2:(2:B)≠0)
    (n:T→ℤ) (hrel:∑t:T,n t • familyPoint a b T hT h2 t=0) (j:T) :
    ((Nat.card (RadicalField (radicandSet a b T)≃ₐ[RationalField B]
      RadicalField (radicandSet a b T)):ℤ)*n j) • familyPoint a b T hT h2 j=0 := by
  let S := radicandSet a b T
  have h0 : (0:RationalField B)∉S := radicandSet_nonzero a b T hT
  have hc2 : (2:RationalField B)≠0 := rationalField_char_ne_two h2
  let x:T→RationalField B := fun i=>coordinate i.val
  have hx : ∀i:T,x i^3+constants a*x i+constants b∈S := by
    intro i
    exact Finset.mem_image.mpr ⟨i.val,i.property,rfl⟩
  have hns : ∀i:T,i≠j → ¬IsSquare
      ((x i^3+constants a*x i+constants b)*(x j^3+constants a*x j+constants b)) := by
    intro i hij
    change ¬IsSquare (radicand a b i.val*radicand a b j.val)
    apply radicand_pair_not_square a b i.val j.val ha (hT i.val i.property) (hT j.val j.property)
    · intro h
      exact hij (Subtype.ext h.symm)
    · exact hopp i.val i.property j.val j.property
  exact actual_relation_annihilator_eq (constants a) (constants b) S h0 hc2 x hx n hrel j hns

theorem actual_scaled_family_nonzero_annihilator (a b:B) [(CoverageSquareClass.shortCurve a b).IsElliptic]
    (ha:a≠0) (T:Finset B) (hT:∀t∈T,t≠0) (hopp:∀t∈T,∀u∈T,u≠-t) (h2:(2:B)≠0)
    (n:T→ℤ) (hrel:∑t:T,n t • familyPoint a b T hT h2 t=0) (j:T) (hn:n j≠0) :
    ∃k:ℤ,k≠0 ∧ k • familyPoint a b T hT h2 j=0 := by
  let G := RadicalField (radicandSet a b T)≃ₐ[RationalField B] RadicalField (radicandSet a b T)
  refine ⟨(Nat.card G:ℤ)*n j,?_,actual_scaled_family_annihilator_eq a b ha T hT hopp h2 n hrel j⟩
  apply mul_ne_zero _ hn
  let : Fintype G := Fintype.ofFinite G
  rw [Nat.card_eq_fintype_card]
  exact_mod_cast (Fintype.card_ne_zero : Fintype.card G≠0)

end ActualScaledFamily
#print axioms ActualScaledFamily.radicand_eq_polynomial
#print axioms ActualScaledFamily.radicand_not_square
#print axioms ActualScaledFamily.radicand_ne_zero
#print axioms ActualScaledFamily.radicand_pair_not_square
#print axioms ActualScaledFamily.radicandSet_nonzero
#print axioms ActualScaledFamily.rationalField_char_ne_two

#print axioms ActualScaledFamily.familyPoint_ne_zero

#print axioms ActualScaledFamily.actual_scaled_family_annihilator_eq

#print axioms ActualScaledFamily.actual_scaled_family_nonzero_annihilator

namespace ActualRootSign
open Polynomial
open scoped Classical
variable {K:Type*} [Field K]

theorem radicalField_rootSet_quadratic (S:Finset K) (y:RadicalField S)
    (hy:y∈(radicalPolynomial S).rootSet (RadicalField S)) :
    ∃a∈S,y^2=algebraMap K (RadicalField S) a := by
  have h := Polynomial.aeval_eq_zero_of_mem_rootSet hy
  have hp : (∏a∈S,(y^2-algebraMap K (RadicalField S) a))=0 := by
    simpa [radicalPolynomial,quadratic] using h
  obtain ⟨a,ha,he⟩ := Finset.prod_eq_zero_iff.mp hp
  exact ⟨a,ha,sub_eq_zero.mp he⟩

theorem radicalAut_square (S:Finset K) (σ:RadicalField S≃ₐ[K] RadicalField S) : σ^2=1 := by
  apply AlgEquiv.coe_toAlgHom_injective
  apply AlgHom.ext_of_adjoin_eq_top
    (Polynomial.IsSplittingField.adjoin_rootSet (RadicalField S) (radicalPolynomial S))
  intro y hy
  change σ (σ y)=y
  obtain ⟨a,ha,he⟩ := radicalField_rootSet_quadratic S y hy
  rcases automorphism_root_eq_or_neg a y he σ with h | h
  · simp only [h]
  · simp only [h,map_neg,neg_neg]

theorem radicalAut_isPGroup (S:Finset K) :
    IsPGroup 2 (RadicalField S≃ₐ[K] RadicalField S) := by
  apply isPGroup_iff_pow_pow_eq_one.mpr
  intro σ
  exact ⟨1,by simpa only [pow_one] using radicalAut_square S σ⟩

theorem radicalAut_card_power_two (S:Finset K) :
    ∃n:ℕ,Nat.card (RadicalField S≃ₐ[K] RadicalField S)=2^n := by
  let : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  exact IsPGroup.iff_card.mp (radicalAut_isPGroup S)

theorem radicalAut_card_cast_ne_zero (S:Finset K) (h2:(2:K)≠0) :
    (Nat.card (RadicalField S≃ₐ[K] RadicalField S):K)≠0 := by
  obtain ⟨n,hn⟩ := radicalAut_card_power_two S
  rw [hn,Nat.cast_pow]
  exact pow_ne_zero n h2

theorem annihilator_cast_ne_zero (S:Finset K) (h2:(2:K)≠0) (n:ℤ) (hn:(n:K)≠0) :
    (((Nat.card (RadicalField S≃ₐ[K] RadicalField S):ℤ)*n:ℤ):K)≠0 := by
  rw [Int.cast_mul,Int.cast_natCast]
  exact mul_ne_zero (radicalAut_card_cast_ne_zero S h2) hn
end ActualRootSign
#print axioms ActualRootSign.radicalField_rootSet_quadratic
#print axioms ActualRootSign.radicalAut_square
#print axioms ActualRootSign.radicalAut_isPGroup
#print axioms ActualRootSign.radicalAut_card_power_two
#print axioms ActualRootSign.radicalAut_card_cast_ne_zero
#print axioms ActualRootSign.annihilator_cast_ne_zero

namespace ActualRootSign
variable {K:Type*} [Field K]

theorem small_int_cast_ne_zero (p:ℕ) [CharP K p] (n:ℤ)
    (hlo:0<n.natAbs) (hhi:n.natAbs<p) : (n:K)≠0 := by
  intro h
  have hd : (p:ℤ)∣n := (CharP.intCast_eq_zero_iff K p n).mp h
  have hd' : p∣n.natAbs := Int.natCast_dvd.mp hd
  exact (not_le_of_gt hhi) (Nat.le_of_dvd hlo hd')

theorem annihilator_small_cast_ne_zero (S:Finset K) (h2:(2:K)≠0) (p:ℕ) [CharP K p]
    (n:ℤ) (hlo:0<n.natAbs) (hhi:n.natAbs<p) :
    (((Nat.card (RadicalField S≃ₐ[K] RadicalField S):ℤ)*n:ℤ):K)≠0 :=
  annihilator_cast_ne_zero S h2 n (small_int_cast_ne_zero p n hlo hhi)
end ActualRootSign

namespace ActualScaledFamily
open ActualRootSign
open scoped Classical
variable {B:Type*} [Field B]

theorem actual_scaled_family_prime_to_char_annihilator
    (a b:B) [(CoverageSquareClass.shortCurve a b).IsElliptic]
    (ha:a≠0) (T:Finset B) (hT:∀t∈T,t≠0) (hopp:∀t∈T,∀u∈T,u≠-t) (h2:(2:B)≠0)
    (p:ℕ) [CharP B p] (n:T→ℤ) (hrel:∑t:T,n t • familyPoint a b T hT h2 t=0)
    (j:T) (hlo:0<(n j).natAbs) (hhi:(n j).natAbs<p) :
    ∃k:ℤ,(k:RationalField B)≠0 ∧ k • familyPoint a b T hT h2 j=0 := by
  let G := RadicalField (radicandSet a b T)≃ₐ[RationalField B] RadicalField (radicandSet a b T)
  refine ⟨(Nat.card G:ℤ)*n j,?_,actual_scaled_family_annihilator_eq a b ha T hT hopp h2 n hrel j⟩
  exact annihilator_small_cast_ne_zero (radicandSet a b T) (rationalField_char_ne_two h2) p (n j) hlo hhi
end ActualScaledFamily
#print axioms ActualRootSign.small_int_cast_ne_zero
#print axioms ActualRootSign.annihilator_small_cast_ne_zero
#print axioms ActualScaledFamily.actual_scaled_family_prime_to_char_annihilator

namespace SignedTupleCoefficients
open Finset
open scoped Classical
variable {J T:Type*}

theorem sign_sum_natAbs_le (s:Finset J) (ε:J→ℤˣ) :
    (∑i∈s,(ε i:ℤ)).natAbs≤s.card := by
  calc (∑i∈s,(ε i:ℤ)).natAbs≤∑i∈s,(ε i:ℤ).natAbs := Int.natAbs_sum_le s _
    _=s.card := by simp

theorem sign_sum_difference_even (s:Finset J) (ε:J→ℤˣ) :
    Even ((∑i∈s,(ε i:ℤ))-(s.card:ℤ)) := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    have he : Even ((ε i:ℤ)-1) := by
      rcases Int.units_eq_one_or (ε i) with h | h <;> norm_num [h]
    rw [Finset.sum_insert hi,Finset.card_insert_of_notMem hi,Nat.cast_add,Nat.cast_one]
    convert he.add ih using 1
    ring

theorem sign_sum_odd (s:Finset J) (ε:J→ℤˣ) (ho:Odd s.card) :
    Odd (∑i∈s,(ε i:ℤ)) := by
  have hc : Odd (s.card:ℤ) := (Int.odd_coe_nat s.card).mpr ho
  have h := (sign_sum_difference_even s ε).add_odd hc
  simpa only [sub_add_cancel] using h

noncomputable def fibre [Fintype J] (label:J→T) (t:T) : Finset J :=
  Finset.univ.filter (fun i=>label i=t)
noncomputable def coefficient [Fintype J] (label:J→T) (ε:J→ℤˣ) (t:T) : ℤ :=
  ∑i∈fibre label t,(ε i:ℤ)

theorem coefficient_natAbs_le [Fintype J] (label:J→T) (ε:J→ℤˣ) (t:T) :
    (coefficient label ε t).natAbs≤Fintype.card J :=
  (sign_sum_natAbs_le (fibre label t) ε).trans (Finset.card_le_univ _)

theorem coefficient_odd [Fintype J] (label:J→T) (ε:J→ℤˣ) (t:T)
    (ho:Odd (fibre label t).card) : Odd (coefficient label ε t) :=
  sign_sum_odd (fibre label t) ε ho

theorem coefficient_ne_zero [Fintype J] (label:J→T) (ε:J→ℤˣ) (t:T)
    (ho:Odd (fibre label t).card) : coefficient label ε t≠0 := by
  intro hz
  have h := coefficient_odd label ε t ho
  rw [hz] at h
  norm_num at h

theorem grouped_sum [Fintype J] [Fintype T] {M:Type*} [AddCommGroup M]
    (label:J→T) (ε:J→ℤˣ) (P:T→M) :
    (∑t:T,coefficient label ε t • P t)=∑i:J,(ε i:ℤ) • P (label i) := by
  simp only [coefficient,fibre,Finset.sum_filter,Finset.sum_smul,ite_smul,zero_smul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i hi
  simp
end SignedTupleCoefficients

namespace ActualScaledFamily
open ActualRootSign SignedTupleCoefficients
open scoped Classical
variable {B J:Type*} [Field B] [Fintype J]

theorem actual_signed_tuple_annihilator
    (a b:B) [(CoverageSquareClass.shortCurve a b).IsElliptic]
    (ha:a≠0) (T:Finset B) (hT:∀t∈T,t≠0) (hopp:∀t∈T,∀u∈T,u≠-t) (h2:(2:B)≠0)
    (p:ℕ) [CharP B p] (label:J→T) (ε:J→ℤˣ)
    (hrel:∑i:J,(ε i:ℤ) • familyPoint a b T hT h2 (label i)=0)
    (j:T) (ho:Odd (fibre label j).card) (hsize:Fintype.card J<p) :
    ∃k:ℤ,(k:RationalField B)≠0 ∧ k • familyPoint a b T hT h2 j=0 := by
  have hgroup : (∑t:T,coefficient label ε t • familyPoint a b T hT h2 t)=0 := by
    rw [grouped_sum]
    exact hrel
  apply actual_scaled_family_prime_to_char_annihilator a b ha T hT hopp h2 p
    (coefficient label ε) hgroup j
  · exact Int.natAbs_pos.mpr (coefficient_ne_zero label ε j ho)
  · exact (coefficient_natAbs_le label ε j).trans_lt hsize
end ActualScaledFamily
#print axioms SignedTupleCoefficients.sign_sum_natAbs_le
#print axioms SignedTupleCoefficients.sign_sum_difference_even
#print axioms SignedTupleCoefficients.sign_sum_odd
#print axioms SignedTupleCoefficients.coefficient_natAbs_le
#print axioms SignedTupleCoefficients.coefficient_odd
#print axioms SignedTupleCoefficients.coefficient_ne_zero
#print axioms SignedTupleCoefficients.grouped_sum
#print axioms ActualScaledFamily.actual_signed_tuple_annihilator


noncomputable section

namespace SeparableDerivation

variable {R K L : Type*} [CommRing R] [CommRing K] [CommRing L]
  [Algebra R K] [Algebra R L] [Algebra K L] [IsScalarTower R K L]

def extend [Algebra.FormallyEtale K L] (d : Derivation R K L) : Derivation R L L :=
  ((d.liftKaehlerDifferential.liftBaseChange L).comp
    (KaehlerDifferential.tensorKaehlerEquivOfFormallyEtale R K L).symm.toLinearMap).compDer
      (KaehlerDifferential.D R L)

theorem extend_algebraMap [Algebra.FormallyEtale K L] (d : Derivation R K L) (x : K) :
    extend d (algebraMap K L x) = d x := by
  change d.liftKaehlerDifferential.liftBaseChange L
    ((KaehlerDifferential.tensorKaehlerEquivOfFormallyEtale R K L).symm
      (KaehlerDifferential.D R L (algebraMap K L x))) = d x
  rw [KaehlerDifferential.tensorKaehlerEquivOfFormallyEtale_symm_D_algebraMap]
  simp

def extendSelf [Algebra.FormallyEtale K L] (d : Derivation R K K) : Derivation R L L :=
  extend ((Algebra.linearMap K L).compDer d)

theorem extendSelf_algebraMap [Algebra.FormallyEtale K L] (d : Derivation R K K) (x : K) :
    extendSelf d (algebraMap K L x) = algebraMap K L (d x) := by
  exact extend_algebraMap ((Algebra.linearMap K L).compDer d) x

section Fields

variable {B F E : Type*} [Field B] [Field F] [Field E]
  [Algebra B F] [Algebra B E] [Algebra F E] [IsScalarTower B F E]
  [Algebra.IsSeparable F E]

def separableExtend (d : Derivation B F F) : Derivation B E E := by
  letI := Algebra.FormallyEtale.of_isSeparable F E
  exact extendSelf d

theorem separableExtend_algebraMap (d : Derivation B F F) (x : F) :
    separableExtend d (algebraMap F E x) = algebraMap F E (d x) := by
  let := Algebra.FormallyEtale.of_isSeparable F E
  exact extendSelf_algebraMap d x

theorem separableExtend_ne_zero (d : Derivation B F F) (x : F) (hx : d x ≠ 0) :
    separableExtend d (algebraMap F E x) ≠ 0 := by
  rw [separableExtend_algebraMap]
  exact ((isUnit_iff_ne_zero.mpr hx).map (algebraMap F E)).ne_zero

end Fields
section Rational

open Polynomial

variable {B F : Type*} [Field B] [Field F]
  [Algebra B F] [Algebra B[X] F] [IsScalarTower B B[X] F]
  [IsFractionRing B[X] F]

def rationalDerivative : Derivation B F F := by
  letI := Algebra.FormallyEtale.of_isLocalization (Rₘ := F) (nonZeroDivisors B[X])
  exact extendSelf Polynomial.derivative'

theorem rationalDerivative_polynomial (f : B[X]) :
    rationalDerivative (B := B) (F := F) (algebraMap B[X] F f) = algebraMap B[X] F f.derivative := by
  let := Algebra.FormallyEtale.of_isLocalization (Rₘ := F) (nonZeroDivisors B[X])
  exact extendSelf_algebraMap Polynomial.derivative' f

theorem rationalDerivative_scaled (t : B) :
    rationalDerivative (B := B) (F := F) (algebraMap B[X] F (C t * X)) = algebraMap B F t := by
  rw [rationalDerivative_polynomial]
  simp [IsScalarTower.algebraMap_apply B B[X] F]

variable {E : Type*} [Field E] [Algebra B E] [Algebra F E]
  [IsScalarTower B F E] [Algebra.IsSeparable F E]

theorem separable_rationalDerivative_scaled (t : B) :
    separableExtend (rationalDerivative (B := B) (F := F))
      (algebraMap F E (algebraMap B[X] F (C t * X))) = algebraMap B E t := by
  rw [separableExtend_algebraMap, rationalDerivative_scaled]
  exact (IsScalarTower.algebraMap_apply B F E t).symm

theorem separable_rationalDerivative_scaled_ne_zero (t : B) (ht : t ≠ 0) :
    separableExtend (rationalDerivative (B := B) (F := F))
      (algebraMap F E (algebraMap B[X] F (C t * X))) ≠ 0 := by
  rw [separable_rationalDerivative_scaled]
  exact ((isUnit_iff_ne_zero.mpr ht).map (algebraMap B E)).ne_zero

end Rational
end SeparableDerivation

#print axioms SeparableDerivation.extend
#print axioms SeparableDerivation.extend_algebraMap
#print axioms SeparableDerivation.extendSelf
#print axioms SeparableDerivation.extendSelf_algebraMap
#print axioms SeparableDerivation.separableExtend
#print axioms SeparableDerivation.separableExtend_algebraMap
#print axioms SeparableDerivation.separableExtend_ne_zero

#print axioms SeparableDerivation.rationalDerivative
#print axioms SeparableDerivation.rationalDerivative_polynomial
#print axioms SeparableDerivation.rationalDerivative_scaled
#print axioms SeparableDerivation.separable_rationalDerivative_scaled
#print axioms SeparableDerivation.separable_rationalDerivative_scaled_ne_zero
namespace ActualDifferential
open ActualRootSign ActualScaledFamily Polynomial
open scoped Classical
variable {B : Type*} [Field B]

noncomputable def familyDerivative (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (h2 : (2 : B) ≠ 0) :
    Derivation B (RadicalField (radicandSet a b T)) (RadicalField (radicandSet a b T)) := by
  let : IsGalois (RationalField B) (RadicalField (radicandSet a b T)) :=
    radicalField_isGalois _ (radicandSet_nonzero a b T hT) (rationalField_char_ne_two h2)
  exact SeparableDerivation.separableExtend
    (SeparableDerivation.rationalDerivative (B := B) (F := RationalField B))

theorem familyDerivative_coordinate (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (h2 : (2 : B) ≠ 0) (t : B) :
    familyDerivative a b T hT h2
      (algebraMap (RationalField B) (RadicalField (radicandSet a b T)) (coordinate t)) =
      algebraMap B (RadicalField (radicandSet a b T)) t := by
  let : IsGalois (RationalField B) (RadicalField (radicandSet a b T)) :=
    radicalField_isGalois _ (radicandSet_nonzero a b T hT) (rationalField_char_ne_two h2)
  exact SeparableDerivation.separable_rationalDerivative_scaled
    (B := B) (F := RationalField B) (E := RadicalField (radicandSet a b T)) t

theorem familyDerivative_coordinate_ne_zero (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (h2 : (2 : B) ≠ 0) (t : T) :
    familyDerivative a b T hT h2
      (algebraMap (RationalField B) (RadicalField (radicandSet a b T)) (coordinate t.val)) ≠ 0 := by
  rw [familyDerivative_coordinate]
  exact ((isUnit_iff_ne_zero.mpr (hT t.val t.property)).map
    (algebraMap B (RadicalField (radicandSet a b T)))).ne_zero

end ActualDifferential
#print axioms ActualDifferential.familyDerivative
#print axioms ActualDifferential.familyDerivative_coordinate
#print axioms ActualDifferential.familyDerivative_coordinate_ne_zero

namespace EllipticDifferential
variable {B L : Type*} [Field B] [Field L] [Algebra B L]
variable (d : Derivation B L L)

noncomputable def localValue (x y : L) : L := d x / (2 * y)

theorem differentiated_curve (a b x y : L) (ha : d a = 0) (hb : d b = 0)
    (heq : y ^ 2 = x ^ 3 + a * x + b) :
    2 * y * d y = (3 * x ^ 2 + a) * d x := by
  have h := congrArg d heq
  simp only [Derivation.leibniz_pow, map_add, Derivation.leibniz, ha, hb,
    nsmul_eq_mul, smul_eq_mul] at h
  linear_combination h

theorem localValue_x (x y : L) (h2 : (2 : L) ≠ 0) (hy : y ≠ 0) :
    2 * y * localValue d x y = d x := by
  unfold localValue
  field_simp

theorem localValue_y (a b x y : L) (ha : d a = 0) (hb : d b = 0)
    (heq : y ^ 2 = x ^ 3 + a * x + b) (h2 : (2 : L) ≠ 0) (hy : y ≠ 0) :
    (3 * x ^ 2 + a) * localValue d x y = d y := by
  have h := differentiated_curve d a b x y ha hb heq
  unfold localValue
  rw [← mul_div_assoc]
  apply (div_eq_iff (mul_ne_zero h2 hy)).mpr
  linear_combination -h

theorem localValue_ne_zero (x y : L) (h2 : (2 : L) ≠ 0) (hy : y ≠ 0)
    (hx : d x ≠ 0) : localValue d x y ≠ 0 :=
  div_ne_zero hx (mul_ne_zero h2 hy)

end EllipticDifferential
#print axioms EllipticDifferential.differentiated_curve
#print axioms EllipticDifferential.localValue_x
#print axioms EllipticDifferential.localValue_y
#print axioms EllipticDifferential.localValue_ne_zero

namespace ActualDifferential
open ActualRootSign ActualScaledFamily
open scoped Classical
variable {B : Type*} [Field B]

noncomputable def familyOrdinate (a b : B) (T : Finset B) (t : T) :
    RadicalField (radicandSet a b T) :=
  chosenRadical _ ⟨radicand a b t.val, Finset.mem_image.mpr ⟨t.val, t.property, rfl⟩⟩

theorem familyOrdinate_ne_zero (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (t : T) : familyOrdinate a b T t ≠ 0 :=
  chosenRadical_ne_zero _ (radicandSet_nonzero a b T hT) _

theorem familyOrdinate_sq (a b : B) (T : Finset B) (t : T) :
    familyOrdinate a b T t ^ 2 =
      algebraMap (RationalField B) (RadicalField (radicandSet a b T))
        (coordinate t.val ^ 3 + constants a * coordinate t.val + constants b) := by
  exact chosenRadical_sq (radicandSet a b T)
    ⟨radicand a b t.val, Finset.mem_image.mpr ⟨t.val, t.property, rfl⟩⟩

theorem familyPoint_coordinates (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (h2 : (2 : B) ≠ 0) (t : T) :
    familyPoint a b T hT h2 t =
      rootPoint (constants a) (constants b) (coordinate t.val) (familyOrdinate a b T t)
        (familyOrdinate_ne_zero a b T hT t)
        (familyOrdinate_sq a b T t) (radicalField_char_ne_two _ (rationalField_char_ne_two h2)) := by
  simp only [familyPoint, radicalPoint, rootPoint, familyOrdinate, radicand]

theorem familyLocalValue_ne_zero (a b : B) (T : Finset B)
    (hT : ∀ t ∈ T, t ≠ 0) (h2 : (2 : B) ≠ 0) (t : T) :
    EllipticDifferential.localValue (familyDerivative a b T hT h2)
      (algebraMap (RationalField B) (RadicalField (radicandSet a b T)) (coordinate t.val))
      (familyOrdinate a b T t) ≠ 0 :=
  EllipticDifferential.localValue_ne_zero _ _ _
    (radicalField_char_ne_two _ (rationalField_char_ne_two h2))
    (familyOrdinate_ne_zero a b T hT t)
    (familyDerivative_coordinate_ne_zero a b T hT h2 t)

end ActualDifferential
#print axioms ActualDifferential.familyOrdinate_ne_zero
#print axioms ActualDifferential.familyPoint_coordinates
#print axioms ActualDifferential.familyLocalValue_ne_zero

#print axioms ActualDifferential.familyOrdinate_sq

namespace EllipticDifferential
open ActualRootSign WeierstrassCurve.Affine
open scoped Classical
variable {B L : Type*} [Field B] [Field L] [Algebra B L]
variable (d : Derivation B L L) (a b : L)

noncomputable def affineValue (x y : L) : L := if y = 0 then 0 else localValue d x y

theorem short_equation {x y : L} (h : (shortModel a b).Nonsingular x y) :
    y ^ 2 = x ^ 3 + a * x + b := by
  simpa [shortModel, WeierstrassCurve.Affine.equation_iff] using h.left

theorem short_gradient {x y : L} (h : (shortModel a b).Nonsingular x y) :
    3 * x ^ 2 + a ≠ 0 ∨ 2 * y ≠ 0 := by
  have hg := ((shortModel a b).nonsingular_iff' x y).mp h
  simpa only [shortModel, zero_mul, mul_zero, zero_add, add_zero, zero_sub, neg_ne_zero] using hg.right

theorem affineValue_x (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    {x y : L} (h : (shortModel a b).Nonsingular x y) :
    2 * y * affineValue d x y = d x := by
  by_cases hy : y = 0
  · have hg : 3 * x ^ 2 + a ≠ 0 := (short_gradient a b h).resolve_right (by simp [hy])
    have hd := differentiated_curve d a b x y ha hb (short_equation a b h)
    have hx : d x = 0 := (mul_eq_zero.mp (by simpa [hy] using hd.symm)).resolve_left hg
    simp [affineValue, hy, hx]
  · simpa only [affineValue, ite_eq_right hy] using localValue_x d x y h2 hy

theorem affineValue_y (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    {x y : L} (h : (shortModel a b).Nonsingular x y) :
    (3 * x ^ 2 + a) * affineValue d x y = d y := by
  by_cases hy : y = 0
  · simp [affineValue, hy]
  · simpa only [affineValue, ite_eq_right hy] using
      localValue_y d a b x y ha hb (short_equation a b h) h2 hy

theorem affineValue_unique (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    {x y c : L} (h : (shortModel a b).Nonsingular x y)
    (hx : 2 * y * c = d x) (hy : (3 * x ^ 2 + a) * c = d y) :
    affineValue d x y = c := by
  rcases short_gradient a b h with hg | hg
  · exact mul_left_cancel₀ hg ((affineValue_y d a b ha hb h2 h).trans hy.symm)
  · exact mul_left_cancel₀ hg ((affineValue_x d a b ha hb h2 h).trans hx.symm)

end EllipticDifferential
#print axioms EllipticDifferential.short_equation
#print axioms EllipticDifferential.short_gradient
#print axioms EllipticDifferential.affineValue_x
#print axioms EllipticDifferential.affineValue_y
#print axioms EllipticDifferential.affineValue_unique

namespace EllipticDifferential
variable {L : Type*} [Field L]

theorem chord_factors (a b x y u v m : L)
    (hp : y ^ 2 = x ^ 3 + a * x + b) (hq : v ^ 2 = u ^ 3 + a * u + b)
    (hxu : u ≠ x) (hm : m * (u - x) = v - y) :
    let z := m ^ 2 - x - u
    let w := m * (x - z) - y
    (3 * x ^ 2 + a - 2 * m * y = (x - u) * (x - z)) ∧
    (3 * u ^ 2 + a - 2 * m * v = (u - x) * (u - z)) ∧
    (3 * z ^ 2 + a + 2 * m * w = (z - x) * (z - u)) := by
  have hprod : (u - x) * (m * (v + y) - (u ^ 2 + u * x + x ^ 2 + a)) = 0 := by
    linear_combination (v + y) * hm + hq - hp
  have hs := (mul_eq_zero.mp hprod).resolve_left (sub_ne_zero.mpr hxu)
  dsimp
  constructor
  · linear_combination -hs - m * hm
  constructor
  · linear_combination -hs + m * hm
  · linear_combination -hs - m * hm

end EllipticDifferential
#print axioms EllipticDifferential.chord_factors

namespace EllipticDifferential
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

theorem chord_derivatives (d : Derivation B L L) (a b x y u v m c e : L)
    (hp : y ^ 2 = x ^ 3 + a * x + b) (hq : v ^ 2 = u ^ 3 + a * u + b)
    (hxu : u ≠ x) (hm : m * (u - x) = v - y)
    (hpx : d x = 2 * y * c) (hpy : d y = (3 * x ^ 2 + a) * c)
    (hqx : d u = 2 * v * e) (hqy : d v = (3 * u ^ 2 + a) * e) :
    let z := m ^ 2 - x - u
    let w := m * (x - z) - y
    d z = 2 * w * (c + e) ∧ d w = (3 * z ^ 2 + a) * (c + e) := by
  let z := m ^ 2 - x - u
  let w := m * (x - z) - y
  change d z = 2 * w * (c + e) ∧ d w = (3 * z ^ 2 + a) * (c + e)
  obtain ⟨hfx, hfu, hfz⟩ := chord_factors a b x y u v m hp hq hxu hm
  change 3 * x ^ 2 + a - 2 * m * y = (x - u) * (x - z) at hfx
  change 3 * u ^ 2 + a - 2 * m * v = (u - x) * (u - z) at hfu
  change 3 * z ^ 2 + a + 2 * m * w = (z - x) * (z - u) at hfz
  have hdm : d m = (x - z) * c + (u - z) * e := by
    apply mul_right_cancel₀ (sub_ne_zero.mpr hxu)
    have hd := congrArg d hm
    simp only [Derivation.leibniz, map_sub, smul_eq_mul] at hd
    rw [hpx, hpy, hqx, hqy] at hd
    linear_combination hd - c * hfx + e * hfu
  have hz : d z = 2 * w * (c + e) := by
    have hzdef : d z = 2 * m * d m - d x - d u := by
      dsimp only [z]
      simp only [map_sub, Derivation.leibniz_pow, nsmul_eq_mul, smul_eq_mul]
      ring
    rw [hzdef, hdm, hpx, hqx]
    dsimp only [w]
    linear_combination 2 * e * hm
  refine ⟨hz, ?_⟩
  have hwdef : d w = d m * (x - z) + m * (d x - d z) - d y := by
    dsimp only [w]
    simp only [map_sub, Derivation.leibniz, smul_eq_mul]
    ring
  rw [hwdef, hdm, hpx, hz, hpy]
  linear_combination -c * hfx - (c + e) * hfz

end EllipticDifferential
#print axioms EllipticDifferential.chord_derivatives

namespace EllipticDifferential
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

theorem double_derivatives (d : Derivation B L L) (a x y m c : L)
    (ha : d a = 0) (h2 : (2 : L) ≠ 0) (hy : y ≠ 0)
    (hm : m * (2 * y) = 3 * x ^ 2 + a)
    (hpx : d x = 2 * y * c) (hpy : d y = (3 * x ^ 2 + a) * c) :
    let z := m ^ 2 - x - x
    let w := m * (x - z) - y
    d z = 2 * w * (c + c) ∧ d w = (3 * z ^ 2 + a) * (c + c) := by
  let z := m ^ 2 - x - x
  let w := m * (x - z) - y
  change d z = 2 * w * (c + c) ∧ d w = (3 * z ^ 2 + a) * (c + c)
  have hfx : 3 * x ^ 2 + a - 2 * m * y = 0 := by linear_combination -hm
  have hfz : 3 * z ^ 2 + a + 2 * m * w = (z - x) ^ 2 := by
    dsimp only [z, w]
    linear_combination -hm
  have hdm : d m = 2 * (x - z) * c := by
    apply mul_right_cancel₀ (mul_ne_zero h2 hy)
    have hd := congrArg d hm
    have hd2 : d (2 : L) = 0 := d.map_natCast 2
    have hd3 : d (3 : L) = 0 := d.map_natCast 3
    simp [Derivation.leibniz, Derivation.leibniz_pow, ha, hd2, hd3,
      nsmul_eq_mul, smul_eq_mul] at hd
    rw [hpx, hpy] at hd
    dsimp only [z]
    linear_combination hd + 2 * m * c * hm
  have hz : d z = 2 * w * (c + c) := by
    have hzdef : d z = 2 * m * d m - d x - d x := by
      dsimp only [z]
      simp only [map_sub, Derivation.leibniz_pow, nsmul_eq_mul, smul_eq_mul]
      ring
    rw [hzdef, hdm, hpx]
    dsimp only [w]
    ring
  refine ⟨hz, ?_⟩
  have hwdef : d w = d m * (x - z) + m * (d x - d z) - d y := by
    dsimp only [w]
    simp only [map_sub, Derivation.leibniz, smul_eq_mul]
    ring
  rw [hwdef, hdm, hpx, hz, hpy]
  linear_combination -c * hfx - (c + c) * hfz

end EllipticDifferential
#print axioms EllipticDifferential.double_derivatives

namespace EllipticDifferential
open ActualRootSign WeierstrassCurve.Affine
open scoped Classical
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

noncomputable def pointValue (d : Derivation B L L) (a b : L) : (shortModel a b).Point → L
  | .zero => 0
  | .some x y _ => affineValue d x y

theorem short_addX (a b x u m : L) :
    (shortModel a b).addX x u m = m ^ 2 - x - u := by
  simp only [WeierstrassCurve.Affine.addX, shortModel, zero_mul, add_zero, sub_zero]

theorem short_addY (a b x u y m : L) :
    (shortModel a b).addY x u y m = m * (x - (m ^ 2 - x - u)) - y := by
  simp only [WeierstrassCurve.Affine.addY, WeierstrassCurve.Affine.negAddY,
    WeierstrassCurve.Affine.negY, WeierstrassCurve.Affine.addX,
    shortModel, zero_mul, add_zero, sub_zero]
  ring

theorem pointValue_chord (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    {x y u v : L} (hp : (shortModel a b).Nonsingular x y)
    (hq : (shortModel a b).Nonsingular u v) (hxu : x ≠ u) :
    pointValue d a b (.some x y hp + .some u v hq) =
      pointValue d a b (.some x y hp) + pointValue d a b (.some u v hq) := by
  let m := (shortModel a b).slope x u y v
  have hm : m * (u - x) = v - y := by
    dsimp only [m]
    rw [WeierstrassCurve.Affine.slope_of_X_ne hxu]
    have hd := div_mul_cancel₀ (y - v) (sub_ne_zero.mpr hxu)
    linear_combination -hd
  have hs := chord_derivatives d a b x y u v m (affineValue d x y) (affineValue d u v)
    (short_equation a b hp) (short_equation a b hq) (Ne.symm hxu) hm
    (affineValue_x d a b ha hb h2 hp).symm (affineValue_y d a b ha hb h2 hp).symm
    (affineValue_x d a b ha hb h2 hq).symm (affineValue_y d a b ha hb h2 hq).symm
  rw [Point.add_of_X_ne hxu]
  simp only [pointValue]
  apply affineValue_unique d a b ha hb h2 (nonsingular_add hp hq (fun h => hxu h.left))
  · simpa only [short_addX, short_addY] using hs.1.symm
  · simpa only [short_addX, short_addY] using hs.2.symm

end EllipticDifferential
#print axioms EllipticDifferential.short_addX
#print axioms EllipticDifferential.short_addY
#print axioms EllipticDifferential.pointValue_chord

namespace EllipticDifferential
open ActualRootSign WeierstrassCurve.Affine
open scoped Classical
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

theorem pointValue_double (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    {x y : L} (hp : (shortModel a b).Nonsingular x y) (hy : y ≠ 0) :
    pointValue d a b (.some x y hp + .some x y hp) =
      pointValue d a b (.some x y hp) + pointValue d a b (.some x y hp) := by
  have hyneg : y ≠ (shortModel a b).negY x y := by
    intro he
    have he' : y = -y := by simpa [shortModel, WeierstrassCurve.Affine.negY] using he
    have hz : (2 : L) * y = 0 := by linear_combination he'
    exact mul_ne_zero h2 hy hz
  let m := (shortModel a b).slope x x y y
  have hm : m * (2 * y) = 3 * x ^ 2 + a := by
    have he : m = (3 * x ^ 2 + a) / (2 * y) := by
      simpa [m, shortModel, WeierstrassCurve.Affine.negY, two_mul] using
        (shortModel a b).slope_of_Y_ne rfl hyneg
    rw [he]
    exact div_mul_cancel₀ _ (mul_ne_zero h2 hy)
  have hs := double_derivatives d a x y m (affineValue d x y) ha h2 hy hm
    (affineValue_x d a b ha hb h2 hp).symm (affineValue_y d a b ha hb h2 hp).symm
  rw [Point.add_self_of_Y_ne hyneg]
  simp only [pointValue]
  apply affineValue_unique d a b ha hb h2 (nonsingular_add hp hp (fun h => hyneg h.right))
  · simpa only [short_addX, short_addY] using hs.1.symm
  · simpa only [short_addX, short_addY] using hs.2.symm

theorem affineValue_neg (d : Derivation B L L) (x y : L) :
    affineValue d x (-y) = -affineValue d x y := by
  by_cases hy : y = 0
  · simp [affineValue, hy]
  · simp [affineValue, hy, localValue, div_neg_eq_neg_div]

end EllipticDifferential
#print axioms EllipticDifferential.pointValue_double
#print axioms EllipticDifferential.affineValue_neg

namespace EllipticDifferential
open ActualRootSign WeierstrassCurve.Affine
open scoped Classical
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

theorem pointValue_add (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    (P Q : (shortModel a b).Point) :
    pointValue d a b (P + Q) = pointValue d a b P + pointValue d a b Q := by
  cases P with
  | zero =>
    change pointValue d a b (0 + Q) = 0 + pointValue d a b Q
    rw [zero_add, zero_add]
  | some x y hp =>
    cases Q with
    | zero =>
      change pointValue d a b (.some x y hp + 0) = pointValue d a b (.some x y hp) + 0
      rw [add_zero, add_zero]
    | some u v hq =>
      by_cases hx : x = u
      · subst u
        have he : y ^ 2 = v ^ 2 := (short_equation a b hp).trans (short_equation a b hq).symm
        rcases sq_eq_sq_iff_eq_or_eq_neg.mp he with hv | hv
        · subst v
          by_cases hy : y = 0
          · have hn : y = (shortModel a b).negY x y := by
              simp [hy, shortModel, WeierstrassCurve.Affine.negY]
            rw [Point.add_of_Y_eq rfl hn]
            simp [pointValue, affineValue, hy]
          · exact pointValue_double d a b ha hb h2 hp hy
        · have hn : y = (shortModel a b).negY x v := by
            simpa [shortModel, WeierstrassCurve.Affine.negY] using hv
          rw [Point.add_of_Y_eq rfl hn]
          simp only [pointValue]
          rw [hv, affineValue_neg]
          exact (neg_add_cancel _).symm
      · exact pointValue_chord d a b ha hb h2 hp hq hx

noncomputable def pointCharacter (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0) : (shortModel a b).Point →+ L where
  toFun := pointValue d a b
  map_zero' := by simp only [pointValue]
  map_add' := pointValue_add d a b ha hb h2

theorem pointValue_annihilator (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    (P : (shortModel a b).Point) (n : ℤ) (hn : (n : L) ≠ 0) (ht : n • P = 0) :
    pointValue d a b P = 0 := by
  have hd := congrArg (pointCharacter d a b ha hb h2) ht
  rw [map_zsmul, map_zero] at hd
  rw [zsmul_eq_mul] at hd
  exact (mul_eq_zero.mp hd).resolve_left hn

end EllipticDifferential
#print axioms EllipticDifferential.pointValue_add
#print axioms EllipticDifferential.pointCharacter
#print axioms EllipticDifferential.pointValue_annihilator

namespace ActualDifferential
open ActualRootSign ActualScaledFamily EllipticDifferential SignedTupleCoefficients
open scoped Classical
variable {B L : Type*} [Field B] [Field L] [Algebra B L]

theorem smooth_obstruction (d : Derivation B L L) (a b : L)
    (ha : d a = 0) (hb : d b = 0) (h2 : (2 : L) ≠ 0)
    (W : WeierstrassCurve.Affine L) (hw : W = shortModel a b)
    (x y : L) (hp : W.Nonsingular x y) (hy : y ≠ 0)
    (hd : localValue d x y ≠ 0) (n : ℤ) (hn : (n : L) ≠ 0) :
    n • WeierstrassCurve.Affine.Point.some x y hp ≠ 0 := by
  subst W
  intro he
  have h := pointValue_annihilator d a b ha hb h2 _ n hn he
  exact hd (by simpa only [pointValue, affineValue, ite_eq_right hy] using h)

theorem family_obstruction (a b : B) (T : Finset B) (hT : ∀ t ∈ T, t ≠ 0)
    (h2 : (2 : B) ≠ 0) (t : T) (n : ℤ) (hn : (n : RationalField B) ≠ 0) :
    n • familyPoint a b T hT h2 t ≠ 0 := by
  let E := RadicalField (radicandSet a b T)
  let d := familyDerivative a b T hT h2
  have hc (v : B) : d (algebraMap (RationalField B) E (constants v)) = 0 := by
    have hv : constants v = algebraMap B (RationalField B) v := by
      rw [IsScalarTower.algebraMap_apply B (Polynomial B) (RationalField B)]
      simp only [constants, RingHom.comp_apply, Polynomial.algebraMap_eq]
    rw [hv, ← IsScalarTower.algebraMap_apply B (RationalField B) E]
    exact d.map_algebraMap v
  have hw : (shortModel (constants a) (constants b)).baseChange E =
      shortModel (algebraMap (RationalField B) E (constants a))
        (algebraMap (RationalField B) E (constants b)) := by
    simp [shortModel, WeierstrassCurve.baseChange, WeierstrassCurve.map]
  have hn' : (n : E) ≠ 0 := by
    simpa using ((isUnit_iff_ne_zero.mpr hn).map (algebraMap (RationalField B) E)).ne_zero
  rw [familyPoint_coordinates]
  unfold rootPoint
  exact smooth_obstruction d _ _ (hc a) (hc b)
    (radicalField_char_ne_two _ (rationalField_char_ne_two h2)) _ hw _ _ _
    (familyOrdinate_ne_zero a b T hT t) (familyLocalValue_ne_zero a b T hT h2 t) n hn'

theorem signed_tuple_ne_zero {J : Type*} [Fintype J]
    (a b : B) [(CoverageSquareClass.shortCurve a b).IsElliptic]
    (ha : a ≠ 0) (T : Finset B) (hT : ∀ t ∈ T, t ≠ 0)
    (hopp : ∀ t ∈ T, ∀ u ∈ T, u ≠ -t) (h2 : (2 : B) ≠ 0)
    (p : ℕ) [CharP B p] (label : J → T) (ε : J → ℤˣ)
    (j : T) (ho : Odd (fibre label j).card) (hsize : Fintype.card J < p) :
    ∑ i : J, (ε i : ℤ) • familyPoint a b T hT h2 (label i) ≠ 0 := by
  intro he
  obtain ⟨n, hn, ht⟩ := actual_signed_tuple_annihilator a b ha T hT hopp h2 p label ε he j ho hsize
  exact family_obstruction a b T hT h2 j n hn ht
end ActualDifferential
#print axioms ActualDifferential.smooth_obstruction
#print axioms ActualDifferential.family_obstruction
#print axioms ActualDifferential.signed_tuple_ne_zero
