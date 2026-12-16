module
public import Mathlib.Algebra.Polynomial.FieldDivision
public import Mathlib.Algebra.Polynomial.Div
public import Mathlib.Algebra.Polynomial.Degree.SmallDegree
public import Mathlib.Algebra.Squarefree.Basic
public import Mathlib.Tactic.NormNum
public import Mathlib.FieldTheory.Separable
public import Mathlib.AlgebraicGeometry.EllipticCurve.Weierstrass
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.FieldSimp
public import Mathlib.RingTheory.Polynomial.RationalRoot
public import Mathlib.Algebra.Field.ZMod
public section
namespace CoverageSquareClass
open Polynomial
variable {K : Type*} [Field K]

theorem equal_of_square_product {p q : K[X]} (hp : p.Monic) (hq : q.Monic)
    (hsf : Squarefree p) (hdeg : q.natDegree ≤ p.natDegree)
    (hsq : IsSquare (p*q)) : p=q := by
  exact (eq_of_monic_of_dvd_of_natDegree_le hp hq
    (hsf.dvd_of_isSquare_mul hsq) hdeg).symm

theorem not_square_product_of_ne {p q : K[X]} (hp : p.Monic) (hq : q.Monic)
    (hsf : Squarefree p) (hdeg : q.natDegree ≤ p.natDegree) (hne : p ≠ q) :
    ¬ IsSquare (p*q) := by
  intro hs
  exact hne (equal_of_square_product hp hq hsf hdeg hs)

noncomputable def cubic (a b : K) : K[X] := C 1*X^3+C 0*X^2+C a*X+C b

theorem cubic_monic (a b : K) : (cubic a b).Monic := by
  change (cubic a b).leadingCoeff=1
  exact leadingCoeff_cubic (one_ne_zero : (1:K)≠0)

theorem cubic_degree (a b : K) : (cubic a b).natDegree=3 :=
  natDegree_cubic (one_ne_zero : (1:K)≠0)

theorem cubic_square_product_parameters (a b c d : K)
    (hsf : Squarefree (cubic a b))
    (hsq : IsSquare (cubic a b*cubic c d)) : a=c ∧ b=d := by
  have he := equal_of_square_product (cubic_monic a b) (cubic_monic c d) hsf
    (by rw [cubic_degree,cubic_degree]) hsq
  constructor
  · have h := congrArg (fun p : K[X] => p.coeff 1) he
    simpa [cubic] using h
  · have h := congrArg (fun p : K[X] => p.coeff 0) he
    simpa [cubic] using h
theorem cubic_derivative (a b : K) :
    (cubic a b).derivative = C 3*X^2+C a := by
  simp [cubic,C_ofNat]
  ring

theorem cubic_bezout (a b : K) :
    (C (-18*a)*X+C (27*b))*cubic a b +
    (C (6*a)*X^2-C (9*b)*X+C (4*a^2))*(cubic a b).derivative =
    C (4*a^3+27*b^2) := by
  rw [cubic_derivative]
  simp [cubic,C_ofNat]
  ring

theorem cubic_separable (a b : K) (hd : 4*a^3+27*b^2≠0) :
    (cubic a b).Separable := by
  apply (separable_def' _).mpr
  refine ⟨C ((4*a^3+27*b^2)⁻¹)*(C (-18*a)*X+C (27*b)),
    C ((4*a^3+27*b^2)⁻¹)*(C (6*a)*X^2-C (9*b)*X+C (4*a^2)), ?_⟩
  rw [mul_assoc,mul_assoc,←mul_add,cubic_bezout,←map_mul,inv_mul_cancel₀ hd,map_one]

theorem cubic_squarefree (a b : K) (hd : 4*a^3+27*b^2≠0) :
    Squarefree (cubic a b) := (cubic_separable a b hd).squarefree

def shortCurve (a b : K) : WeierstrassCurve K := ⟨0,0,0,a,b⟩

theorem shortCurve_discriminant (a b : K) :
    (shortCurve a b).Δ = -16*(4*a^3+27*b^2) := by
  simp [shortCurve,WeierstrassCurve.Δ,WeierstrassCurve.b₂,
    WeierstrassCurve.b₄,WeierstrassCurve.b₆,WeierstrassCurve.b₈]
  ring

theorem shortCurve_cubic_squarefree (a b : K) [(shortCurve a b).IsElliptic] :
    Squarefree (cubic a b) := by
  apply cubic_squarefree a b
  intro hd
  have h := (shortCurve a b).isUnit_Δ.ne_zero
  rw [shortCurve_discriminant,hd,mul_zero] at h
  exact h rfl

theorem elliptic_cubic_square_product_parameters (a b c d : K)
    [(shortCurve a b).IsElliptic]
    (hsq : IsSquare (cubic a b*cubic c d)) : a=c ∧ b=d :=
  cubic_square_product_parameters a b c d (shortCurve_cubic_squarefree a b) hsq

theorem monic_constant_square_isSquare {p g : K[X]} (hp : p.Monic) (c : K)
    (he : p=C c*g^2) : IsSquare p := by
  have hc : c*g.leadingCoeff^2=1 := by
    have h := congrArg Polynomial.leadingCoeff he
    simpa only [leadingCoeff_mul,leadingCoeff_C,leadingCoeff_pow,hp.leadingCoeff] using h.symm
  have hl : g.leadingCoeff≠0 := by
    intro hzero
    simp [hzero] at hc
  have hcinv : c=(g.leadingCoeff⁻¹)^2 := by
    calc c = (c*g.leadingCoeff^2)*(g.leadingCoeff^2)⁻¹ := by
          rw [mul_assoc,mul_inv_cancel₀ (pow_ne_zero 2 hl),mul_one]
      _ = (g.leadingCoeff⁻¹)^2 := by rw [hc,one_mul,inv_pow]
  refine ⟨C (g.leadingCoeff⁻¹)*g,?_⟩
  rw [he,hcinv,map_pow]
  ring

theorem elliptic_cubic_constant_square_parameters (a b c d z : K) (g : K[X])
    [(shortCurve a b).IsElliptic]
    (he : cubic a b*cubic c d=C z*g^2) : a=c ∧ b=d :=
  elliptic_cubic_square_product_parameters a b c d
    (monic_constant_square_isSquare ((cubic_monic a b).mul (cubic_monic c d)) z he)

theorem dilation_coeff_a (a r : K) (hr : r≠0) : r^3*(a/r^2)=a*r := by
  field_simp

theorem dilation_coeff_b (b r : K) (hr : r≠0) : r^3*(b/r^3)=b := by
  field_simp

theorem cubic_dilation_normalization (a b r : K) (hr : r≠0) :
    (cubic a b).comp (C r*X)=C (r^3)*cubic (a/r^2) (b/r^3) := by
  have h2 := dilation_coeff_a a r hr
  have h3 := dilation_coeff_b b r hr
  calc (cubic a b).comp (C r*X)=C (r^3)*X^3+C (a*r)*X+C b := by
        simp [cubic,mul_pow]
        ring
    _=C (r^3)*cubic (a/r^2) (b/r^3) := by
        simp only [cubic,map_one,map_zero,one_mul,zero_mul,add_zero,mul_add,
          ←mul_assoc,←map_mul,h2,h3]

theorem dilation_constant_square_parameters (a b r z : K) (g : K[X]) (hr : r≠0)
    [(shortCurve a b).IsElliptic]
    (he : cubic a b*(cubic a b).comp (C r*X)=C z*g^2) :
    a=a/r^2 ∧ b=b/r^3 := by
  have hunit : C ((r^3)⁻¹)*C (r^3)=(1:K[X]) := by
    rw [←map_mul,inv_mul_cancel₀ (pow_ne_zero 3 hr),map_one]
  have hn : cubic a b*cubic (a/r^2) (b/r^3)=C ((r^3)⁻¹*z)*g^2 := by
    calc cubic a b*cubic (a/r^2) (b/r^3)
        =(C ((r^3)⁻¹)*C (r^3))*(cubic a b*cubic (a/r^2) (b/r^3)) := by
            rw [hunit,one_mul]
      _=C ((r^3)⁻¹)*(cubic a b*(C (r^3)*cubic (a/r^2) (b/r^3))) := by ring
      _=C ((r^3)⁻¹)*(C z*g^2) := by rw [←cubic_dilation_normalization a b r hr,he]
      _=C ((r^3)⁻¹*z)*g^2 := by rw [←mul_assoc,←map_mul]
  exact elliptic_cubic_constant_square_parameters a b (a/r^2) (b/r^3) ((r^3)⁻¹*z) g hn

theorem dilation_constant_square_necessary (a b r z : K) (g : K[X]) (hr : r≠0)
    [(shortCurve a b).IsElliptic]
    (he : cubic a b*(cubic a b).comp (C r*X)=C z*g^2) :
    a*(r-r^3)=0 ∧ b*(1-r^3)=0 := by
  obtain ⟨ha,hb⟩ := dilation_constant_square_parameters a b r z g hr he
  have ha' : a*r^3=a*r := by
    calc a*r^3=(a/r^2)*r^3 := congrArg (fun x=>x*r^3) ha
      _=a*r := by simpa only [mul_comm] using dilation_coeff_a a r hr
  have hb' : b*r^3=b := by
    calc b*r^3=(b/r^3)*r^3 := congrArg (fun x=>x*r^3) hb
      _=b := by simpa only [mul_comm] using dilation_coeff_b b r hr
  constructor
  · rw [mul_sub,ha',sub_self]
  · rw [mul_sub,mul_one,hb',sub_self]

theorem polynomial_square_descends {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] {p : K[X]}
    (hs : IsSquare (algebraMap K[X] F p)) : IsSquare p := by
  obtain ⟨z,hz⟩ := hs
  have hzpow : z^2=algebraMap K[X] F p := by simpa only [pow_two] using hz.symm
  have hi : IsIntegral K[X] (z^2) := by rw [hzpow]; exact isIntegral_algebraMap
  obtain ⟨g,hg⟩ := IsIntegrallyClosed.exists_algebraMap_eq_of_isIntegral_pow (R:=K[X])
    (K:=F) (n:=2) (by decide) hi
  refine ⟨g,?_⟩
  apply IsFractionRing.injective K[X] F
  rw [map_mul,hg]
  exact hz

theorem dilation_fraction_square_necessary {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] (a b r : K) (hr : r≠0)
    [(shortCurve a b).IsElliptic]
    (hs : IsSquare (algebraMap K[X] F (cubic a b*(cubic a b).comp (C r*X)))) :
    a*(r-r^3)=0 ∧ b*(1-r^3)=0 := by
  obtain ⟨g,hg⟩ := polynomial_square_descends hs
  apply dilation_constant_square_necessary a b r 1 g hr
  simpa only [map_one,one_mul,pow_two] using hg

theorem cubic_dilation_of_conditions (a b r : K)
    (ha : a*(r-r^3)=0) (hb : b*(1-r^3)=0) :
    (cubic a b).comp (C r*X)=C (r^3)*cubic a b := by
  have ha' : a*r=a*r^3 := sub_eq_zero.mp (by simpa only [mul_sub] using ha)
  have hb' : b=b*r^3 := sub_eq_zero.mp (by simpa only [mul_sub,mul_one] using hb)
  calc (cubic a b).comp (C r*X)=C (r^3)*X^3+C (a*r)*X+C b := by
        simp [cubic,mul_pow]
        ring
    _=C (r^3)*cubic a b := by
        simp only [cubic,map_one,map_zero,one_mul,zero_mul,add_zero,mul_add,
          ←mul_assoc,←map_mul]
        have hca : C (a*r)=C (r^3*a) := congrArg (C : K →+* K[X])
          (ha'.trans (mul_comm a (r^3)))
        have hcb : C b=C (r^3*b) := congrArg (C : K →+* K[X])
          (hb'.trans (mul_comm b (r^3)))
        rw [hca,hcb]

theorem dilation_constant_square_iff (a b r : K) (hr : r≠0)
    [(shortCurve a b).IsElliptic] :
    (∃ z : K, ∃ g : K[X], cubic a b*(cubic a b).comp (C r*X)=C z*g^2) ↔
    a*(r-r^3)=0 ∧ b*(1-r^3)=0 := by
  constructor
  · rintro ⟨z,g,he⟩
    exact dilation_constant_square_necessary a b r z g hr he
  · rintro ⟨ha,hb⟩
    refine ⟨r^3,cubic a b,?_⟩
    rw [cubic_dilation_of_conditions a b r ha hb]
    ring

theorem dilation_fraction_square_iff {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] (a b r : K) (hr : r≠0)
    [(shortCurve a b).IsElliptic] :
    IsSquare (algebraMap K[X] F (cubic a b*(cubic a b).comp (C r*X))) ↔
    (a*(r-r^3)=0 ∧ b*(1-r^3)=0) ∧ IsSquare (r^3) := by
  constructor
  · intro hs
    refine ⟨dilation_fraction_square_necessary a b r hr hs,?_⟩
    obtain ⟨g,hg⟩ := polynomial_square_descends hs
    have hl : (cubic a b*(cubic a b).comp (C r*X)).leadingCoeff=r^3 := by
      rw [cubic_dilation_normalization a b r hr,leadingCoeff_mul,
        (cubic_monic a b).leadingCoeff,leadingCoeff_mul,leadingCoeff_C,
        (cubic_monic (a/r^2) (b/r^3)).leadingCoeff,one_mul,mul_one]
    have h := congrArg Polynomial.leadingCoeff hg
    rw [hl,leadingCoeff_mul] at h
    exact ⟨g.leadingCoeff,h⟩
  · rintro ⟨⟨ha,hb⟩,⟨z,hz⟩⟩
    refine ⟨algebraMap K[X] F (C z*cubic a b),?_⟩
    rw [←map_mul]
    congr 1
    rw [cubic_dilation_of_conditions a b r ha hb,hz,map_mul]
    ring

theorem dilation_ratio_eq_one_or_neg_one (a r : K) (ha : a≠0) (hr : r≠0)
    (hc : a*(r-r^3)=0) : r=1 ∨ r=-1 := by
  have h : r=r^3 := sub_eq_zero.mp ((mul_eq_zero.mp hc).resolve_left ha)
  apply sq_eq_one_iff.mp
  apply mul_left_cancel₀ hr
  calc r*r^2=r^3 := by ring
    _=r := h.symm
    _=r*1 := (mul_one r).symm

theorem generic_dilation_fraction_not_square {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] (a b r : K) (ha : a≠0) (hr : r≠0)
    (hpos : r≠1) (hneg : r≠-1) [(shortCurve a b).IsElliptic] :
    ¬ IsSquare (algebraMap K[X] F (cubic a b*(cubic a b).comp (C r*X))) := by
  intro hs
  have h := dilation_fraction_square_necessary a b r hr hs
  exact (dilation_ratio_eq_one_or_neg_one a r ha hr h.1).elim hpos hneg

namespace ScalarControl
abbrev F := ZMod 7
instance primeSeven : Fact (Nat.Prime 7) := ⟨by decide⟩
theorem actual_discriminant : (shortCurve (1:F) 0).Δ=6 := by
  rw [shortCurve_discriminant]
  decide
instance actualElliptic : (shortCurve (1:F) 0).IsElliptic := ⟨by
  apply isUnit_iff_ne_zero.mpr
  rw [actual_discriminant]
  decide⟩
theorem nonsquare_scalar : ¬IsSquare ((-1:F)^3) := by
  change ¬ ∃ z : F, (-1:F)^3=z*z
  decide

theorem constant_square_distinct_from_fraction_square :
    (∃ z : F, ∃ g : F[X],
      cubic (1:F) 0*(cubic (1:F) 0).comp (C (-1)*X)=C z*g^2) ∧
    ¬ IsSquare (algebraMap F[X] (FractionRing F[X])
      (cubic (1:F) 0*(cubic (1:F) 0).comp (C (-1)*X))) := by
  constructor
  · apply (dilation_constant_square_iff (1:F) 0 (-1) (by decide)).mpr
    decide
  · intro hs
    exact nonsquare_scalar
      ((dilation_fraction_square_iff (F:=FractionRing F[X]) (1:F) 0 (-1) (by decide)).mp hs).2
end ScalarControl

theorem map_shortCurve {L : Type*} [Field L] (σ : K →+* L) (a b : K) :
    (shortCurve a b).map σ=shortCurve (σ a) (σ b) := by
  simp [shortCurve,WeierstrassCurve.map]

theorem map_cubic {L : Type*} [Field L] (σ : K →+* L) (a b : K) :
    (cubic a b).map σ=cubic (σ a) (σ b) := by simp [cubic]

theorem shortCurve_elliptic_map {L : Type*} [Field L] (σ : K →+* L) (a b : K)
    [(shortCurve a b).IsElliptic] : (shortCurve (σ a) (σ b)).IsElliptic := by
  rw [←map_shortCurve σ a b]
  infer_instance

theorem scale_comp_cancel (p : K[X]) (t : K) (ht : t≠0) :
    (p.comp (C t*X)).comp (C t⁻¹*X)=p := by
  rw [comp_assoc]
  have h : (C t*X).comp (C t⁻¹*X)=X := by
    rw [mul_comp,C_comp,X_comp,←mul_assoc,←map_mul,mul_inv_cancel₀ ht,map_one,one_mul]
  rw [h,comp_X]

theorem scaled_pair_inverse (p : K[X]) (t u : K) (ht : t≠0) :
    ((p.comp (C t*X))*(p.comp (C u*X))).comp (C t⁻¹*X)=
    p*(p.comp (C (u/t)*X)) := by
  rw [mul_comp,scale_comp_cancel p t ht,comp_assoc]
  simp only [mul_comp,C_comp,X_comp,←mul_assoc,←map_mul,div_eq_mul_inv]

theorem scaled_pair_fraction_not_square {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] (a b t u : K) (ha : a≠0) (ht : t≠0) (hu : u≠0)
    (hne : u≠t) (hneg : u≠-t) [(shortCurve a b).IsElliptic] :
    ¬ IsSquare (algebraMap K[X] F
      ((cubic a b).comp (C t*X)*(cubic a b).comp (C u*X))) := by
  intro hs
  obtain ⟨g,hg⟩ := polynomial_square_descends hs
  have he := congrArg (fun p : K[X]=>p.comp (C t⁻¹*X)) hg
  rw [scaled_pair_inverse _ t u ht,mul_comp] at he
  have hpos : u/t≠1 := by
    intro h
    exact hne (by simpa only [one_mul] using (div_eq_iff ht).mp h)
  have hminus : u/t≠-1 := by
    intro h
    exact hneg (by simpa only [neg_one_mul] using (div_eq_iff ht).mp h)
  apply generic_dilation_fraction_not_square (F:=F) a b (u/t) ha (div_ne_zero hu ht) hpos hminus
  refine ⟨algebraMap K[X] F (g.comp (C t⁻¹*X)),?_⟩
  rw [←map_mul]
  exact congrArg (algebraMap K[X] F) he

theorem scaled_cubic_degree (a b t : K) (ht : t≠0) :
    ((cubic a b).comp (C t*X)).natDegree=3 := by
  rw [cubic_dilation_normalization a b t ht,natDegree_C_mul (pow_ne_zero 3 ht),cubic_degree]

theorem scaled_cubic_fraction_not_square {F : Type*} [Field F] [Algebra K[X] F]
    [IsFractionRing K[X] F] (a b t : K) (ht : t≠0) :
    ¬ IsSquare (algebraMap K[X] F ((cubic a b).comp (C t*X))) := by
  intro hs
  obtain ⟨g,hg⟩ := polynomial_square_descends hs
  have hd := scaled_cubic_degree a b t ht
  have hgn : g≠0 := by
    intro hzero
    rw [hzero,mul_zero] at hg
    rw [hg,natDegree_zero] at hd
    omega
  have h := congrArg Polynomial.natDegree hg
  rw [hd,natDegree_mul hgn hgn] at h
  omega

theorem mapped_scaled_pair_fraction_not_square {L F : Type*} [Field L] [Field F]
    (σ : K →+* L) [Algebra L[X] F] [IsFractionRing L[X] F]
    (a b t u : K) (ha : a≠0) (ht : t≠0) (hu : u≠0)
    (hne : u≠t) (hneg : u≠-t) [(shortCurve a b).IsElliptic] :
    ¬ IsSquare (algebraMap L[X] F
      ((cubic (σ a) (σ b)).comp (C (σ t)*X)*
        (cubic (σ a) (σ b)).comp (C (σ u)*X))) := by
  let : (shortCurve (σ a) (σ b)).IsElliptic := shortCurve_elliptic_map σ a b
  have hσ := σ.injective
  apply scaled_pair_fraction_not_square (F:=F) (σ a) (σ b) (σ t) (σ u)
  · intro h
    exact ha (hσ (h.trans (map_zero σ).symm))
  · intro h
    exact ht (hσ (h.trans (map_zero σ).symm))
  · intro h
    exact hu (hσ (h.trans (map_zero σ).symm))
  · intro h
    exact hne (hσ h)
  · intro h
    exact hneg (hσ (h.trans (map_neg σ t).symm))

end CoverageSquareClass
#print axioms CoverageSquareClass.equal_of_square_product
#print axioms CoverageSquareClass.not_square_product_of_ne
#print axioms CoverageSquareClass.cubic_monic
#print axioms CoverageSquareClass.cubic_degree
#print axioms CoverageSquareClass.cubic_square_product_parameters

#print axioms CoverageSquareClass.cubic_derivative

#print axioms CoverageSquareClass.cubic_bezout

#print axioms CoverageSquareClass.cubic_separable

#print axioms CoverageSquareClass.cubic_squarefree

#print axioms CoverageSquareClass.shortCurve_discriminant

#print axioms CoverageSquareClass.shortCurve_cubic_squarefree

#print axioms CoverageSquareClass.elliptic_cubic_square_product_parameters

#print axioms CoverageSquareClass.monic_constant_square_isSquare

#print axioms CoverageSquareClass.elliptic_cubic_constant_square_parameters

#print axioms CoverageSquareClass.dilation_coeff_a

#print axioms CoverageSquareClass.dilation_coeff_b

#print axioms CoverageSquareClass.cubic_dilation_normalization

#print axioms CoverageSquareClass.dilation_constant_square_parameters

#print axioms CoverageSquareClass.dilation_constant_square_necessary

#print axioms CoverageSquareClass.polynomial_square_descends

#print axioms CoverageSquareClass.dilation_fraction_square_necessary

#print axioms CoverageSquareClass.cubic_dilation_of_conditions

#print axioms CoverageSquareClass.dilation_constant_square_iff

#print axioms CoverageSquareClass.dilation_fraction_square_iff

#print axioms CoverageSquareClass.dilation_ratio_eq_one_or_neg_one

#print axioms CoverageSquareClass.generic_dilation_fraction_not_square

#print axioms CoverageSquareClass.ScalarControl.actual_discriminant

#print axioms CoverageSquareClass.ScalarControl.nonsquare_scalar

#print axioms CoverageSquareClass.ScalarControl.constant_square_distinct_from_fraction_square

#print axioms CoverageSquareClass.map_shortCurve

#print axioms CoverageSquareClass.map_cubic

#print axioms CoverageSquareClass.shortCurve_elliptic_map

#print axioms CoverageSquareClass.scale_comp_cancel

#print axioms CoverageSquareClass.scaled_pair_inverse

#print axioms CoverageSquareClass.scaled_pair_fraction_not_square

#print axioms CoverageSquareClass.scaled_cubic_degree

#print axioms CoverageSquareClass.scaled_cubic_fraction_not_square

#print axioms CoverageSquareClass.mapped_scaled_pair_fraction_not_square

namespace CoverageSquareClass
theorem cubic_formula {K:Type*} [Field K] (a b:K) :
    cubic a b=Polynomial.C 1*Polynomial.X^3+Polynomial.C 0*Polynomial.X^2+
      Polynomial.C a*Polynomial.X+Polynomial.C b := by
  apply Polynomial.ext
  intro n
  simp only [cubic]
end CoverageSquareClass
#print axioms CoverageSquareClass.cubic_formula
