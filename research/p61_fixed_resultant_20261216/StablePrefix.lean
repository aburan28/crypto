import ChainDegree
import PrefixList
import ProductStep

noncomputable section
namespace FixedResultant
open Polynomial LiftMean LastCoordinate

variable {F K : Type} [Field F] [Field K]

theorem chainNonzero (a b z : K) [(primary a b).IsElliptic]
    (odd : (4 : K) ≠ 0) (xs : List K) : chain a b z xs ≠ 0 := by
  induction xs with
  | nil => exact X_sub_C_ne_zero z
  | cons x xs ih => exact stepNonzero a b x odd _ _ ih (chainDegree a b z xs)

/-- Every field map gives a nonzero polynomial, even when an intermediate
stage loses affine degree. The map need not embed the parameter ring. -/
theorem labelNonzero (a b z : F) [(primary a b).IsElliptic]
    (odd : (4 : F) ≠ 0) (ts : List F) (φ : F[X] →+* K) :
    (labelForm a b z ts).map φ ≠ 0 := by
  let ι := φ.comp C
  have elliptic : (primary (φ (C a)) (φ (C b))).IsElliptic := by
    change (primary (ι a) (ι b)).IsElliptic
    simpa [primary, WeierstrassCurve.map] using
      (inferInstance : (WeierstrassCurve.map (primary a b) ι).IsElliptic)
  have four : (4 : K) ≠ 0 := by
    simpa only [map_ofNat] using (map_ne_zero_iff ι ι.injective).mpr odd
  rw [labelForm, chainMap]
  exact chainNonzero _ _ _ four _

theorem translateNonzero (f : K[X]) (x : K) (ne : f ≠ 0) :
    f.comp (C x + X) ≠ 0 := by
  intro eq
  have inv := congrArg (fun q : K[X] => q.comp (X - C x)) eq
  simp only [comp_assoc, add_comp, C_comp, X_comp, add_sub_cancel, zero_comp] at inv
  apply ne
  simpa using inv

/-- A bounded prefix with a specified shift and nonvanishing under all
field specializations. The identification of the roots with group sums
is a separate assertion. -/
theorem stablePrefix (a b z : F) [(primary a b).IsElliptic]
    (odd : (4 : F) ≠ 0) (ts : List F) (len : ts.length = 12) :
    ∃ p : LastCoordinate.Prefix F,
      (∀ t, shift t p.entries = (labelForm a b z ts).comp (C (C t * X) + X)) ∧
      ∀ (K : Type) [Field K] (φ : F[X] →+* K) (t : F),
        (shift t p.entries).map φ ≠ 0 := by
  have bound := labelBox a b z ts
  rw [len] at bound
  have nz : labelForm a b z ts ≠ 0 := by
    have h := labelNonzero a b z odd ts (evalRingHom 0)
    exact fun eq => h (by rw [eq, Polynomial.map_zero])
  obtain ⟨p,eq⟩ := asForm (labelForm a b z ts) 4096 (13*4096) bound.1 bound.2 nz
  refine ⟨p,eq,?_⟩
  intro L field φ t
  rw [eq, map_comp, Polynomial.map_add, map_C, map_X]
  exact translateNonzero _ _ (labelNonzero a b z odd ts φ)

end FixedResultant
#print axioms FixedResultant.chainNonzero
#print axioms FixedResultant.labelNonzero
#print axioms FixedResultant.translateNonzero
#print axioms FixedResultant.stablePrefix
