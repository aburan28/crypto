import SeriesShift
import PrimitiveLift
import LinearOrder

noncomputable section
namespace SplitOrder
open Polynomial

variable {F I : Type} [Field F] [DecidableEq F]

/-- In coefficient k, at most k vanishing constant factors can be replaced
by linear terms. This also covers k above the number of vanishing factors. -/
theorem seriesOrder (s : Finset I) (u v : I → PowerSeries F) (k : ℕ) :
    (PowerSeries.X : PowerSeries F) ^ ((s.filter fun i => PowerSeries.constantCoeff (u i) = 0).card - k) ∣
      (∏ i ∈ s, (C (u i) + C (v i) * X)).coeff k := by
  classical
  induction s using Finset.induction_on generalizing k with
  | empty => simp
  | @insert i s hi ih =>
    let m := (s.filter fun j => PowerSeries.constantCoeff (u j) = 0).card
    let e : ℕ := if PowerSeries.constantCoeff (u i) = 0 then 1 else 0
    have size : ((insert i s).filter fun j => PowerSeries.constantCoeff (u j) = 0).card = m + e := by
      have fresh : i ∉ (s.filter fun j => PowerSeries.constantCoeff (u j) = 0) :=
        fun h => hi (Finset.mem_filter.mp h).1
      rw [Finset.filter_insert]
      by_cases hit : PowerSeries.constantCoeff (u i) = 0
      · rw [ite_eq_left hit, Finset.card_insert_of_notMem fresh]
        simp only [e, ite_eq_left hit, m]
      · rw [ite_eq_right hit]
        simp only [e, ite_eq_right hit, Nat.add_zero, m]
    have factor : (PowerSeries.X : PowerSeries F)^e ∣ u i := by
      unfold e
      split
      · next h => rw [pow_one]; exact PowerSeries.X_dvd_iff.mpr h
      · simp
    rw [size, Finset.prod_insert hi, add_mul, mul_assoc, coeff_add,
      coeff_C_mul, coeff_C_mul]
    refine dvd_add ?_ ?_
    · refine dvd_trans (pow_dvd_pow _ (show m + e - k ≤ e + (m - k) by omega)) ?_
      rw [pow_add]
      exact mul_dvd_mul factor (ih k)
    · cases k with
      | zero => rw [coeff_X_mul_zero, mul_zero]; exact dvd_zero _
      | succ j =>
        rw [coeff_X_mul]
        have small : e ≤ 1 := by unfold e; split <;> decide
        refine dvd_mul_of_dvd_right ?_ _
        exact dvd_trans (pow_dvd_pow _ (show m + e - (j+1) ≤ m - j by omega)) (ih j)

variable {d : ℕ}

/-- Normalization over the series ring can forget the ordering of the factors.
Only the total number of lines vanishing after reduction is used. -/
theorem atSeries (Q : Polynomial (PowerSeries F))
    (nz : Q.map PowerSeries.constantCoeff ≠ 0)
    (c : FractionRing (PowerSeries F)) (u v : Fin d → FractionRing (PowerSeries F))
    (prod : Q.map (algebraMap (PowerSeries F) (FractionRing (PowerSeries F))) =
      C c * ∏ i, (C (u i) + C (v i) * X)) (k : ℕ) :
    (PowerSeries.X : PowerSeries F) ^
      ((Q.map PowerSeries.constantCoeff).natTrailingDegree - k) ∣ Q.coeff k := by
  have ne : Q ≠ 0 := fun e => nz (by rw [e, Polynomial.map_zero])
  obtain ⟨a,l,m,eq⟩ := primitiveLift Q c u v ne prod
  let ρ := PowerSeries.constantCoeff (R := F)
  have res := congrArg (Polynomial.map ρ) eq
  simp only [Polynomial.map_mul, map_C, Polynomial.map_prod, Polynomial.map_add, map_X] at res
  rw [lineCount _ (ρ a) (fun i => ρ (l i)) (fun i => ρ (m i)) nz res, eq, coeff_C_mul]
  exact dvd_mul_of_dvd_right (seriesOrder Finset.univ l m k) _

/-- A jump in order in the outer variable forces a root of the original
coefficient. The splitting field here is the fraction field of F[[Z]]. -/
theorem rootJump (a : F) (P : Polynomial F[X]) (nz : P.map (evalRingHom a) ≠ 0)
    (c : FractionRing (PowerSeries F)) (u v : Fin d → FractionRing (PowerSeries F))
    (prod : P.map ((algebraMap (PowerSeries F) (FractionRing (PowerSeries F))).comp
      (around a)) = C c * ∏ i, (C (u i) + C (v i) * X))
    (j : ℕ) (hj : P.coeff j ≠ 0) :
    (P.map (evalRingHom a)).natTrailingDegree - j ≤ (P.coeff j).rootMultiplicity a := by
  have ev : (P.map (around a)).map PowerSeries.constantCoeff = P.map (evalRingHom a) := by
    rw [Polynomial.map_map]
    exact congrArg (fun i => P.map i) (RingHom.ext fun f => specialize a f)
  have jump := atSeries (P.map (around a)) (by rwa [ev]) c u v
    (by rwa [Polynomial.map_map]) j
  rw [ev, coeff_map] at jump
  rw [le_rootMultiplicity_iff hj]
  exact descend a _ _ jump

end SplitOrder
#print axioms SplitOrder.seriesOrder
#print axioms SplitOrder.atSeries
#print axioms SplitOrder.rootJump
