import PrefixCoverageCost
import MachineOracleBridge
import Mathlib.Analysis.SpecialFunctions.Pow.NthRootLemmas
import MachinePrimeCoverage

namespace TensorBoundaryBounds
open ECDLP.L65
theorem production_admissible_engine_value_lt_field (p r : Nat) (hr : 1 ≤ r)
    (hadm : ProductionStageAdmissible r (Nat.size p)) :
    2^ProductionExplicitExponent r (Nat.size p) < p := by
  have ha := hadm
  simp only [ProductionStageAdmissible, Bool.and_eq_true,
    decide_eq_true_eq, List.all_eq_true] at ha
  have hz : ProductionExplicitExponent r (Nat.size p) ≤ Nat.size p / 4809 := by
    simpa using ha.2 0 (by simp; omega)
  have hlo := concrete_uniReq_exponent_lower_bound
    (productionExplicitExponent_req r (Nat.size p))
  have hx := Xs_pos (Nat.size p)
  have hpos : 1 ≤ ProductionExplicitExponent r (Nat.size p) := by
    apply le_trans _ hlo
    have hx3 : 1 ≤ Xs (Nat.size p)^3 := Nat.one_le_pow _ _ hx
    nlinarith
  have hbudget : ProductionExplicitExponent r (Nat.size p)*4809 ≤ Nat.size p :=
    (Nat.le_div_iff_mul_le (by decide)).mp hz
  have he : ProductionExplicitExponent r (Nat.size p)+1 < Nat.size p := by omega
  have hp := Nat.lt_size.mp he
  have hpowpos : 0 < 2^ProductionExplicitExponent r (Nat.size p) := by positivity
  rw [pow_succ] at hp
  omega

end TensorBoundaryBounds


namespace Nat
theorem minimal_root_interval_short (p T r : Nat) (hr : 1 ≤ r) (hT : 5 ≤ T)
    (hmin : (T-1)^(r+1) < p) : 3*T < p := by
  have hpoly : 3*T ≤ (T-1)^2 := by
    have ht : T-1+1 = T := Nat.sub_add_cancel (by omega)
    nlinarith
  have hpow : (T-1)^2 ≤ (T-1)^(r+1) := Nat.pow_le_pow_right (by omega) (by omega)
  exact (hpoly.trans hpow).trans_lt hmin
end Nat
namespace TensorBoundaryBounds
open ECDLP.L65
theorem canonical_arity_threshold_of_admissible (p r : Nat) (hr : 1 ≤ r)
    (hadm : ProductionStageAdmissible r (Nat.size p)) :
    3*(2^(2*(r+1))*(2*(r+1)))^2 < p := by
  have hfield := production_admissible_engine_value_lt_field p r hr hadm
  have hlo := concrete_uniReq_exponent_lower_bound (productionExplicitExponent_req r (Nat.size p))
  have hx3 : 1 ≤ (Xs (Nat.size p))^3 := Nat.one_le_pow _ _ (Xs_pos _)
  have hc := Nat.mul_le_mul_left (20532*(r+1)) hx3
  simp only [Nat.mul_one] at hc
  have hz : 6*r+10 ≤ ProductionExplicitExponent r (Nat.size p) := by omega
  have hb : 2*(r+1) ≤ 2^(r+2) := by
    calc
      _ ≤ 2*2^(r+1) := Nat.mul_le_mul_left 2 (r+1).lt_two_pow_self.le
      _ = _ := by rw [show r+2 = (r+1)+1 by omega, pow_succ]; ring
  calc
    _ ≤ 4*(2^(2*(r+1))*2^(r+2))^2 :=
      Nat.mul_le_mul (by decide) (Nat.pow_le_pow_left (Nat.mul_le_mul_left _ hb) 2)
    _ = 2^(6*r+10) := by
      rw [show (4 : Nat) = 2^2 by decide, ← pow_add, ← pow_mul, ← pow_add]
      congr 1
      ring
    _ ≤ 2^ProductionExplicitExponent r (Nat.size p) := Nat.pow_le_pow_right (by decide) hz
    _ < _ := hfield

theorem canonical_covering_root_numeric_bounds (p T r : Nat) (hr : 1 ≤ r)
    (hadm : ProductionStageAdmissible r (Nat.size p)) (hroot : p ≤ T^(r+1)) :
    12*r < T ∧ 5 ≤ T := by
  have hfield := (canonical_threshold_power_bound_of_scale r (Nat.size p)
    (production_stage_le_network_scale r (Nat.size p) hadm)).trans_lt
      (production_admissible_engine_value_lt_field p r hr hadm)
  have hb : 1024*(r+2) ≤ (1024*(r+2))^(6*(r+1)+6) :=
    Nat.le_self_pow (by omega) _
  have hT : 1024*(r+2) < T := by
    by_contra h
    have hp := Nat.pow_le_pow_left ((show T ≤ 1024*(r+2) by omega).trans hb) (r+1)
    exact (not_lt_of_ge hp) (hfield.trans_le hroot)
  constructor <;> omega
end TensorBoundaryBounds
namespace Nat
theorem covering_nthRoot_spec (p r : Nat) (hp : 0 < p) :
    (Nat.nthRoot (r+1) (p-1))^(r+1) < p ∧
      p ≤ (Nat.nthRoot (r+1) (p-1)+1)^(r+1) := by
  have hlo := Nat.pow_nthRoot_le (n := r+1) (a := p-1) (Or.inl (by omega))
  have hhi := Nat.lt_pow_nthRoot_add_one (show r+1 ≠ 0 by omega) (p-1)
  constructor <;> omega
end Nat
namespace TensorBoundaryBounds
theorem minimalIntegralRoot_eq_nthRoot (p r : Nat) (hp : 0 < p) :
    sInf {B : Nat | p ≤ B^(r+1)} = Nat.nthRoot (r+1) (p-1)+1 := by
  obtain ⟨hlo,hhi⟩ := Nat.covering_nthRoot_spec p r hp
  apply minimalIntegralRoot_eq p _ (r+1) _ hhi
  simpa only [Nat.add_sub_cancel] using hlo
end TensorBoundaryBounds
namespace ZMod
theorem positiveInterval_card_and_val (p T : Nat) (hT : T < p) :
    ((Finset.Icc 1 T).image (fun x : Nat => (x : ZMod p))).card = T ∧
      ∀ x ∈ (Finset.Icc 1 T).image (fun x : Nat => (x : ZMod p)),
        0 < x.val ∧ x.val ≤ T := by
  have hinj : Set.InjOn (fun x : Nat => (x : ZMod p)) (Finset.Icc 1 T) := by
    intro a ha b hb hab
    have ha' : a < p := (Finset.mem_Icc.mp ha).2.trans_lt hT
    have hb' : b < p := (Finset.mem_Icc.mp hb).2.trans_lt hT
    have h := congrArg ZMod.val hab
    simpa only [ZMod.val_natCast_of_lt ha', ZMod.val_natCast_of_lt hb'] using h
  constructor
  · rw [Finset.card_image_iff.mpr hinj]
    simp
  · intro x hx
    obtain ⟨a,ha,rfl⟩ := Finset.mem_image.mp hx
    obtain ⟨ha1,haT⟩ := Finset.mem_Icc.mp ha
    rw [ZMod.val_natCast_of_lt (haT.trans_lt hT)]
    exact ⟨ha1,haT⟩
end ZMod
namespace TensorBoundaryBounds
open ECDLP.L65
theorem canonical_interval_coverage_numeric (p r : Nat) (hp : 0 < p) (hr : 1 ≤ r)
    (hadm : ProductionStageAdmissible r (Nat.size p)) :
    let B := Nat.nthRoot (r+1) (p-1)+1
    let T := (Finset.Icc 1 B).image (fun x : Nat => (x : ZMod p))
    T.card = B ∧ (∀ x ∈ T, 0 < x.val ∧ x.val ≤ B) ∧
      12*r < T.card ∧ 324 ≤ p ∧ 2 ≤ T.card ∧
      (T.card-1)^(r+1) < p ∧ p ≤ T.card^(r+1) ∧ 3*B < p ∧
      3*(2^(2*(r+1))*(2*(r+1)))^2 < p ∧
      2^(r+1)*(2*(48*4^(r+1)*zmodCanonicalEnergyLinearConstant r)*
        (2*(r+1)*2^r+1)) ≤ T.card := by
  let B := Nat.nthRoot (r+1) (p-1)+1
  obtain ⟨hmin,hcover⟩ := Nat.covering_nthRoot_spec p r hp
  have hmin' : (B-1)^(r+1) < p := by simpa only [B,Nat.add_sub_cancel] using hmin
  obtain ⟨harity,hfive⟩ := canonical_covering_root_numeric_bounds p B r hr hadm hcover
  have hshort := Nat.minimal_root_interval_short p B r hr hfive hmin'
  have hbp : B < p := by omega
  obtain ⟨hcard,hvals⟩ := ZMod.positiveInterval_card_and_val p B hbp
  have hfield := production_admissible_engine_value_lt_field p r hr hadm
  have hlo := concrete_uniReq_exponent_lower_bound (productionExplicitExponent_req r (Nat.size p))
  have hx3 : 1 ≤ (Xs (Nat.size p))^3 := Nat.one_le_pow _ _ (Xs_pos _)
  have hc := Nat.mul_le_mul_left (20532*(r+1)) hx3
  simp only [Nat.mul_one] at hc
  have hz : 10 ≤ ProductionExplicitExponent r (Nat.size p) := by omega
  have hpow : 1024 ≤ 2^ProductionExplicitExponent r (Nat.size p) := by
    change 2^10 ≤ 2^ProductionExplicitExponent r (Nat.size p)
    exact Nat.pow_le_pow_right (by decide) hz
  have hlarge : 324 ≤ p := by omega
  have hroot := canonical_root_threshold_le_of_field_large p B r hcover
    ((canonical_threshold_power_bound_of_scale r (Nat.size p)
      (production_stage_le_network_scale r (Nat.size p) hadm)).trans_lt hfield)
  dsimp only
  rw [hcard]
  exact ⟨rfl,hvals,harity,hlarge,by omega,hmin',hcover,hshort,
    canonical_arity_threshold_of_admissible p r hr hadm,hroot⟩
end TensorBoundaryBounds
namespace TensorBoundaryBounds
theorem admissible_canonical_interval_coverage_and_draws
    (modulus n s : ℕ) [Fact modulus.Prime]
    (hn : 1 ≤ n)
    (hChar : ringChar (ZMod modulus) ≠ 2)
    (twoNonzeroBase : (2 : ZMod modulus) ≠ 0)
    (B : ZMod modulus)
    [(shortCharacterCurve 0 0 B).IsElliptic]
    (hDelta : (ECDLP.L43.shortW (0 : ZMod modulus) B).Δ ≠ 0)
    (cubicNonsingular : (27 : ZMod modulus) * B ^ 2 ≠ 0)
    (BNonzero : B ≠ 0)
    (hadm : ProductionStageAdmissible n (Nat.size modulus)) :
    let X := Nat.nthRoot (n+1) (modulus-1)+1
    let T := (Finset.Icc 1 X).image (fun x : Nat => (x : ZMod modulus))
    ∃ Good : Finset (ZMod modulus)ˣ,
      Fintype.card (ZMod modulus)ˣ ≤ 12 * Good.card ∧
      ∀ u ∈ Good,
        T.card ≤ 2 *
          (ECDLP.L43.fb
            ((u : ZMod modulus) ^ 4 * 0)
            ((u : ZMod modulus) ^ 6 * B) T).card ∧
        ((1 : ℝ) /
              (6 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n))) *
              Fintype.card
                (ECDLP.L43.shortW
                  ((u : ZMod modulus) ^ 4 * 0)
                  ((u : ZMod modulus) ^ 6 * B)).Point ≤
            (((decompositionCoverage
              (ECDLP.L43.shortW
                ((u : ZMod modulus) ^ 4 * 0)
                ((u : ZMod modulus) ^ 6 * B))
              (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod modulus)) n).filter
              (fun R ↦ R ≠ 0)).card : ℝ) ∧
          2 * (((2 * sInf {root | modulus ≤ root ^ (n + 1)} + s : ℕ) : ℝ)) ≤
            ((1 : ℝ) /
              (6 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n))) *
              (12 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n) *
                (2 * sInf {root | modulus ≤ root ^ (n + 1)} + s) : ℕ) := by
  let X := Nat.nthRoot (n+1) (modulus-1)+1
  let T := (Finset.Icc 1 X).image (fun x : Nat => (x : ZMod modulus))
  obtain ⟨hcard,hvals,harity,hlarge,htwo,hmin,hcover,hshort,ha,hroot⟩ :=
    canonical_interval_coverage_numeric modulus n (Fact.out : modulus.Prime).pos hn hadm
  exact zmodCanonical_oneTwelfth_machine_coverage_and_draws modulus X n s hn
    hChar twoNonzeroBase B hDelta cubicNonsingular BNonzero T
    (fun x hx => (hvals x hx).1) (fun x hx => (hvals x hx).2) harity
    (by simpa only [ZMod.card] using hlarge) htwo hmin hcover hshort ha hroot
end TensorBoundaryBounds
