import ECDLPPointwiseOracle
import PrefixCoverageCost

/-! Actual scheduled oracle calls, including frame setup and rejected prefixes.
Residual costs remain explicit until an encoded-input-length bound is supplied. -/
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L65 ECDLP.L70 ECDLP.L77 ECDLP.L78
open ECDLP.L71 ECDLP.L80 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Good calls include the real setup, shifted execution and answer copy. -/
theorem prefix_oraC1_correct_and_cost :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst) (τ : List Bool),
      N ≤ Nat.size x.1 →
      Good (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ →
      ∀ st : St, Conf x τ st →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let result := Cmd.run (oraC1 (r + 1) 1400
          (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r))) st
        result.1.sc 3 = (if 0 < Zc (r + 1) x τ then 0 else 1) ∧
        result.2 ≤ PB (r + 1) (encB x).length + C * 2 ^ (Nat.size x.1 / k) + 5 := by
  classical
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_long_engine_correct_and_subexponential k hk
  refine ⟨N, C, fun x τ hn hG st hconf => ?_⟩
  exact oraC1_spec_pointwise (PrefixGrowingSchedule (Nat.size x.1)) 1400 le_rfl
    (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))) x τ st hconf hG
    (C * 2 ^ (Nat.size x.1 / k)) (fun q hq => hC x τ hn hG q hq)

/-- Every queried prefix includes the actual length guard. Overlong prefixes
are answered by the skip branch without invoking the direct engine. -/
theorem prefix_guarded_oracle_correct_and_cost :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → ∀ (τ : List Bool) (st : St), Conf x τ st →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let result := Cmd.run (wrapCmd (lenCmd (r + 1))
          (oraC1 (r + 1) 1400
            (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))) st
        result.1.sc 3 = (if 0 < Zc (r + 1) x τ then 1 else 0) ∧
        result.2 ≤ Tl (r + 1) (encB x).length + PB (r + 1) (encB x).length +
          C * 2 ^ (Nat.size x.1 / k) + 11 := by
  classical
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_long_engine_correct_and_subexponential k hk
  refine ⟨N, C, fun x hn hGx τ st hconf => ?_⟩
  exact guarded_oraC1_spec_pointwise (PrefixGrowingSchedule (Nat.size x.1)) 1400 le_rfl
    (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))) x τ st hconf hGx
    (C * 2 ^ (Nat.size x.1 / k)) (fun hG q hq => hC x τ hn hG q hq)

/-- Canonically bounded input codes turn the actual residual into a fixed
length polynomial, uniformly over the prefix arity. -/
theorem prefix_oracle_setup_polynomial (A n L : ℕ) (hL : L ≤ A * (n + 1)) :
    let m := PrefixGrowingSchedule n + 1
    Tl m L + PB m L + 11 ≤ 50000 * (A + 11) ^ 7 * (n + 1) ^ 7 := by
  have hm := prefixGrowingSchedule_le n
  have hu : PrefixGrowingSchedule n + 1 + L + 10 ≤ (A + 11) * (n + 1) := by
    nlinarith
  calc
    _ ≤ 50000 * (PrefixGrowingSchedule n + 1 + L + 10) ^ 7 :=
      oracle_setup_polynomial _ L
    _ ≤ 50000 * ((A + 11) * (n + 1)) ^ 7 :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hu _)
    _ = _ := by ring

/-- The actual guarded source oracle has a uniform subexponential bound when
the encoded input has an explicit linear field-length bound. -/
theorem prefix_guarded_oracle_subexponential (A : ℕ) :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → (encB x).length ≤ A * (Nat.size x.1 + 1) →
      ∀ (τ : List Bool) (st : St), Conf x τ st →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let result := Cmd.run (wrapCmd (lenCmd (r + 1))
          (oraC1 (r + 1) 1400
            (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))) st
        result.1.sc 3 = (if 0 < Zc (r + 1) x τ then 1 else 0) ∧
        result.2 ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨N, Ce, hCe⟩ := prefix_guarded_oracle_correct_and_cost k hk
  obtain ⟨Cp, hCp⟩ := lengthPolynomialCost_along_schedule
    (50000 * (A + 11) ^ 7) 7 PrefixGrowingSchedule k hk
  refine ⟨N, Cp + Ce, fun x hn hG hL τ st hconf => ?_⟩
  obtain ⟨hv, ht⟩ := hCe x hn hG τ st hconf
  have hp := prefix_oracle_setup_polynomial A (Nat.size x.1) (encB x).length hL
  have hc := hCp (Nat.size x.1)
  dsimp only [LengthPolynomialCost] at hc
  exact ⟨hv, by nlinarith⟩

/-- Canonical-coordinate input specialization discharges the encoding bound.
The current prefix is query data; the initial instance prefix is empty. -/
theorem prefix_guarded_oracle_canonical :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      ∀ (τ : List Bool) (st : St), Conf x τ st →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let result := Cmd.run (wrapCmd (lenCmd (r + 1))
          (oraC1 (r + 1) 1400
            (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))) st
        result.1.sc 3 = (if 0 < Zc (r + 1) x τ then 1 else 0) ∧
        result.2 ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_guarded_oracle_subexponential 16 k hk
  refine ⟨N, C, fun x hn hG hpre ha hb hx hy τ st hconf => ?_⟩
  have hlen : (encB x).length ≤ 16 * (Nat.size x.1 + 1) := by
    obtain ⟨p, a, b, xR, yR, π⟩ := x
    have hπ : π = [] := hpre
    subst π
    exact canonical_encB_length p a b xR yR ha.le hb.le hx.le hy.le
  exact hC x hn hG hlen τ st hconf

/-- The scheduled guarded command also meets the driver's preservation contract. -/
theorem prefix_guarded_oracle_keep (n : ℕ) :
    let r := PrefixGrowingSchedule n
    Keep (wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
      (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))) :=
  wrapCmd_keep (lenCmd_keep _) (oraC1_keep _ 1400 le_rfl _)

end TensorBoundaryBounds
