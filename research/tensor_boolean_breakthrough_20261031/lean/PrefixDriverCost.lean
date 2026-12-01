import ECDLPPointwiseDriver
import PrefixOracleCost
import MachineLabelRecode

/-! Scheduled decomposition-driver execution with its actual source bound. -/
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- The full prefix driver returns the existing decomposition-string specification
and includes its actual oracle calls, rounds, parsing and output work. -/
theorem prefix_driver_canonical :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let oracle := wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
          (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
        outOf ((srcOut (drvZ (r + 1) oracle) (encB x)).ar 2) = encOut (lexLeast (r + 1) x) ∧
        srcCost (drvZ (r + 1) oracle) (encB x) ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨N, Ce, hCe⟩ := prefix_guarded_oracle_canonical (2 * k) (by omega)
  obtain ⟨D, hD⟩ := driver_bound_rate_transfer 16 k hk
  refine ⟨N, D * (Ce + 1), fun x hn hGx hpre ha hb hx hy => ?_⟩
  have ho : Orc (wrapCmd (lenCmd (PrefixGrowingSchedule (Nat.size x.1) + 1)) (oraC1 (PrefixGrowingSchedule (Nat.size x.1) + 1) 1400 (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1))))))
      (startingMemory (encB x)) (encB x).length
      (Zc (PrefixGrowingSchedule (Nat.size x.1) + 1) x) (okInst (PrefixGrowingSchedule (Nat.size x.1) + 1) x)
      (Ce * 2 ^ (Nat.size x.1 / (2 * k))) := by
    refine ⟨fun st τ h0 hA h2 hbits _ => ?_⟩
    exact hCe x hn hGx hpre ha hb hx hy τ st ⟨h0, hA, h2, hbits⟩
  have hdriver := driver_out_pointwise (PrefixGrowingSchedule (Nat.size x.1) + 1) (wrapCmd (lenCmd (PrefixGrowingSchedule (Nat.size x.1) + 1)) (oraC1 (PrefixGrowingSchedule (Nat.size x.1) + 1) 1400 (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))))) x
    (Ce * 2 ^ (Nat.size x.1 / (2 * k))) (prefix_guarded_oracle_keep (Nat.size x.1)) ho
  have hlen : (encB x).length ≤ 16 * (Nat.size x.1 + 1) := by
    obtain ⟨p, a, b, xR, yR, π⟩ := x
    have hπ : π = [] := hpre
    subst π
    exact canonical_encB_length p a b xR yR ha.le hb.le hx.le hy.le
  exact ⟨hdriver.1, hdriver.2.trans (hD _ _ _ _ Ce
    (Nat.succ_le_succ (prefixGrowingSchedule_le _)) hlen le_rfl)⟩

/-- Whenever a decomposition exists, the actual driver output encodes a member
of the source's decomposition-string set. Tuple-point decoding is separate. -/
theorem prefix_driver_returns_member :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      (strings (PrefixGrowingSchedule (Nat.size x.1) + 1) x).Nonempty →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let oracle := wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
          (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
        ∃ s : List Bool, s ∈ strings (r + 1) x ∧
          outOf ((srcOut (drvZ (r + 1) oracle) (encB x)).ar 2) = true :: s ∧
          srcCost (drvZ (r + 1) oracle) (encB x) ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_driver_canonical k hk
  refine ⟨N, C, fun x hn hGx hpre ha hb hx hy hne => ?_⟩
  obtain ⟨hv, ht⟩ := hC x hn hGx hpre ha hb hx hy
  obtain ⟨s, hlex, hmem⟩ := lexLeast_returns_witness
    (PrefixGrowingSchedule (Nat.size x.1) + 1) x hne
  refine ⟨s, hmem, ?_, ht⟩
  rw [hv, hlex]
  rfl

/-- The existing executable output decoder reads exactly the structured
collector answer. This equality does not charge decoder execution. -/
theorem prefix_driver_parsed_output :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        let oracle := wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
          (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
        decodeParsedMachineOutput (r + 1)
          (outOf ((srcOut (drvZ (r + 1) oracle) (encB x)).ar 2)) =
            some (parsedLexLeast r x) ∧
        srcCost (drvZ (r + 1) oracle) (encB x) ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_driver_canonical k hk
  refine ⟨N, C, fun x hn hGx hpre ha hb hx hy => ?_⟩
  obtain ⟨hv, ht⟩ := hC x hn hGx hpre ha hb hx hy
  refine ⟨?_, ht⟩
  rw [hv, ← encodeParsedMachineOutput_parsedLexLeast]
  exact decodeParsedMachineOutput_encode _ _

end TensorBoundaryBounds
