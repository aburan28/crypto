import MachineHistoryRecordProducer
import ECDLPDriverOutputLength
import PrefixOracleCost

/-! Actual scheduled single-record source execution and its subexponential rate under canonical-input, threshold and footprint premises. Excludes input encoding, schedule/program construction and the whole solver. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem prefix_initialized_history_record :
    ∀ q, 1 ≤ q → ∃ N C, ∀ x : Inst,
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      let r := PrefixGrowingSchedule (Nat.size x.1)
      let oracle := wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
      ∀ history k : ℕ, 2 ≠ history → (drvZ (r+1) oracle).narrs ≤ history →
      (drvZ (r+1) oracle).nvars ≤ k+2 → 9 ≤ k+2 →
      ∀ st : St, st.ar 0 = startingMemory (encB x) →
      let result := Cmd.run (.seq prepareDriver (.seq (drvZ (r+1) oracle)
        (appendRecord 2 history k))) st
      let code := encodeParsedMachineOutput (parsedLexLeast r x)
      result.1.ar history (st.sc (k+2)) = code.length ∧
      (∀ b (hb : b < code.length),
        decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
      result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
      (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
      result.2 ≤ drvBound (r+1) (encB x).length (C*2^(Nat.size x.1/q)) +
        14*(code.length+1)+40 := by
  classical
  intro q hq
  obtain ⟨N, C, hC⟩ := prefix_guarded_oracle_canonical q hq
  refine ⟨N, C, fun x hn hG hpre ha hb hx hy history k hne harr hvars hk st hinput => ?_⟩
  have ho : Orc (wrapCmd (lenCmd ((PrefixGrowingSchedule (Nat.size x.1))+1)) (oraC1 ((PrefixGrowingSchedule (Nat.size x.1))+1) 1400 (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))))) (startingMemory (encB x)) (encB x).length
      (Zc ((PrefixGrowingSchedule (Nat.size x.1))+1) x) (okInst ((PrefixGrowingSchedule (Nat.size x.1))+1) x) (C*2^(Nat.size x.1/q)) := by
    refine ⟨fun s τ h0 hA h2 hbits _ => ?_⟩
    exact hC x hn hG hpre ha hb hx hy τ s ⟨h0, hA, h2, hbits⟩
  exact initialized_driver_append_history (PrefixGrowingSchedule (Nat.size x.1)) history k (wrapCmd (lenCmd ((PrefixGrowingSchedule (Nat.size x.1))+1)) (oraC1 ((PrefixGrowingSchedule (Nat.size x.1))+1) 1400 (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1)) (Ereal2 (PrefixGrowingSchedule (Nat.size x.1))) (gEreal2 (PrefixGrowingSchedule (Nat.size x.1))) (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))))) x _
    (prefix_guarded_oracle_keep (Nat.size x.1)) ho hne harr hvars hk st hinput
end TensorBoundaryBounds
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem prefix_initialized_history_record_subexponential :
    ∀ q, 1 ≤ q → ∃ N C, ∀ x : Inst,
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
      let r := PrefixGrowingSchedule (Nat.size x.1)
      let oracle := wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
      ∀ history k : ℕ, 2 ≠ history → (drvZ (r+1) oracle).narrs ≤ history →
      (drvZ (r+1) oracle).nvars ≤ k+2 → 9 ≤ k+2 →
      ∀ st : St, st.ar 0 = startingMemory (encB x) →
      let result := Cmd.run (.seq prepareDriver (.seq (drvZ (r+1) oracle)
        (appendRecord 2 history k))) st
      let code := encodeParsedMachineOutput (parsedLexLeast r x)
      result.1.ar history (st.sc (k+2)) = code.length ∧
      (∀ b (hb : b < code.length),
        decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
      result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
      (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
      result.2 ≤ C*2^(Nat.size x.1/q) := by
  classical
  intro q hq
  obtain ⟨N, Ce, hC⟩ := prefix_initialized_history_record (2*q) (by omega)
  obtain ⟨D, hD⟩ := driver_bound_rate_transfer 16 q hq
  refine ⟨N, 2*D*(Ce+1), fun x hn hG hpre ha hb hx hy history k hne harr hvars hk st hinput => ?_⟩
  have h := hC x hn hG hpre ha hb hx hy history k hne harr hvars hk st hinput
  have hlen : (encB x).length ≤ 16*(Nat.size x.1+1) := by
    obtain ⟨p, a, b, xx, yy, π⟩ := x
    have hπ : π = [] := hpre
    subst π
    exact canonical_encB_length p a b xx yy ha.le hb.le hx.le hy.le
  have hout : (encodeParsedMachineOutput (parsedLexLeast (PrefixGrowingSchedule (Nat.size x.1)) x)).length ≤
      (PrefixGrowingSchedule (Nat.size x.1)+1)*((encB x).length+1)+1 := by
    rw [encodeParsedMachineOutput_parsedLexLeast]
    exact encOut_lexLeast_length_le _ x
  refine ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1, ?_⟩
  calc
    _ ≤ 2*drvBound (PrefixGrowingSchedule (Nat.size x.1)+1) (encB x).length
        (Ce*2^(Nat.size x.1/(2*q))) :=
      h.2.2.2.2.trans (driver_append_bound_le_twice _ _ _ _ hout)
    _ ≤ 2*(D*(Ce+1)*2^(Nat.size x.1/q)) :=
      Nat.mul_le_mul_left 2 (hD _ _ _ _ Ce
        (Nat.succ_le_succ (prefixGrowingSchedule_le _)) hlen le_rfl)
    _ = 2*D*(Ce+1)*2^(Nat.size x.1/q) := by ring
end TensorBoundaryBounds
