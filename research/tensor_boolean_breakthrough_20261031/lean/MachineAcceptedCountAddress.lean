import MachineAcceptedFlagCount
import ECDLPExponentEncodingResources
import ECDLPScheduledArithmeticClosure
import PrefixCoverageCost

/-!
# Accepted-history count to bit-address execution

This module composes the compiled positive-flag counter with the fixed-width
binary serializer.  It proves that the resulting address is exactly the number
of accepted history entries, charges the source execution, and instantiates a
conservative width under the canonical growing-prefix draw envelope.

The result closes address generation only.  It does not load a point query,
account for adaptive retries, collect a full relation set, or recover a discrete
logarithm.
-/

namespace TensorBoundaryBounds

open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
open ECDLP.L76 ECDLP.L80
open Factoring.Aux.Trial

/-- Count accepted history flags and serialize the count into a bit array. -/
def acceptedCountAddressCmd
    (flags x y count tmp dst : ℕ) : Cmd :=
  .seq (comp (positiveFlagCount flags x y) count tmp)
    (initializedBitsC dst count)

/-- Source-cost envelope for counting and serializing an accepted address. -/
def AcceptedCountAddressWork
    (draws width : ℕ → ℕ → ℕ) (m L : ℕ) : ℕ :=
  (18 + 46 * draws m L) +
    (10 * width m L + 14 + draws m L * (25 * width m L + 11)) + 1

theorem acceptedCountAddressWork_along_schedule
    {draws width : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (hdraws : AlongScheduleSubexponential draws schedule)
    (hwidth : AlongScheduleSubexponential width schedule) :
    AlongScheduleSubexponential
      (AcceptedCountAddressWork draws width) schedule := by
  have hc (c : ℕ) := alongScheduleSubexponential_const c schedule
  have hscale (c : ℕ) {f : ℕ → ℕ → ℕ}
      (hf : AlongScheduleSubexponential f schedule) :
      AlongScheduleSubexponential (fun m L ↦ c * f m L) schedule :=
    alongScheduleSubexponential_mul (hc c) hf
  have hcount : AlongScheduleSubexponential
      (fun m L ↦ 18 + 46 * draws m L) schedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add (hc 18) (hscale 46 hdraws)
  have hwidthCost : AlongScheduleSubexponential
      (fun m L ↦ 10 * width m L + 14) schedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add (hscale 10 hwidth) (hc 14)
  have hinner : AlongScheduleSubexponential
      (fun m L ↦ 25 * width m L + 11) schedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add (hscale 25 hwidth) (hc 11)
  have hproduct : AlongScheduleSubexponential
      (fun m L ↦ draws m L * (25 * width m L + 11)) schedule :=
    alongScheduleSubexponential_mul hdraws hinner
  have hbits : AlongScheduleSubexponential
      (fun m L ↦
        (10 * width m L + 14) + draws m L * (25 * width m L + 11)) schedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hwidthCost hproduct
  have hmain : AlongScheduleSubexponential
      (fun m L ↦
        (18 + 46 * draws m L) +
          ((10 * width m L + 14) + draws m L * (25 * width m L + 11)))
      schedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hcount hbits
  change AlongScheduleSubexponential
    (fun m L ↦
      ((18 + 46 * draws m L) +
        ((10 * width m L + 14) + draws m L * (25 * width m L + 11))) + 1)
    schedule
  exact PrimeHowellBitCost.alongScheduleSubexponential_add hmain (hc 1)

/-- A conservative prefix address width: one more than the draw envelope. -/
def PrefixAcceptedCountWidth (s m L : ℕ) : ℕ :=
  CanonicalDrawBudgetEnvelope s m L + 1

def PrefixAcceptedCountAddressWork (s m L : ℕ) : ℕ :=
  AcceptedCountAddressWork (CanonicalDrawBudgetEnvelope s)
    (PrefixAcceptedCountWidth s) m L

theorem prefixAcceptedCountWidth_along_schedule (s : ℕ) :
    AlongScheduleSubexponential (PrefixAcceptedCountWidth s)
      PrefixGrowingSchedule := by
  exact PrimeHowellBitCost.alongScheduleSubexponential_add
    (prefix_draw_budget_envelope_along_schedule s)
    (alongScheduleSubexponential_const 1 PrefixGrowingSchedule)

theorem prefixAcceptedCountAddressWork_along_schedule (s : ℕ) :
    AlongScheduleSubexponential (PrefixAcceptedCountAddressWork s)
      PrefixGrowingSchedule := by
  exact acceptedCountAddressWork_along_schedule
    (prefix_draw_budget_envelope_along_schedule s)
    (prefixAcceptedCountWidth_along_schedule s)

/-- The prefix draw envelope always fits in the conservative address width. -/
theorem prefixAcceptedCountWidth_fits
    (s m L historyLength : ℕ)
    (h : historyLength ≤ CanonicalDrawBudgetEnvelope s m L) :
    historyLength < 2 ^ PrefixAcceptedCountWidth s m L := by
  apply lt_of_le_of_lt h
  unfold PrefixAcceptedCountWidth
  exact (Nat.lt_succ_self _).trans Nat.lt_two_pow_self

theorem acceptedCountAddressWork_bound
    (historyLength accepted draws width : ℕ)
    (hHistory : historyLength ≤ draws)
    (hAccepted : accepted ≤ historyLength) :
    (18 + 46 * historyLength) +
        (10 * width + 14 + accepted * (25 * width + 11)) + 1 ≤
      AcceptedCountAddressWork (fun _ _ ↦ draws) (fun _ _ ↦ width) 0 0 := by
  have hAcceptedDraws : accepted ≤ draws := hAccepted.trans hHistory
  have hProduct := Nat.mul_le_mul_right (25 * width + 11) hAcceptedDraws
  simp only [AcceptedCountAddressWork]
  omega

/-- Exact execution: the serialized address and retained scalar both equal the
number of accepted entries, with the counter and serializer source costs
charged. -/
theorem acceptedCountAddressCmd_run
    {O : Type} {m f : ℕ}
    (dec : O → Option (Fin m → Fin f)) (history : List O)
    (flags x y count tmp dst w : ℕ)
    (hxy : x ≠ y) (hx : x < tmp) (hy : y < tmp)
    (hcount : count < tmp) (h710 : 710 < tmp) (hcount710 : count ≠ 710)
    (hdst : dst ≠ 60) (hcountK : ¬ ZK count)
    (hcountB : ¬ Zb count)
    (st : St) (hwidth : st.sc 710 = w) (hw : 1 ≤ w)
    (hfit : history.length < 2 ^ w)
    (hlen : st.ar flags 0 = history.length)
    (hm : ∀ j < history.length,
      (0 < st.ar flags (j + 1)) ↔ accD dec history j) :
    let result := Cmd.run
      (acceptedCountAddressCmd flags x y count tmp dst) st
    V (result.1.ar dst) w = nColl dec history ∧
      valL (bitsW w (V (result.1.ar dst) w)) = nColl dec history ∧
      result.1.sc count = nColl dec history ∧
      result.2 ≤
        (18 + 46 * history.length) +
          (10 * w + 14 + nColl dec history * (25 * w + 11)) + 1 := by
  let first := Cmd.run (comp (positiveFlagCount flags x y) count tmp) st
  have hfirst := compiled_positiveFlagCount_nColl dec history
    flags x y count tmp hxy hx hy hcount st hlen hm
  have hfirstWidth : first.1.sc 710 = w := by
    exact (hfirst.2.1 710 h710 hcount710.symm).trans hwidth
  have hbits := initializedBitsC_run dst count hdst hcountK hcountB
    hcount710 first.1 w hfirstWidth hw
  dsimp only at hbits
  simp only [acceptedCountAddressCmd, Cmd.run_seq]
  have hnColl : nColl dec history < 2 ^ w := by
    apply lt_of_le_of_lt
    · unfold nColl
      exact List.countP_le_length
    · exact hfit
  have hvalue :
      V ((Cmd.run (initializedBitsC dst count) first.1).1.ar dst) w =
        nColl dec history := by
    simpa only [first, hfirst.1, Nat.mod_eq_of_lt hnColl] using hbits.1
  refine ⟨hvalue, ?_, ?_, ?_⟩
  · rw [valL_bitsW, hvalue, Nat.mod_eq_of_lt hnColl]
  · simpa only [first, hfirst.1] using hbits.2.2.1
  · have hfirstCost := hfirst.2.2.2
    have hbitsCost := hbits.2.2.2
    change first.2 ≤ 18 + 46 * history.length at hfirstCost
    rw [show first.1.sc count = nColl dec history from hfirst.1] at hbitsCost
    change first.2 +
      (Cmd.run (initializedBitsC dst count) first.1).2 + 1 ≤
        (18 + 46 * history.length) +
          (10 * w + 14 + nColl dec history * (25 * w + 11)) + 1
    omega

/-- Prefix-scheduled exact execution with the draw envelope proving that the
serialized accepted count cannot be truncated. -/
theorem prefixAcceptedCountAddressCmd_run
    {O : Type} {arity factorBaseSize : ℕ}
    (dec : O → Option (Fin arity → Fin factorBaseSize))
    (history : List O) (s m L : ℕ)
    (flags x y count tmp dst : ℕ)
    (hxy : x ≠ y) (hx : x < tmp) (hy : y < tmp)
    (hcount : count < tmp) (h710 : 710 < tmp) (hcount710 : count ≠ 710)
    (hdst : dst ≠ 60) (hcountK : ¬ ZK count)
    (hcountB : ¬ Zb count)
    (st : St)
    (hwidth : st.sc 710 = PrefixAcceptedCountWidth s m L)
    (hdraws : history.length ≤ CanonicalDrawBudgetEnvelope s m L)
    (hlen : st.ar flags 0 = history.length)
    (hm : ∀ j < history.length,
      (0 < st.ar flags (j + 1)) ↔ accD dec history j) :
    let result := Cmd.run
      (acceptedCountAddressCmd flags x y count tmp dst) st
    V (result.1.ar dst) (PrefixAcceptedCountWidth s m L) =
        nColl dec history ∧
      valL (bitsW (PrefixAcceptedCountWidth s m L)
        (V (result.1.ar dst) (PrefixAcceptedCountWidth s m L))) =
          nColl dec history ∧
      result.1.sc count = nColl dec history ∧
      result.2 ≤ PrefixAcceptedCountAddressWork s m L := by
  have hfit := prefixAcceptedCountWidth_fits s m L history.length hdraws
  have hrun := acceptedCountAddressCmd_run dec history
    flags x y count tmp dst (PrefixAcceptedCountWidth s m L)
    hxy hx hy hcount h710 hcount710 hdst hcountK hcountB st hwidth
    (by unfold PrefixAcceptedCountWidth; omega) hfit hlen hm
  dsimp only at hrun ⊢
  refine ⟨hrun.1, hrun.2.1, hrun.2.2.1, ?_⟩
  have hnColl : nColl dec history ≤ history.length := by
    unfold nColl
    exact List.countP_le_length
  exact hrun.2.2.2.trans (by
    simpa only [PrefixAcceptedCountAddressWork, PrefixAcceptedCountWidth,
      AcceptedCountAddressWork] using
      acceptedCountAddressWork_bound history.length (nColl dec history)
        (CanonicalDrawBudgetEnvelope s m L)
        (PrefixAcceptedCountWidth s m L) hdraws hnColl)

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.acceptedCountAddressCmd_run
#print axioms TensorBoundaryBounds.prefixAcceptedCountAddressCmd_run
#print axioms TensorBoundaryBounds.prefixAcceptedCountAddressWork_along_schedule
