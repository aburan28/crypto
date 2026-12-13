import MachineAcceptedPointQuery
import MachineHistoryRecordLoader

/-!
# Physically loaded accepted-point queries and finite adaptive retry

One attempt loads a length-prefixed accepted-flag record from source-machine
memory and then runs the exact accepted-count point query.  A separate generic
fold stops at the first successful `Option` result and charges only attempts
that were actually inspected.

The cost is the existing source-machine command cost plus the existing counted
query cost.  It is not a concrete heap/runtime refinement.  History production,
complete relation collection, rank, recovery, and an end-to-end ECDLP bound
remain outside this contract.
-/

namespace TensorBoundaryBounds

open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
open ECDLP.L76 ECDLP.L80 Factoring.Aux.Trial
open BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

/-- Load one serialized accepted-flag record and run the accepted-index point
query on the materialized record. -/
def runLoadedAcceptedPointQuery (shape : List Unit) (N : ℕ)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (zero : Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (table : List (Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length))
    (tagBits : Fin 4 → List Bool) (nuBits : List Bool)
    (source flags x y count tmp dst k width : ℕ) (st : St) :
    BooleanNetlist.Counted
      (St × Option (Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)) :=
  let loaded := Cmd.run (nextRecord source flags k) st
  let query := runAcceptedPointQuery shape N a4 one modulus zero bases table
    tagBits nuBits flags x y count tmp dst width loaded.1
  ⟨query.value, loaded.2 + query.steps + 1⟩

/-- Per-attempt source-cost envelope: physical flag-record loading followed by
the accepted-address point query. -/
def PrefixLoadedAcceptedPointQueryWork
    (s DT DP DA m L : ℕ) : ℕ :=
  14 * (CanonicalDrawBudgetEnvelope s m L + 1) + 27 +
    PrefixAcceptedPointQueryWork s DT DP DA m L + 1

theorem prefixLoadedAcceptedPointQueryWork_along_schedule
    (s DT DP DA : ℕ) :
    AlongScheduleSubexponential
      (PrefixLoadedAcceptedPointQueryWork s DT DP DA) PrefixGrowingSchedule := by
  have hc (c : ℕ) := alongScheduleSubexponential_const c PrefixGrowingSchedule
  have hdrawPlus : AlongScheduleSubexponential
      (fun m L ↦ CanonicalDrawBudgetEnvelope s m L + 1)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (prefix_draw_budget_envelope_along_schedule s) (hc 1)
  have hloadScale : AlongScheduleSubexponential
      (fun m L ↦ 14 * (CanonicalDrawBudgetEnvelope s m L + 1))
      PrefixGrowingSchedule :=
    alongScheduleSubexponential_mul (hc 14) hdrawPlus
  have hload : AlongScheduleSubexponential
      (fun m L ↦ 14 * (CanonicalDrawBudgetEnvelope s m L + 1) + 27)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hloadScale (hc 27)
  have hquery : AlongScheduleSubexponential
      (fun m L ↦ 14 * (CanonicalDrawBudgetEnvelope s m L + 1) + 27 +
        PrefixAcceptedPointQueryWork s DT DP DA m L) PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hload
      (prefixAcceptedPointQueryWork_along_schedule s DT DP DA)
  exact PrimeHowellBitCost.alongScheduleSubexponential_add hquery (hc 1)

/-- Exact successful-return theorem from a serialized source record.  The two
source-memory hypotheses are refined by `nextRecord_output` into the
materialized accepted-history hypotheses of `prefixAcceptedPointQuery_run`. -/
theorem prefixLoadedAcceptedPointQuery_run
    (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N))
    (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2 * N ≤ 2 ^ shape.length)
    (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄)
    {M : ℕ} [NeZero M] (hM : ∀ P : W.Point, M • P = 0) :
    ∃ DT DP DA, ∀ {O : Type} {arity f : ℕ}
      (dec : O → Option (Fin arity → Fin f))
      (history : List O) (s stage L : ℕ)
      (source flags x y count tmp dst k : ℕ)
      (_hsourceFlags : source ≠ flags) (_hk : 710 < k)
      (_hxy : x ≠ y) (_hx : x < tmp) (_hy : y < tmp)
      (_hcount : count < tmp) (_h710 : 710 < tmp)
      (_hcount710 : count ≠ 710) (_hdst : dst ≠ 60)
      (_hcountK : ¬ ZK count) (_hcountB : ¬ Zb count)
      (st : St)
      (_hwidth : st.sc 710 = PrefixAcceptedCountWidth s stage L)
      (_hdraws : history.length ≤ CanonicalDrawBudgetEnvelope s stage L)
      (_hsourceLength : st.ar source (st.sc (k + 2)) = history.length)
      (_hsourceFlagsRecord : ∀ j < history.length,
        (0 < st.ar source (st.sc (k + 2) + (j + 1))) ↔
          accD dec history j)
      (zero : Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)
      (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)
      (Vbase : Fin 4 → W.Point) (tags : Fin 4 → ZMod M)
      (tagBits : Fin 4 → List Bool)
      (table : Fin f → Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)
      (FB : Fin f → W.Point) (ν : ℕ) (nuBits : List Bool),
      PointRecordRep W zero 0 →
      (∀ i, PointRecordRep W (bases i) (Vbase i)) →
      (∀ i, PrimeModularGates.decode (tagBits i) = (tags i).val) →
      (∀ i, PointRecordRep W (table i) (FB i)) →
      PrimeModularGates.decode nuBits = ν →
      (∑ i, (tagBits i).length) ≤ PrefixPointQueryTagPayload stage L →
      f ≤ PrefixPointQueryTableEnvelope stage L →
      nuBits.length ≤ PrefixPointQueryScalarWidth stage L →
      ∃ q,
        let result := runLoadedAcceptedPointQuery shape N a4 one modulus zero
          bases (List.ofFn table) tagBits nuBits source flags x y count tmp dst
          k (PrefixAcceptedCountWidth s stage L) st
        result.value.2 = some q ∧
          V (result.value.1.ar dst) (PrefixAcceptedCountWidth s stage L) =
            nColl dec history ∧
          result.value.1.sc count = nColl dec history ∧
          PointRecordRep W q
            (ECDLP.L114.evG Vbase hM tags +
              ECDLP.L116.plantedShift FB (nColl dec) (ν : ℤ) history) ∧
          (q.1 = true ↔
            ECDLP.L114.evG Vbase hM tags +
              ECDLP.L116.plantedShift FB (nColl dec) (ν : ℤ) history ≠ 0) ∧
          result.steps ≤
            PrefixLoadedAcceptedPointQueryWork s DT DP DA stage L := by
  obtain ⟨DT, DP, DA, hquery⟩ := prefixAcceptedPointQuery_run shape W hW
    a4 one modulus hone hmod hc ha4 hcoeff hM
  refine ⟨DT, DP, DA, ?_⟩
  intro O arity f dec history s stage L source flags x y count tmp dst k
    hsourceFlags hk hxy hx hy hcount h710 hcount710 hdst hcountK hcountB st
    hwidth hdraws hsourceLength hsourceFlagsRecord zero bases Vbase tags
    tagBits table FB ν nuBits hz hb htags hfb hnu htagPayload htableSize
    hnuWidth
  let loaded := Cmd.run (nextRecord source flags k) st
  have hload := nextRecord_output source flags k hsourceFlags st
  have hloadedWidth : loaded.1.sc 710 = PrefixAcceptedCountWidth s stage L := by
    rw [show loaded.1.sc 710 = st.sc 710 by
      exact hload.2.2.2.2.2 710 hk]
    exact hwidth
  have hloadedLength : loaded.1.ar flags 0 = history.length := by
    exact hload.1.trans hsourceLength
  have hloadedFlags : ∀ j < history.length,
      (0 < loaded.1.ar flags (j + 1)) ↔ accD dec history j := by
    intro j hj
    rw [hload.2.1 (j + 1) (by omega)]
    exact hsourceFlagsRecord j hj
  obtain ⟨q, hresult, haddress, hcountResult, hrep, hfinite, hqueryCost⟩ :=
    hquery dec history s stage L flags x y count tmp dst hxy hx hy hcount
      h710 hcount710 hdst hcountK hcountB loaded.1 hloadedWidth hdraws
      hloadedLength hloadedFlags zero bases Vbase tags tagBits table FB ν
      nuBits hz hb htags hfb hnu htagPayload htableSize hnuWidth
  refine ⟨q, ?_, ?_, ?_, hrep, hfinite, ?_⟩
  · simpa only [runLoadedAcceptedPointQuery, loaded] using hresult
  · simpa only [runLoadedAcceptedPointQuery, loaded] using haddress
  · simpa only [runLoadedAcceptedPointQuery, loaded] using hcountResult
  · have hloadCost := nextRecord_cost source flags k hsourceFlags st
    rw [hsourceLength] at hloadCost
    dsimp only [runLoadedAcceptedPointQuery]
    change loaded.2 +
      (runAcceptedPointQuery shape N a4 one modulus zero bases
        (List.ofFn table) tagBits nuBits flags x y count tmp dst
        (PrefixAcceptedCountWidth s stage L) loaded.1).steps + 1 ≤ _
    unfold PrefixLoadedAcceptedPointQueryWork
    rw [show loaded.2 = 14 * (history.length + 1) + 27 by
      simpa only [loaded] using hloadCost]
    nlinarith

/-- Short-circuit a finite list of counted attempts at the first success. -/
def firstSuccessful {σ α : Type} (run : σ → BooleanNetlist.Counted (Option α)) :
    List σ → BooleanNetlist.Counted (Option α)
  | [] => ⟨none, 1⟩
  | input :: inputs =>
      let attempt := run input
      match attempt.value with
      | some value => ⟨some value, attempt.steps + 1⟩
      | none =>
          let tail := firstSuccessful run inputs
          ⟨tail.value, attempt.steps + tail.steps + 1⟩

/-- Exact first-success semantics and cost after an all-failing prefix. -/
theorem firstSuccessful_prefix
    {σ α : Type} (run : σ → BooleanNetlist.Counted (Option α))
    (pre : List σ) (input : σ) (suffix : List σ) (value : α)
    (hpre : ∀ x ∈ pre, (run x).value = none)
    (hsuccess : (run input).value = some value) :
    (firstSuccessful run (pre ++ input :: suffix)).value = some value ∧
      (firstSuccessful run (pre ++ input :: suffix)).steps =
        (pre.map fun x ↦ (run x).steps).sum + pre.length +
          (run input).steps + 1 := by
  induction pre with
  | nil => simp [firstSuccessful, hsuccess]
  | cons head tail ih =>
      have hhead := hpre head (by simp)
      have htail : ∀ x ∈ tail, (run x).value = none := by
        intro x hx
        exact hpre x (by simp [hx])
      obtain ⟨hvalue, hsteps⟩ := ih htail
      simp only [List.cons_append, firstSuccessful, hhead, hvalue,
        List.map_cons, List.sum_cons, List.length_cons]
      constructor
      · trivial
      · omega

/-- If every attempt fails, the fold returns `none` with exact total cost. -/
theorem firstSuccessful_all_none
    {σ α : Type} (run : σ → BooleanNetlist.Counted (Option α))
    (inputs : List σ) (hall : ∀ x ∈ inputs, (run x).value = none) :
    (firstSuccessful run inputs).value = none ∧
      (firstSuccessful run inputs).steps =
        (inputs.map fun x ↦ (run x).steps).sum + inputs.length + 1 := by
  induction inputs with
  | nil => simp [firstSuccessful]
  | cons head tail ih =>
      have hhead := hall head (by simp)
      have htail : ∀ x ∈ tail, (run x).value = none := by
        intro x hx
        exact hall x (by simp [hx])
      obtain ⟨hvalue, hsteps⟩ := ih htail
      simp only [firstSuccessful, hhead, hvalue, List.map_cons, List.sum_cons,
        List.length_cons]
      constructor
      · trivial
      · omega

theorem firstSuccessful_steps_le
    {σ α : Type} (run : σ → BooleanNetlist.Counted (Option α))
    (inputs : List σ) (work : ℕ)
    (hwork : ∀ x ∈ inputs, (run x).steps ≤ work) :
    (firstSuccessful run inputs).steps ≤ inputs.length * (work + 1) + 1 := by
  induction inputs with
  | nil => simp [firstSuccessful]
  | cons head tail ih =>
      have hhead := hwork head (by simp)
      have htail : ∀ x ∈ tail, (run x).steps ≤ work := by
        intro x hx
        exact hwork x (by simp [hx])
      have hi := ih htail
      simp only [firstSuccessful, List.length_cons]
      rw [Nat.succ_mul]
      split <;> dsimp only <;> omega

def PrefixAcceptedPointRetryBudget (_m L : ℕ) : ℕ := L + 1

def PrefixLoadedAcceptedPointRetryWork
    (s DT DP DA m L : ℕ) : ℕ :=
  PrefixAcceptedPointRetryBudget m L *
    (PrefixLoadedAcceptedPointQueryWork s DT DP DA m L + 1) + 1

theorem prefixLoadedAcceptedPointRetryWork_along_schedule
    (s DT DP DA : ℕ) :
    AlongScheduleSubexponential
      (PrefixLoadedAcceptedPointRetryWork s DT DP DA) PrefixGrowingSchedule := by
  have hc (c : ℕ) := alongScheduleSubexponential_const c PrefixGrowingSchedule
  have hbudget : AlongScheduleSubexponential PrefixAcceptedPointRetryBudget
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (alongScheduleSubexponential_input PrefixGrowingSchedule) (hc 1)
  have hattempt : AlongScheduleSubexponential
      (fun m L ↦ PrefixLoadedAcceptedPointQueryWork s DT DP DA m L + 1)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (prefixLoadedAcceptedPointQueryWork_along_schedule s DT DP DA) (hc 1)
  have hproduct := alongScheduleSubexponential_mul hbudget hattempt
  exact PrimeHowellBitCost.alongScheduleSubexponential_add hproduct (hc 1)

theorem firstSuccessful_prefix_retry_bound
    {σ α : Type} (run : σ → BooleanNetlist.Counted (Option α))
    (inputs : List σ) (s DT DP DA m L : ℕ)
    (hlen : inputs.length ≤ PrefixAcceptedPointRetryBudget m L)
    (hwork : ∀ x ∈ inputs,
      (run x).steps ≤ PrefixLoadedAcceptedPointQueryWork s DT DP DA m L) :
    (firstSuccessful run inputs).steps ≤
      PrefixLoadedAcceptedPointRetryWork s DT DP DA m L := by
  have h := firstSuccessful_steps_le run inputs
    (PrefixLoadedAcceptedPointQueryWork s DT DP DA m L) hwork
  unfold PrefixLoadedAcceptedPointRetryWork
  exact h.trans (by nlinarith)

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.prefixLoadedAcceptedPointQueryWork_along_schedule
#print axioms TensorBoundaryBounds.prefixLoadedAcceptedPointQuery_run
#print axioms TensorBoundaryBounds.firstSuccessful_prefix
#print axioms TensorBoundaryBounds.firstSuccessful_all_none
#print axioms TensorBoundaryBounds.firstSuccessful_prefix_retry_bound
#print axioms TensorBoundaryBounds.prefixLoadedAcceptedPointRetryWork_along_schedule
