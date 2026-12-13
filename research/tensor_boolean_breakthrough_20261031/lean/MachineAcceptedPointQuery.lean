import MachineAcceptedCountAddress
import MachinePointQuery

/-!
# Accepted-history address to exact point query

This module composes the source-level accepted-flag counter and bit serializer
with the counted prime-field point query.  It proves that the query address is
the exact number of accepted history entries, identifies the returned curve
point and infinity flag, charges both components, and closes a concrete
prefix-scheduled source-cost envelope.

The adapter reads the materialized destination array through its numeric value
and fixed-width `bitsW` view.  Physical list loading, allocation, table
construction, adaptive retries, complete relation collection, and logarithm
recovery remain outside this contract.
-/

namespace TensorBoundaryBounds

open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
open ECDLP.L76 ECDLP.L80 Factoring.Aux.Trial
open BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

theorem primeModularDecode_eq_valL (bits : List Bool) :
    PrimeModularGates.decode bits = valL bits := by
  induction bits with
  | nil => rfl
  | cons b bits ih =>
      simp only [PrimeModularGates.decode, valL_cons, ih]

/-- Run the source accepted-flag counter and serializer, then feed the
materialized fixed-width address to the counted point query. -/
def runAcceptedPointQuery (shape : List Unit) (N : ℕ)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (zero : Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (table : List (Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length))
    (tagBits : Fin 4 → List Bool) (nuBits : List Bool)
    (flags x y count tmp dst width : ℕ) (st : St) :
    BooleanNetlist.Counted
      (St × Option (Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)) :=
  let addressRun := Cmd.run
    (acceptedCountAddressCmd flags x y count tmp dst) st
  let address := bitsW width (V (addressRun.1.ar dst) width)
  let query := BooleanNetlist.runPointQuery shape N a4 one modulus zero bases
    table tagBits address nuBits
  ⟨(addressRun.1, query.value), addressRun.2 + query.steps + 1⟩

def PrefixPointQueryTagPayload (_m L : ℕ) : ℕ := 4 * L

def PrefixPointQueryTableEnvelope (m L : ℕ) : ℕ :=
  2 * 2 ^ (L / (m + 1) + 1)

def PrefixPointQueryScalarWidth (_m L : ℕ) : ℕ := L

def PrefixAcceptedPointQueryWork
    (s DT DP DA m L : ℕ) : ℕ :=
  PrefixAcceptedCountAddressWork s m L +
    PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4) +
    (5 * PrefixAcceptedCountWidth s m L + 3) *
      (PrefixPointQueryTableEnvelope m L + 1) +
    PrefixPointQueryScalarWidth m L * (2 * DP + 3) + DA + 6 + 1

theorem prefixPointQueryTagPayload_along_schedule :
    AlongScheduleSubexponential PrefixPointQueryTagPayload
      PrefixGrowingSchedule := by
  exact alongScheduleSubexponential_mul
    (alongScheduleSubexponential_const 4 PrefixGrowingSchedule)
    (alongScheduleSubexponential_input PrefixGrowingSchedule)

theorem prefixPointQueryTableEnvelope_along_schedule :
    AlongScheduleSubexponential PrefixPointQueryTableEnvelope
      PrefixGrowingSchedule := by
  exact alongScheduleSubexponential_mul
    (alongScheduleSubexponential_const 2 PrefixGrowingSchedule)
    (covering_root_envelope_along_unbounded_schedule PrefixGrowingSchedule
      prefixGrowingSchedule_eventually_unbounded)

theorem prefixPointQueryScalarWidth_along_schedule :
    AlongScheduleSubexponential PrefixPointQueryScalarWidth
      PrefixGrowingSchedule :=
  alongScheduleSubexponential_input PrefixGrowingSchedule

theorem prefixAcceptedPointQueryWork_along_schedule (s DT DP DA : ℕ) :
    AlongScheduleSubexponential
      (PrefixAcceptedPointQueryWork s DT DP DA) PrefixGrowingSchedule := by
  have hc (c : ℕ) := alongScheduleSubexponential_const c PrefixGrowingSchedule
  have htagScale : AlongScheduleSubexponential
      (fun m L ↦ PrefixPointQueryTagPayload m L * (2 * DT + 3))
      PrefixGrowingSchedule :=
    alongScheduleSubexponential_mul prefixPointQueryTagPayload_along_schedule
      (hc (2 * DT + 3))
  have htagAdd : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3))
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (prefixAcceptedCountAddressWork_along_schedule s) htagScale
  have htag : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4))
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add htagAdd (hc (4 * (DT + 4)))
  have haddrInner : AlongScheduleSubexponential
      (fun m L ↦ 5 * PrefixAcceptedCountWidth s m L + 3)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      (alongScheduleSubexponential_mul (hc 5)
        (prefixAcceptedCountWidth_along_schedule s)) (hc 3)
  have htableInner : AlongScheduleSubexponential
      (fun m L ↦ PrefixPointQueryTableEnvelope m L + 1)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add
      prefixPointQueryTableEnvelope_along_schedule (hc 1)
  have hlookup : AlongScheduleSubexponential
      (fun m L ↦ (5 * PrefixAcceptedCountWidth s m L + 3) *
        (PrefixPointQueryTableEnvelope m L + 1)) PrefixGrowingSchedule :=
    alongScheduleSubexponential_mul haddrInner htableInner
  have hthroughLookup : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4) +
        (5 * PrefixAcceptedCountWidth s m L + 3) *
          (PrefixPointQueryTableEnvelope m L + 1)) PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add htag hlookup
  have hscalar : AlongScheduleSubexponential
      (fun m L ↦ PrefixPointQueryScalarWidth m L * (2 * DP + 3))
      PrefixGrowingSchedule :=
    alongScheduleSubexponential_mul prefixPointQueryScalarWidth_along_schedule
      (hc (2 * DP + 3))
  have hthroughScalar : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4) +
        (5 * PrefixAcceptedCountWidth s m L + 3) *
          (PrefixPointQueryTableEnvelope m L + 1) +
        PrefixPointQueryScalarWidth m L * (2 * DP + 3)) PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hthroughLookup hscalar
  have hDA : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4) +
        (5 * PrefixAcceptedCountWidth s m L + 3) *
          (PrefixPointQueryTableEnvelope m L + 1) +
        PrefixPointQueryScalarWidth m L * (2 * DP + 3) + DA)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hthroughScalar (hc DA)
  have h6 : AlongScheduleSubexponential
      (fun m L ↦ PrefixAcceptedCountAddressWork s m L +
        PrefixPointQueryTagPayload m L * (2 * DT + 3) + 4 * (DT + 4) +
        (5 * PrefixAcceptedCountWidth s m L + 3) *
          (PrefixPointQueryTableEnvelope m L + 1) +
        PrefixPointQueryScalarWidth m L * (2 * DP + 3) + DA + 6)
      PrefixGrowingSchedule :=
    PrimeHowellBitCost.alongScheduleSubexponential_add hDA (hc 6)
  exact PrimeHowellBitCost.alongScheduleSubexponential_add h6 (hc 1)

/-- Exact accepted-index point query on the growing-prefix envelopes.  The
three payload hypotheses expose, rather than hide, the input representation
bounds used by the counted query. -/
theorem prefixAcceptedPointQuery_run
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
      (flags x y count tmp dst : ℕ)
      (_hxy : x ≠ y) (_hx : x < tmp) (_hy : y < tmp)
      (_hcount : count < tmp) (_h710 : 710 < tmp)
      (_hcount710 : count ≠ 710) (_hdst : dst ≠ 60)
      (_hcountK : ¬ ZK count) (_hcountB : ¬ Zb count)
      (st : St)
      (_hwidth : st.sc 710 = PrefixAcceptedCountWidth s stage L)
      (_hdraws : history.length ≤ CanonicalDrawBudgetEnvelope s stage L)
      (_hlen : st.ar flags 0 = history.length)
      (_hm : ∀ j < history.length,
        (0 < st.ar flags (j + 1)) ↔ accD dec history j)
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
        let result := runAcceptedPointQuery shape N a4 one modulus zero bases
          (List.ofFn table) tagBits nuBits flags x y count tmp dst
          (PrefixAcceptedCountWidth s stage L) st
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
          result.steps ≤ PrefixAcceptedPointQueryWork s DT DP DA stage L := by
  obtain ⟨DT, DP, DA, hquery⟩ := BooleanNetlist.runPointQuery_spec shape W hW
    a4 one modulus hone hmod hc ha4 hcoeff hM
  refine ⟨DT, DP, DA, ?_⟩
  intro O arity f dec history s stage L flags x y count tmp dst hxy hx hy
    hcount h710 hcount710 hdst hcountK hcountB st hwidth hdraws hlen hm
    zero bases Vbase tags tagBits table FB ν nuBits hz hb htags hfb hnu
    htagPayload htableSize hnuWidth
  let addressRun := Cmd.run
    (acceptedCountAddressCmd flags x y count tmp dst) st
  let width := PrefixAcceptedCountWidth s stage L
  let address := bitsW width (V (addressRun.1.ar dst) width)
  have haddressRun := prefixAcceptedCountAddressCmd_run dec history s stage L
    flags x y count tmp dst hxy hx hy hcount h710 hcount710 hdst hcountK
    hcountB st hwidth hdraws hlen hm
  dsimp only at haddressRun
  have haddressDecode : PrimeModularGates.decode address = nColl dec history := by
    rw [primeModularDecode_eq_valL]
    exact haddressRun.2.1
  obtain ⟨q, hq, hrep, hfinite, hqueryCost⟩ := hquery zero bases Vbase tags
    tagBits table FB (nColl dec) history ν address nuBits hz hb htags hfb
    haddressDecode hnu
  refine ⟨q, ?_, ?_, ?_, hrep, hfinite, ?_⟩
  · simpa only [runAcceptedPointQuery, addressRun, width, address] using hq
  · simpa only [runAcceptedPointQuery, addressRun, width, address] using
      haddressRun.1
  · simpa only [runAcceptedPointQuery, addressRun, width, address] using
      haddressRun.2.2.1
  · have htagCost := Nat.mul_le_mul_right (2 * DT + 3) htagPayload
    have htableCost := Nat.mul_le_mul_left
      (5 * PrefixAcceptedCountWidth s stage L + 3)
      (Nat.add_le_add_right htableSize 1)
    have hnuCost := Nat.mul_le_mul_right (2 * DP + 3) hnuWidth
    have hqueryCost' :
        (BooleanNetlist.runPointQuery shape N a4 one modulus zero bases
          (List.ofFn table) tagBits address nuBits).steps ≤
          PrefixPointQueryTagPayload stage L * (2 * DT + 3) +
            4 * (DT + 4) +
            (5 * PrefixAcceptedCountWidth s stage L + 3) *
              (PrefixPointQueryTableEnvelope stage L + 1) +
            PrefixPointQueryScalarWidth stage L * (2 * DP + 3) + DA + 6 := by
      rw [show address.length = PrefixAcceptedCountWidth s stage L by
        simp only [address, width, length_bitsW]] at hqueryCost
      exact hqueryCost.trans (by omega)
    dsimp only [runAcceptedPointQuery]
    change addressRun.2 +
        (BooleanNetlist.runPointQuery shape N a4 one modulus zero bases
          (List.ofFn table) tagBits address nuBits).steps + 1 ≤ _
    have haddressCost : addressRun.2 ≤ PrefixAcceptedCountAddressWork s stage L := by
      simpa only [addressRun] using haddressRun.2.2.2
    unfold PrefixAcceptedPointQueryWork
    omega

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.primeModularDecode_eq_valL
#print axioms TensorBoundaryBounds.prefixAcceptedPointQueryWork_along_schedule
#print axioms TensorBoundaryBounds.prefixAcceptedPointQuery_run
