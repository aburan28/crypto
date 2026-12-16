import MachineAcceptedPositiveRecovery
import MachineAcceptedPointRetry

/-!
# Physically loaded zero-query witnesses for positive recovery

Accepted `RoundSpec` rows already satisfy their algebraic relation by
`RoundSpec.row_rel`.  The checked collection layer therefore only needs a
successful false-infinity-bit record to retain each row.  This module derives
that record from the physically loaded accepted-point query by representing
all four bases and every factor-base entry by the group identity.

The source-memory record, word representations, tag/scalar encodings, payload
bounds, and counted cost remain explicit.  This is not a heap refinement or an
unconditional ECDLP complexity result.
-/

namespace TensorBoundaryBounds

open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
open ECDLP.L76 ECDLP.L80 Factoring.Aux.Trial
open BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

/-- Forget the final machine state while preserving the exact loaded-query
step count. -/
def runLoadedAcceptedPointOption (shape : List Unit) (N : ℕ)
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
      (Option (Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)) :=
  let result := runLoadedAcceptedPointQuery shape N a4 one modulus zero bases
    table tagBits nuBits source flags x y count tmp dst k width st
  ⟨result.value.2, result.steps⟩

/-- A physically loaded query whose represented bases and table entries are
all zero returns a successful false-bit record with the existing scheduled
cost bound. -/
theorem prefixLoadedAcceptedZeroPointQuery_run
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
      (tags : Fin 4 → ZMod M) (tagBits : Fin 4 → List Bool)
      (table : Fin f → Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)
      (ν : ℕ) (nuBits : List Bool),
      PointRecordRep W zero 0 →
      (∀ i, PointRecordRep W (bases i) 0) →
      (∀ i, PrimeModularGates.decode (tagBits i) = (tags i).val) →
      (∀ i, PointRecordRep W (table i) 0) →
      PrimeModularGates.decode nuBits = ν →
      (∑ i, (tagBits i).length) ≤ PrefixPointQueryTagPayload stage L →
      f ≤ PrefixPointQueryTableEnvelope stage L →
      nuBits.length ≤ PrefixPointQueryScalarWidth stage L →
      ∃ q,
        let result := runLoadedAcceptedPointOption shape N a4 one modulus zero
          bases (List.ofFn table) tagBits nuBits source flags x y count tmp dst
          k (PrefixAcceptedCountWidth s stage L) st
        result.value = some q ∧ q.1 = false ∧
          result.steps ≤
            PrefixLoadedAcceptedPointQueryWork s DT DP DA stage L := by
  obtain ⟨DT, DP, DA, hquery⟩ := prefixLoadedAcceptedPointQuery_run shape W hW
    a4 one modulus hone hmod hc ha4 hcoeff hM
  refine ⟨DT, DP, DA, ?_⟩
  intro O arity f dec history s stage L source flags x y count tmp dst k
    hsourceFlags hk hxy hx hy hcount h710 hcount710 hdst hcountK hcountB st
    hwidth hdraws hsourceLength hsourceFlagsRecord zero bases tags tagBits
    table ν nuBits hzero hbases htags htable hnu htagPayload htableSize
    hnuWidth
  obtain ⟨q, hresult, _haddress, _hcountResult, _hrep, hfinite, hcost⟩ :=
    hquery dec history s stage L source flags x y count tmp dst k
      hsourceFlags hk hxy hx hy hcount h710 hcount710 hdst hcountK hcountB st
      hwidth hdraws hsourceLength hsourceFlagsRecord zero bases
      (fun _ => 0) tags tagBits table (fun _ => 0) ν nuBits hzero hbases htags
      htable hnu htagPayload htableSize hnuWidth
  have hfalse : q.1 = false := by
    apply Bool.eq_false_of_not_eq_true
    intro htrue
    have hnonzero := hfinite.mp htrue
    apply hnonzero
    have hev : ECDLP.L114.evG (fun _ : Fin 4 => (0 : W.Point)) hM tags = 0 := by
      obtain ⟨z, rfl⟩ := ECDLP.L114.exists_lift M tags
      rw [ECDLP.L114.evG, ECDLP.L114.evHom_intCast]
      simp only [zsmul_zero, Finset.sum_const_zero]
    have hshift : ECDLP.L116.plantedShift (fun _ : Fin f => (0 : W.Point))
        (nColl dec) (ν : ℤ) history = 0 := by
      unfold ECDLP.L116.plantedShift
      split
      · change (ν : ℤ) • (0 : W.Point) = 0
        exact zsmul_zero _
      · rfl
    rw [hev, hshift, add_zero]
  exact ⟨q, by
    simpa only [runLoadedAcceptedPointOption] using hresult, hfalse, by
    simpa only [runLoadedAcceptedPointOption] using hcost⟩

/-- Concrete registers, memory, and bit payload for one loaded zero query. -/
structure LoadedZeroQueryData (shape : List Unit) where
  source : ℕ
  flags : ℕ
  x : ℕ
  y : ℕ
  count : ℕ
  tmp : ℕ
  dst : ℕ
  k : ℕ
  st : St
  tagBits : Fin 4 → List Bool
  nuBits : List Bool

/-- Register-separation obligations consumed by the physical loader/query. -/
structure LoadedZeroQueryData.RegistersValid {shape : List Unit}
    (input : LoadedZeroQueryData shape) : Prop where
  sourceFlags : input.source ≠ input.flags
  kBound : 710 < input.k
  xy : input.x ≠ input.y
  xTmp : input.x < input.tmp
  yTmp : input.y < input.tmp
  countTmp : input.count < input.tmp
  tmpBound : 710 < input.tmp
  count710 : input.count ≠ 710
  dst60 : input.dst ≠ 60
  countK : ¬ ZK input.count
  countB : ¬ Zb input.count

/-- Exact serialized accepted-history record consumed by one loaded query. -/
structure LoadedZeroQueryData.SourceValid {shape : List Unit}
    (input : LoadedZeroQueryData shape) {O : Type} {arity f : ℕ}
    (dec : O → Option (Fin arity → Fin f)) (history : List O)
    (s stage L : ℕ) : Prop where
  width : input.st.sc 710 = PrefixAcceptedCountWidth s stage L
  draws : history.length ≤ CanonicalDrawBudgetEnvelope s stage L
  sourceLength :
    input.st.ar input.source (input.st.sc (input.k + 2)) = history.length
  sourceFlagsRecord : ∀ j < history.length,
    (0 < input.st.ar input.source
      (input.st.sc (input.k + 2) + (j + 1))) ↔ accD dec history j

/-- Exact tag/scalar encodings and scheduled payload bounds for one query. -/
structure LoadedZeroQueryData.EncodingValid {shape : List Unit} {M : ℕ}
    (input : LoadedZeroQueryData shape) (tags : Fin 4 → ZMod M)
    (ν stage L : ℕ) : Prop where
  tags : ∀ j, PrimeModularGates.decode (input.tagBits j) = (tags j).val
  nu : PrimeModularGates.decode input.nuBits = ν
  tagPayload :
    (∑ j, (input.tagBits j).length) ≤ PrefixPointQueryTagPayload stage L
  nuWidth : input.nuBits.length ≤ PrefixPointQueryScalarWidth stage L

open Classical in
/-- The positive prime-order schedule plus physically loaded zero queries
constructs the executable Howell output and recovers the target scalar.  The
abstract `run`/`point` return and bit-semantics premises of
`machineRoundSpec_primeOrder_physical_recovery` are absent. -/
theorem machineRoundSpec_primeOrder_loaded_recovery
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (hsurj : Function.Surjective (ECDLP.L114.evG ![H1, H2, P, Q] hN))
    (enoughSlack : 4 ≤ s)
    (largeOrder : 8 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws)
    (d : ℤ) (hQ : Q = d • P)
    (shape : List Unit)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length p)
    (hcapacity : 2 * p ≤ 2 ^ shape.length)
    (ha4 : PrimeModularGates.wordNat a4 < p)
    (hcoeff : PrimeModularGates.wordValueMod p a4 =
      (ECDLP.L51.Wc p a b).toAffine.a₄)
    (hcurve : (ECDLP.L51.Wc p a b).toAffine.a₁ = 0 ∧
      (ECDLP.L51.Wc p a b).toAffine.a₂ = 0 ∧
      (ECDLP.L51.Wc p a b).toAffine.a₃ = 0)
    (stage L : ℕ)
    (zero : Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length)
    (table : Fin (2 * sInf {B | p ≤ B ^ (n + 1)}) →
      Bool × PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)
    (hzero : PointRecordRep (ECDLP.L51.Wc p a b).toAffine zero 0)
    (hbases : ∀ j,
      PointRecordRep (ECDLP.L51.Wc p a b).toAffine (bases j) 0)
    (htable : ∀ F,
      PointRecordRep (ECDLP.L51.Wc p a b).toAffine (table F) 0)
    (htableSize : 2 * sInf {B | p ≤ B ^ (n + 1)} ≤
      PrefixPointQueryTableEnvelope stage L)
    (input : ℕ → (Fin draws → Fin 4 → ZMod N) →
      (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}) ⊕ Fin s) →
        LoadedZeroQueryData shape)
    (hregisters : ∀ ν tags i, (input ν tags i).RegistersValid)
    (hsource : ∀ (ν : ℕ) tags i,
      let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
      let R := machineRoundSpec (N := N) (s := s) (draws := draws)
        n a b V hN nonsingular
      let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift (ν : ℤ)) [] draws tags
      (input ν tags i).SourceValid (machineAnswerDecoder
        (sInf {B | p ≤ B ^ (n + 1)}) n) history s stage L)
    (hencoding : ∀ (ν : ℕ) tags i,
      let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
      let R := machineRoundSpec (N := N) (s := s) (draws := draws)
        n a b V hN nonsingular
      let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift (ν : ℤ)) [] draws tags
      (input ν tags i).EncodingValid (tags (R.pos history i)) ν stage L) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → Fin 4 → ZMod N
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift (ν : ℤ)) [] draws tags
      R.Acc history ∧
      ¬ (N : ℤ) ∣
        (R.Ttop history - Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      ∃ z : ZMod N,
        PrimeHowell.fieldHowell
          (ECDLP.L114.combHom (AddMonoidHom.id _)
            (ECDLP.L114.kerMat N (R.Ttop history) (R.Rint history) (ν : ℤ))
            (fun r => tags (R.pos history r))) = some z ∧
        z.val • P = Q := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  have success := machineRoundSpec_primeOrder_positive_success hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj enoughSlack largeOrder c cNonnegative cAtMostOne
    coverage enoughDraws
  dsimp only at success
  obtain ⟨_hpair, _hprod, ν, hν, tags, hAcc, hdet, hGood⟩ := success
  let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
    (R.shift (ν : ℤ)) [] draws tags
  obtain ⟨DT, DP, DA, hloaded⟩ := prefixLoadedAcceptedZeroPointQuery_run
    shape (ECDLP.L51.Wc p a b).toAffine hcurve a4 one modulus hone hmod
    hcapacity ha4 hcoeff hN
  let run : (Fin (2 * B) ⊕ Fin s) →
      BooleanNetlist.Counted (Option (Bool ×
        PrimeModularGates.Word shape.length ×
        PrimeModularGates.Word shape.length)) := fun i =>
    let q := input ν tags i
    runLoadedAcceptedPointOption shape p a4 one modulus zero bases
      (List.ofFn table) q.tagBits q.nuBits q.source q.flags q.x q.y q.count
      q.tmp q.dst q.k (PrefixAcceptedCountWidth s stage L) q.st
  have hperRow : ∀ i, ∃ q, (run i).value = some q ∧ q.1 = false := by
    intro i
    let qin := input ν tags i
    have hr := hregisters ν tags i
    have hs := hsource ν tags i
    have he := hencoding ν tags i
    dsimp only at hs he
    obtain ⟨q, hrun, hfalse, _hcost⟩ := hloaded
      (machineAnswerDecoder B n) history s stage L qin.source qin.flags
      qin.x qin.y qin.count qin.tmp qin.dst qin.k hr.sourceFlags hr.kBound
      hr.xy hr.xTmp hr.yTmp hr.countTmp hr.tmpBound hr.count710 hr.dst60
      hr.countK hr.countB qin.st hs.width hs.draws hs.sourceLength
      hs.sourceFlagsRecord zero bases (tags (R.pos history i)) qin.tagBits
      table ν qin.nuBits hzero hbases he.tags htable he.nu he.tagPayload
      htableSize he.nuWidth
    exact ⟨q, by simpa only [run, qin] using hrun, hfalse⟩
  let point : (Fin (2 * B) ⊕ Fin s) → Bool ×
      PrimeModularGates.Word shape.length ×
      PrimeModularGates.Word shape.length := fun i => (hperRow i).choose
  have hrun : ∀ i, (run i).value = some (point i) := by
    intro i
    exact (hperRow i).choose_spec.1
  have hfalse : ∀ i, (point i).1 = false := by
    intro i
    exact (hperRow i).choose_spec.2
  obtain ⟨z, hz, hzQ⟩ := physicalAcceptedCollectedPrimeRecovery_of_good
    H1 H2 P Q hN
    (pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B)
    (machineHistoryOracle n a b)
    (machineAnswerDecoder B n)
    (machineDefaultLabels n)
    (machineHistoryOracle_hOrc n a b nonsingular)
    (ν : ℤ) tags history rfl hAcc
    (R.Ttop history) (R.Rint history) ⟨rfl, rfl⟩
    run point hrun
    (by
      intro i returned hreturned
      change (returned.1 = true ↔
        (roundPrimeRelationRow (R.Ttop history) (R.Rint history) (ν : ℤ)
          (fun r => tags (R.pos history r)) i).residual V hN
          (pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B) ≠ 0)
      have hreturnedEq : returned = point i := by
        rw [hrun i] at hreturned
        exact (Option.some.inj hreturned).symm
      have hresidual :
          (roundPrimeRelationRow (R.Ttop history) (R.Rint history) (ν : ℤ)
            (fun r => tags (R.pos history r)) i).residual V hN
            (pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B) = 0 := by
        rw [PrimeRelationRow.residual, sub_eq_zero]
        change (∑ F, ECDLP.L114.relMat (R.Ttop history) (R.Rint history)
          (ν : ℤ) i F • R.FB F) =
            ECDLP.L114.evG V hN (tags (R.pos history i))
        exact R.row_rel (ν : ℤ) tags hAcc i
      rw [hreturnedEq, hfalse i, hresidual]
      simp)
    hdet d hQ (hGood 0)
  exact ⟨ν, hν, tags, hAcc, hdet, z, hz, hzQ⟩

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.prefixLoadedAcceptedZeroPointQuery_run
#print axioms TensorBoundaryBounds.machineRoundSpec_primeOrder_loaded_recovery
