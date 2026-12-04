import MachinePointScalarAdapter
import ECDLPv2.L114_Ev
import ECDLPv2.L116_Row

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

theorem point_binary_tag_evaluation (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length) (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄)
    {M : ℕ} [NeZero M] (hM : ∀ P : W.Point, M • P = 0) :
    ∃ D, ∀ zero (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
      (V : Fin 4 → W.Point) (tags : Fin 4 → ZMod M) (bits : Fin 4 → List Bool),
      PointRecordRep W zero 0 → (∀ i, PointRecordRep W (bases i) (V i)) →
      (∀ i, PrimeModularGates.decode (bits i) = (tags i).val) →
      ∃ q, (countedLinearCombination (addPointRecords shape N a4 one modulus) zero bases bits).value = some q ∧
        PointRecordRep W q (ECDLP.L114.evG V hM tags) ∧
        (countedLinearCombination (addPointRecords shape N a4 one modulus) zero bases bits).steps ≤
          (∑ i, (bits i).length)*(2*D+3)+4*(D+4)+1 := by
  obtain ⟨D,hD⟩ := addPointRecords_uniform_cost shape N a4 one modulus
  refine ⟨D,fun zero bases V tags bits hz hb hbits => ?_⟩
  have ha : ∀ p q P Q, PointRecordRep W p P → PointRecordRep W q Q →
      ∃ r, (addPointRecords shape N a4 one modulus p q).value = some r ∧
        PointRecordRep W r (P+Q) ∧ (addPointRecords shape N a4 one modulus p q).steps ≤ D := by
    intro p q P Q hp hq
    obtain ⟨r,hout,hr⟩ := addPointRecords_rep shape W hW a4 one modulus hone hmod hc ha4 hcoeff p q P Q hp hq
    exact ⟨r,hout,hr,hD p q⟩
  obtain ⟨q,hout,hr,hcost⟩ := countedLinearCombination_spec (PointRecordRep W)
    (addPointRecords shape N a4 one modulus) zero D hz ha bases V bits hb
  have heval : ECDLP.L114.evG V hM tags = ∑ i, (tags i).val • V i := by
    have h := ECDLP.L114.evHom_intCast M V (fun _ => hM _) (fun i => ((tags i).val : ℤ))
    simpa only [ECDLP.L114.evG,Int.cast_natCast,ZMod.natCast_zmod_val,natCast_zsmul] using h
  have heq : (∑ i, PrimeModularGates.decode (bits i) • V i) = ECDLP.L114.evG V hM tags := by
    simpa only [hbits] using heval.symm
  exact ⟨q,hout,heq ▸ hr,hcost⟩

theorem point_binary_planted_shift (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length) (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄) :
    ∃ D, ∀ {O : Type} {f : ℕ} zero
      (table : Fin f → Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
      (FB : Fin f → W.Point) (idx : List O → ℕ) (history : List O) (ν : ℕ) (address bits : List Bool),
      PointRecordRep W zero 0 → (∀ i, PointRecordRep W (table i) (FB i)) →
      PrimeModularGates.decode address = idx history → PrimeModularGates.decode bits = ν →
      ∃ q, (countedPlantedScalar (addPointRecords shape N a4 one modulus) zero (List.ofFn table) address bits).value = some q ∧
        PointRecordRep W q (ECDLP.L116.plantedShift FB idx (ν : ℤ) history) ∧
        (countedPlantedScalar (addPointRecords shape N a4 one modulus) zero (List.ofFn table) address bits).steps ≤
          (5*address.length+3)*(f+1)+bits.length*(2*D+3)+2 := by
  obtain ⟨D,hD⟩ := addPointRecords_uniform_cost shape N a4 one modulus
  refine ⟨D,?_⟩
  intro O f zero table FB idx history ν address bits hz ht haddress hbits
  have ha : ∀ p q P Q, PointRecordRep W p P → PointRecordRep W q Q →
      ∃ r, (addPointRecords shape N a4 one modulus p q).value = some r ∧
        PointRecordRep W r (P+Q) ∧ (addPointRecords shape N a4 one modulus p q).steps ≤ D := by
    intro p q P Q hp hq
    obtain ⟨r,hout,hr⟩ := addPointRecords_rep shape W hW a4 one modulus hone hmod hc ha4 hcoeff p q P Q hp hq
    exact ⟨r,hout,hr,hD p q⟩
  obtain ⟨q,hout,hr,hcost⟩ := countedPlantedScalar_spec (PointRecordRep W)
    (addPointRecords shape N a4 one modulus) zero D hz ha table FB address bits ht
  rw [haddress,hbits] at hr
  exact ⟨q,hout,by simpa only [ECDLP.L116.plantedShift,natCast_zsmul] using hr,hcost⟩

def runPointQuery (shape : List Unit) (N : ℕ)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (zero : Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
    (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
    (table : List (Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length))
    (tagBits : Fin 4 → List Bool) (address nuBits : List Bool) :
    Counted (Option (Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)) :=
  let tag := countedLinearCombination (addPointRecords shape N a4 one modulus) zero bases tagBits
  match tag.value with
  | none => ⟨none,tag.steps+1⟩
  | some p =>
    let planted := countedPlantedScalar (addPointRecords shape N a4 one modulus) zero table address nuBits
    match planted.value with
    | none => ⟨none,tag.steps+planted.steps+2⟩
    | some q =>
      let sum := addPointRecords shape N a4 one modulus p q
      ⟨sum.value,tag.steps+planted.steps+sum.steps+3⟩

theorem runPointQuery_spec (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a4 one modulus : PrimeModularGates.Word shape.length)
    (hone : one = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : modulus = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length) (ha4 : PrimeModularGates.wordNat a4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N a4 = W.a₄)
    {M : ℕ} [NeZero M] (hM : ∀ P : W.Point, M • P = 0) :
    ∃ DT DP DA, ∀ {O : Type} {f : ℕ} zero
      (bases : Fin 4 → Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
      (V : Fin 4 → W.Point) (tags : Fin 4 → ZMod M) (tagBits : Fin 4 → List Bool)
      (table : Fin f → Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)
      (FB : Fin f → W.Point) (idx : List O → ℕ) (history : List O) (ν : ℕ) (address nuBits : List Bool),
      PointRecordRep W zero 0 → (∀ i, PointRecordRep W (bases i) (V i)) →
      (∀ i, PrimeModularGates.decode (tagBits i) = (tags i).val) →
      (∀ i, PointRecordRep W (table i) (FB i)) →
      PrimeModularGates.decode address = idx history → PrimeModularGates.decode nuBits = ν →
      ∃ q, (runPointQuery shape N a4 one modulus zero bases (List.ofFn table) tagBits address nuBits).value = some q ∧
        PointRecordRep W q (ECDLP.L114.evG V hM tags + ECDLP.L116.plantedShift FB idx (ν : ℤ) history) ∧
        (q.1 = true ↔ ECDLP.L114.evG V hM tags + ECDLP.L116.plantedShift FB idx (ν : ℤ) history ≠ 0) ∧
        (runPointQuery shape N a4 one modulus zero bases (List.ofFn table) tagBits address nuBits).steps ≤
          (∑ i, (tagBits i).length)*(2*DT+3)+4*(DT+4)+
          (5*address.length+3)*(f+1)+nuBits.length*(2*DP+3)+DA+6 := by
  obtain ⟨DT,hT⟩ := point_binary_tag_evaluation shape W hW a4 one modulus hone hmod hc ha4 hcoeff hM
  obtain ⟨DP,hP⟩ := point_binary_planted_shift shape W hW a4 one modulus hone hmod hc ha4 hcoeff
  obtain ⟨DA,hA⟩ := addPointRecords_uniform_cost shape N a4 one modulus
  refine ⟨DT,DP,DA,?_⟩
  intro O f zero bases V tags tagBits table FB idx history ν address nuBits hz hb ht hfb haddr hnu
  obtain ⟨p,hp,hRp,hTC⟩ := hT zero bases V tags tagBits hz hb ht
  obtain ⟨q,hq,hRq,hPC⟩ := hP zero table FB idx history ν address nuBits hz hfb haddr hnu
  obtain ⟨r,hr,hRr⟩ := addPointRecords_rep shape W hW a4 one modulus hone hmod hc ha4 hcoeff p q _ _ hRp hRq
  refine ⟨r,?_,hRr,PointRecordRep_finite_iff W r _ hRr,?_⟩
  · simp only [runPointQuery,hp,hq,hr]
  · have hAC := hA p q
    simp only [runPointQuery,hp,hq]
    omega

end TensorBoundaryBounds.BooleanNetlist
