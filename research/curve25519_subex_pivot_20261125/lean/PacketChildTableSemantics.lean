module

public import PacketAssignmentArtifact
public import PacketTableCoordinateReplay

@[expose] public section

/-!
# Packet tables composed with typed child families

This module connects a supplied packet-table coordinate adapter to the
kernel-checked table semantics and finite child-family factorization.  The
adapter is deliberately explicit: it must identify the table for each typed
group/packet pair, identify the mask for every restricted incidence
assignment, align incidence records with endpoint codes, and preserve every
selected bit.  Constructing that adapter from a recursive native history and
interpreting `oldTerm` as inherited child tensors remain separate obligations.
-/

open scoped BigOperators

namespace Curve25519PacketChildTableSemantics

open Curve25519GroupFactorization
open Curve25519PacketAssignmentArtifact
open Curve25519PacketPolynomialDataArtifact
open Curve25519PacketPolynomialSemantics
open Curve25519PacketTableCoordinateReplay
open Curve25519PacketTableNativeReplay
open Curve25519ExtensionRingModel

/-- The group/packet incidence artifact already embedded in a checked packet
polynomial bundle. -/
def incidenceAssignmentBundle
    (bundle : PacketPolynomialDataBundle) : IncidenceAssignmentBundle :=
  {
    schema := 1
    groups := bundle.values.keys.order.groups
    packets := bundle.values.keys.order.layout.owners
  }

/-- Valid packet-polynomial bundles carry valid, edge-aligned typed group and
packet assignments. -/
theorem incidenceAssignmentBundle_valid
    (bundle : PacketPolynomialDataBundle) (hvalid : bundle.Valid) :
    (incidenceAssignmentBundle bundle).Valid := by
  have horder := hvalid.2.1.2.1.2.1
  rcases horder with
    ⟨_, hgroups, hlayout, _, hedgeCount, _, _, _, _, _, _, _⟩
  exact ⟨rfl, hgroups, hlayout.2.1, hedgeCount⟩

/-- Endpoint incidences carried by the packet bundle's parent edges. -/
abbrev PacketChildIncidence (bundle : PacketPolynomialDataBundle) :=
  EndpointIncidence
    (Fin bundle.values.keys.order.groups.edgeCount)

/-- Typed group indices carried by the packet bundle. -/
abbrev PacketChildGroup (bundle : PacketPolynomialDataBundle) :=
  Fin bundle.values.keys.order.groups.radix

/-- Typed packet indices carried by the packet bundle. -/
abbrev PacketChildPacket (bundle : PacketPolynomialDataBundle) :=
  Fin bundle.values.keys.order.layout.owners.packetCount

/-- The bundle's checked endpoint-group function. -/
def childGroup
    (bundle : PacketPolynomialDataBundle) (hvalid : bundle.Valid) :
    PacketChildIncidence bundle → PacketChildGroup bundle :=
  (incidenceAssignmentBundle bundle).groupOfIncidence
    (incidenceAssignmentBundle_valid bundle hvalid)

/-- The bundle's checked edge-packet function, shared by both endpoint sides. -/
def childPacket
    (bundle : PacketPolynomialDataBundle) (hvalid : bundle.Valid) :
    PacketChildIncidence bundle → PacketChildPacket bundle :=
  (incidenceAssignmentBundle bundle).packetOfIncidence
    (incidenceAssignmentBundle_valid bundle hvalid)

/-- Exact missing coordinate bridge between a typed group/packet incidence
assignment and the imported packet-table domain.  Besides the range proofs
consumed by `TableSemantics`, it records the semantic alignments needed for a
future native-history construction of this adapter. -/
structure PacketChildTableCoordinates
    (bundle : PacketPolynomialDataBundle) (hvalid : bundle.Valid) where
  coefficientTuple : ℕ
  table : PacketChildGroup bundle → PacketChildPacket bundle → ℕ
  mask : ∀ target selectedPacket,
    ({incidence // childGroup bundle hvalid incidence = target ∧
      childPacket bundle hvalid incidence = selectedPacket} → Bool) → ℕ
  table_mem : ∀ target selectedPacket,
    table target selectedPacket ∈
      List.range bundle.values.keys.keys.tableCount
  mask_mem : ∀ target selectedPacket assignment,
    mask target selectedPacket assignment ∈ List.range
      (bundle.values.keys.keys.recordValueCount
        (table target selectedPacket))
  table_tuple : ∀ target selectedPacket,
    artifactTableTuple bundle (table target selectedPacket) = coefficientTuple
  table_group : ∀ target selectedPacket,
    artifactTableGroup bundle (table target selectedPacket) = target.val
  table_packet : ∀ target selectedPacket,
    artifactTablePacket bundle (table target selectedPacket) =
      selectedPacket.val
  recordEquiv : ∀ target selectedPacket,
    {incidence // childGroup bundle hvalid incidence = target ∧
      childPacket bundle hvalid incidence = selectedPacket} ≃
    {record : Fin bundle.values.keys.order.order.recordCount //
      bundle.values.keys.order.order.recordGroup record.val = target.val ∧
      bundle.values.keys.order.order.recordPacket record.val =
        selectedPacket.val}
  record_code : ∀ target selectedPacket incidence,
    bundle.values.keys.order.order.recordCode
        ((recordEquiv target selectedPacket incidence).val.val) =
      2 * incidence.val.1.val + if incidence.val.2 then 1 else 0
  mask_selected : ∀ target selectedPacket assignment incidence,
    artifactRecordSelected bundle (mask target selectedPacket assignment)
        ((recordEquiv target selectedPacket incidence).val.val) =
      assignment incidence

/-- Imported value selected by one typed child packet assignment. -/
noncomputable def claimedPacketEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (coordinates : PacketChildTableCoordinates bundle hvalid)
    (target : PacketChildGroup bundle)
    (selectedPacket : PacketChildPacket bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target ∧
      childPacket bundle hvalid incidence = selectedPacket} → Bool) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  artifactClaimedEntry bundle lowerCoefficient
    (coordinates.table target selectedPacket)
    (coordinates.mask target selectedPacket assignment)

/-- Formal packet-polynomial evaluator selected by one typed child packet
assignment. -/
noncomputable def expectedPacketEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (coordinates : PacketChildTableCoordinates bundle hvalid)
    (target : PacketChildGroup bundle)
    (selectedPacket : PacketChildPacket bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target ∧
      childPacket bundle hvalid incidence = selectedPacket} → Bool) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  artifactExpectedEntry bundle lowerCoefficient
    (coordinates.table target selectedPacket)
    (coordinates.mask target selectedPacket assignment)

/-- Table semantics rewrites every typed child packet lookup from its imported
value to the formal expected evaluator. -/
theorem claimedPacketEntry_eq_expected
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (hsemantics :
      Curve25519PacketPolynomialSemantics.PacketPolynomialDataBundle.TableSemantics
        bundle lowerCoefficient)
    (coordinates : PacketChildTableCoordinates bundle hvalid)
    (target : PacketChildGroup bundle)
    (selectedPacket : PacketChildPacket bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target ∧
      childPacket bundle hvalid incidence = selectedPacket} → Bool) :
    claimedPacketEntry bundle lowerCoefficient hvalid coordinates
        target selectedPacket assignment =
      expectedPacketEntry bundle lowerCoefficient hvalid coordinates
        target selectedPacket assignment := by
  exact hsemantics
    (coordinates.table target selectedPacket)
    (coordinates.table_mem target selectedPacket)
    (coordinates.mask target selectedPacket assignment)
    (coordinates.mask_mem target selectedPacket assignment)

/-- Replacing all range-checked imported packet entries by their expected
evaluators preserves one complete group-child value. -/
theorem groupChildTerm_claimed_eq_expected
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (hsemantics :
      Curve25519PacketPolynomialSemantics.PacketPolynomialDataBundle.TableSemantics
        bundle lowerCoefficient)
    (coordinates : PacketChildTableCoordinates bundle hvalid)
    (oldTerm : ∀ target : PacketChildGroup bundle,
      ({incidence // childGroup bundle hvalid incidence = target} → Bool) →
        NativeExtension bundle.data.precision bundle.data.degree
          lowerCoefficient)
    (target : PacketChildGroup bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target} →
      Bool) :
    groupChildTerm (childGroup bundle hvalid) (childPacket bundle hvalid)
        oldTerm
        (claimedPacketEntry bundle lowerCoefficient hvalid coordinates)
        target assignment =
      groupChildTerm (childGroup bundle hvalid) (childPacket bundle hvalid)
        oldTerm
        (expectedPacketEntry bundle lowerCoefficient hvalid coordinates)
        target assignment := by
  unfold groupChildTerm
  congr 1
  apply Finset.prod_congr rfl
  intro selectedPacket _
  exact claimedPacketEntry_eq_expected bundle lowerCoefficient hvalid
    hsemantics coordinates target selectedPacket
      (restrictPacketAssignment (childGroup bundle hvalid)
        (childPacket bundle hvalid) target selectedPacket assignment)

/-- Complete composition: the global sum using range-checked imported
packet-table entries factors into independent group sums evaluated by the
formal expected packet polynomial.  The coordinate adapter and retained
`oldTerm` are the only semantic inputs beyond checked bundle validity and
`TableSemantics`. -/
theorem packetChildFamilyFactorization
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (hsemantics :
      Curve25519PacketPolynomialSemantics.PacketPolynomialDataBundle.TableSemantics
        bundle lowerCoefficient)
    (coordinates : PacketChildTableCoordinates bundle hvalid)
    (oldTerm : ∀ target : PacketChildGroup bundle,
      ({incidence // childGroup bundle hvalid incidence = target} → Bool) →
        NativeExtension bundle.data.precision bundle.data.degree
          lowerCoefficient) :
    (∑ assignment : PacketChildIncidence bundle → Bool,
        ∏ target,
          groupChildTerm (childGroup bundle hvalid) (childPacket bundle hvalid)
            oldTerm
            (claimedPacketEntry bundle lowerCoefficient hvalid coordinates)
            target (fun incidence => assignment incidence.1)) =
      ∏ target, ∑ assignment,
        groupChildTerm (childGroup bundle hvalid) (childPacket bundle hvalid)
          oldTerm
          (expectedPacketEntry bundle lowerCoefficient hvalid coordinates)
          target assignment := by
  calc
    _ = ∏ target, ∑ assignment,
        groupChildTerm (childGroup bundle hvalid) (childPacket bundle hvalid)
          oldTerm
          (claimedPacketEntry bundle lowerCoefficient hvalid coordinates)
          target assignment := by
      exact complete_child_family_factorization
        (childGroup bundle hvalid) (childPacket bundle hvalid) oldTerm
        (claimedPacketEntry bundle lowerCoefficient hvalid coordinates)
    _ = _ := by
      apply Finset.prod_congr rfl
      intro target _
      apply Finset.sum_congr rfl
      intro assignment _
      exact groupChildTerm_claimed_eq_expected bundle lowerCoefficient hvalid
        hsemantics coordinates oldTerm target assignment

set_option maxRecDepth 10000 in
/-- The native-generated conditional fixture specializes the complete
composition without adding tensor or recursive-history assumptions. -/
theorem conditionalPacketBundle_childFamilyFactorization
    (coordinates : PacketChildTableCoordinates conditionalPacketBundle
      conditionalPacketBundle_valid)
    (oldTerm : ∀ target : PacketChildGroup conditionalPacketBundle,
      ({incidence // childGroup conditionalPacketBundle
        conditionalPacketBundle_valid incidence = target} → Bool) →
        NativeExtension conditionalPacketBundle.data.precision
          conditionalPacketBundle.data.degree conditionalLowerCoefficient) :
    (∑ assignment : PacketChildIncidence conditionalPacketBundle → Bool,
        ∏ target,
          groupChildTerm
            (childGroup conditionalPacketBundle conditionalPacketBundle_valid)
            (childPacket conditionalPacketBundle conditionalPacketBundle_valid)
            oldTerm
            (claimedPacketEntry conditionalPacketBundle conditionalLowerCoefficient
              conditionalPacketBundle_valid coordinates)
            target (fun incidence => assignment incidence.1)) =
      ∏ target, ∑ assignment,
        groupChildTerm
          (childGroup conditionalPacketBundle conditionalPacketBundle_valid)
          (childPacket conditionalPacketBundle conditionalPacketBundle_valid)
          oldTerm
          (expectedPacketEntry conditionalPacketBundle conditionalLowerCoefficient
            conditionalPacketBundle_valid coordinates)
          target assignment := by
  exact packetChildFamilyFactorization conditionalPacketBundle
    conditionalLowerCoefficient conditionalPacketBundle_valid
    conditionalPacketBundle_tableSemantics coordinates oldTerm

end Curve25519PacketChildTableSemantics
