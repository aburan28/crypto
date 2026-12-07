module

public import PacketAssignmentArtifact
public import PacketTableCoordinateReplay
public import RetainedTensorArtifact

@[expose] public section

/-!
# Packet tables composed with typed child families

This module connects a supplied packet-table coordinate adapter to the
kernel-checked table semantics and finite child-family factorization.  The
adapter is deliberately explicit: it must identify the table for each typed
group/packet pair, identify the mask for every restricted incidence
assignment, align incidence records with endpoint codes, and preserve every
selected bit.  Retained old-tensor terms are derived below from typed vertex,
port, and entry data; importing those entry tables from a recursive native
history remains a separate obligation.
-/

open scoped BigOperators

namespace Curve25519PacketChildTableSemantics

open Curve25519GroupFactorization
open Curve25519PacketAssignmentArtifact
open Curve25519PacketPolynomialDataArtifact
open Curve25519PacketPolynomialSemantics
open Curve25519PacketTableCoordinateReplay
open Curve25519PacketTableNativeReplay
open Curve25519RetainedTensorArtifact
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

/-! ## Retained old-tensor boundary -/

/-- Smallest formal data needed to evaluate the retained old-tensor side of
every group child.  Vertices may be isolated.  For a non-isolated vertex its
dependent port type preserves the joint ordered assignment consumed by one
tensor entry, while `incidenceEquiv` says that every endpoint incidence in the
group is owned by exactly one retained vertex port.

The current native child-provenance certificate serializes and checks vertex
sources, port indices, and creation precisions.  The packet bundle imported in
this module does not include that topology, and the provenance certificate does
not serialize `entry`.  Consequently this structure is the exact remaining
data boundary rather than a claim that the native recursive history has already
been imported. -/
structure RetainedTensorData
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid) where
  Vertex : PacketChildGroup bundle → Type
  vertexFintype : ∀ target, Fintype (Vertex target)
  Port : ∀ target, Vertex target → Type
  incidenceEquiv : ∀ target,
    (Sigma (Port target)) ≃
      {incidence // childGroup bundle hvalid incidence = target}
  entry : ∀ target vertex,
    (Port target vertex → Bool) →
      NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient

/-- Product of the retained tensor entries on the complete joint assignment
of every vertex's ports.  This is a definition, not an assumed equality to an
opaque child term. -/
noncomputable def retainedOldTerm
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (retained : RetainedTensorData bundle lowerCoefficient hvalid)
    (target : PacketChildGroup bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target} →
      Bool) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  letI : Fintype (retained.Vertex target) := retained.vertexFintype target
  ∏ vertex, retained.entry target vertex (fun port ↦
    assignment (retained.incidenceEquiv target ⟨vertex, port⟩))

/-- The derived old term is definitionally the product of retained vertex
entries after restricting the complete group assignment to each vertex's
ports. -/
theorem retainedOldTerm_apply
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hvalid : bundle.Valid)
    (retained : RetainedTensorData bundle lowerCoefficient hvalid)
    (target : PacketChildGroup bundle)
    (assignment : {incidence // childGroup bundle hvalid incidence = target} →
      Bool) :
    retainedOldTerm bundle lowerCoefficient hvalid retained target assignment =
      letI : Fintype (retained.Vertex target) := retained.vertexFintype target
      ∏ vertex, retained.entry target vertex (fun port ↦
        assignment (retained.incidenceEquiv target ⟨vertex, port⟩)) := by
  rfl

/-! ## Imported retained entries for the conditional fixture -/

/-- Incidences in one checked child group. -/
abbrev ConditionalRetainedIncidence
    (target : PacketChildGroup conditionalPacketBundle) :=
  {incidence : PacketChildIncidence conditionalPacketBundle //
    childGroup conditionalPacketBundle conditionalPacketBundle_valid
      incidence = target}

/-- Source table selected by an endpoint, derived from the checked retained
edge fields rather than a one-incidence-per-vertex shortcut. -/
def conditionalRetainedTable
    (incidence : PacketChildIncidence conditionalPacketBundle) : ℕ :=
  if incidence.2 then
    conditionalRetainedTensorBundle.retained.rowCount +
      conditionalRetainedTensorBundle.retained.edgeField incidence.1.val 2
  else conditionalRetainedTensorBundle.retained.edgeField incidence.1.val 0

/-- The selected source table as a checked finite index.  The modulo is
definitionally inert on the committed fixture and supplies the generic bound. -/
def conditionalRetainedTableFin
    (incidence : PacketChildIncidence conditionalPacketBundle) :
    Fin 5 :=
  ⟨conditionalRetainedTable incidence % 5, Nat.mod_lt _ (by omega)⟩

/-- The committed table lookup never wraps modulo five, and a retained source
table never straddles two child groups.  In particular, both equality ports are
owned by one retained vertex in one group. -/
theorem conditionalRetainedTable_partition :
    (∀ incidence : PacketChildIncidence conditionalPacketBundle,
      conditionalRetainedTable incidence < 5) ∧
    (∀ first second : PacketChildIncidence conditionalPacketBundle,
      conditionalRetainedTableFin first = conditionalRetainedTableFin second →
        childGroup conditionalPacketBundle conditionalPacketBundle_valid first =
          childGroup conditionalPacketBundle conditionalPacketBundle_valid second) := by
  set_option maxRecDepth 100000 in
    decide

/-- Every table is present as a formal vertex.  Tables outside the selected
group have no ports and receive the neutral entry below. -/
abbrev ConditionalRetainedVertex
    (_target : PacketChildGroup conditionalPacketBundle) := Fin 5

/-- Ports are exactly the group incidences owned by one checked source table. -/
abbrev ConditionalRetainedPort
    (target : PacketChildGroup conditionalPacketBundle)
    (vertex : ConditionalRetainedVertex target) :=
  {incidence : ConditionalRetainedIncidence target //
    conditionalRetainedTableFin incidence.val = vertex}

/-- Partitioning the group incidence fiber by its checked table index gives
the dependent retained vertex/port family. -/
def conditionalRetainedIncidenceEquiv
    (target : PacketChildGroup conditionalPacketBundle) :
    (Sigma (ConditionalRetainedPort target)) ≃
      ConditionalRetainedIncidence target :=
  Equiv.sigmaFiberEquiv (fun incidence : ConditionalRetainedIncidence target =>
    conditionalRetainedTableFin incidence.val)

/-- Native source port carried by an endpoint incidence. -/
def conditionalRetainedPortIndex
    (incidence : PacketChildIncidence conditionalPacketBundle) : ℕ :=
  if incidence.2 then
    conditionalRetainedTensorBundle.retained.edgeField incidence.1.val 3
  else conditionalRetainedTensorBundle.retained.edgeField incidence.1.val 1

/-- Little-endian truth-table mask reconstructed from all ports owned by one
retained source table. -/
noncomputable def conditionalRetainedMask
    (target : PacketChildGroup conditionalPacketBundle)
    (vertex : ConditionalRetainedVertex target)
    (assignment : ConditionalRetainedPort target vertex → Bool) : ℕ :=
  ∑ port, if assignment port then
    2 ^ conditionalRetainedPortIndex port.val.val else 0

/-- Imported lifted entry for one retained conditional-fixture source tensor. -/
noncomputable def conditionalRetainedEntry
    (target : PacketChildGroup conditionalPacketBundle)
    (vertex : ConditionalRetainedVertex target)
    (assignment : ConditionalRetainedPort target vertex → Bool) :
    NativeExtension conditionalPacketBundle.data.precision
      conditionalPacketBundle.data.degree conditionalLowerCoefficient := by
  classical
  exact if Nonempty (ConditionalRetainedPort target vertex) then
      decodeSerialized conditionalPacketBundle.data.precision
        conditionalPacketBundle.data.degree conditionalLowerCoefficient
        (fun coordinate =>
          conditionalRetainedTensorBundle.retained.liftedCoordinateValue
            vertex.val (conditionalRetainedMask target vertex assignment)
            coordinate.val)
    else 1

/-- The checked joint artifact supplies four unary program tables and one
two-port equality table at native degree four and current precision five. -/
theorem conditionalRetainedTensorArtifact_context :
    conditionalRetainedTensorBundle.retained.degree = 4 ∧
      conditionalRetainedTensorBundle.retained.currentPrecision = 5 ∧
      conditionalRetainedTensorBundle.retained.edgeCount = 3 ∧
      conditionalRetainedTensorBundle.retained.tableCount = 5 ∧
      conditionalRetainedTensorBundle.retained.valueCount = 12 := by
  set_option maxHeartbeats 1000000 in
    set_option maxRecDepth 10000 in
      decide

/-- Concrete retained tensor data constructed from the independently checked
native source-topology and lifted-entry artifact. -/
noncomputable def conditionalRetainedTensorData :
    RetainedTensorData conditionalPacketBundle conditionalLowerCoefficient
      conditionalPacketBundle_valid where
  Vertex := ConditionalRetainedVertex
  vertexFintype := fun _ => inferInstance
  Port := ConditionalRetainedPort
  incidenceEquiv := conditionalRetainedIncidenceEquiv
  entry := conditionalRetainedEntry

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

/-! ## Concrete coordinates for the checked conditional fixture -/

section ConditionalCoordinates

set_option maxRecDepth 10000

/-- Native record selected by one typed endpoint incidence in the conditional
fixture.  The nonmonotone middle pair mirrors the committed group-major,
packet-major record order exactly. -/
def conditionalRecordIndex
    (incidence : PacketChildIncidence conditionalPacketBundle) :
    Fin conditionalPacketBundle.values.keys.order.order.recordCount :=
  ⟨match incidence.1.val with
    | 0 => if incidence.2 then 1 else 0
    | 1 => if incidence.2 then 3 else 4
    | _ => if incidence.2 then 5 else 2,
    by
      have hcount :
          conditionalPacketBundle.values.keys.order.order.recordCount = 6 := by
        decide
      rw [hcount]
      split <;> cases incidence.2 <;> decide⟩

/-- Endpoint incidence selected by one native record in the conditional
fixture. -/
def conditionalIncidenceIndex
    (record :
      Fin conditionalPacketBundle.values.keys.order.order.recordCount) :
    PacketChildIncidence conditionalPacketBundle :=
  ⟨⟨match record.val with
      | 0 => 0
      | 1 => 0
      | 2 => 2
      | 3 => 1
      | 4 => 1
      | _ => 2,
      by
        have hedgeCount :
            conditionalPacketBundle.values.keys.order.groups.edgeCount = 3 := by
          decide
        rw [hedgeCount]
        have hrecordCount :
            conditionalPacketBundle.values.keys.order.order.recordCount = 6 := by
          decide
        have hrecord : record.val < 6 := by
          simpa [hrecordCount] using record.isLt
        interval_cases record.val <;> decide⟩,
    match record.val with
    | 1 => true
    | 3 => true
    | 5 => true
    | _ => false⟩

/-- Exact finite equivalence between typed endpoint incidences and the six
records imported from the conditional fixture. -/
def conditionalIncidenceRecordEquiv :
    PacketChildIncidence conditionalPacketBundle ≃
      Fin conditionalPacketBundle.values.keys.order.order.recordCount where
  toFun := conditionalRecordIndex
  invFun := conditionalIncidenceIndex
  left_inv := by decide
  right_inv := by decide

/-- The concrete record map preserves the checked endpoint group. -/
theorem conditionalRecordIndex_group : ∀ incidence,
    conditionalPacketBundle.values.keys.order.order.recordGroup
        (conditionalRecordIndex incidence).val =
      (childGroup conditionalPacketBundle conditionalPacketBundle_valid
        incidence).val := by
  decide

/-- The concrete record map preserves the checked packet owner. -/
theorem conditionalRecordIndex_packet : ∀ incidence,
    conditionalPacketBundle.values.keys.order.order.recordPacket
        (conditionalRecordIndex incidence).val =
      (childPacket conditionalPacketBundle conditionalPacketBundle_valid
        incidence).val := by
  decide

/-- The concrete record map preserves the exact endpoint code. -/
theorem conditionalRecordIndex_code : ∀ incidence,
    conditionalPacketBundle.values.keys.order.order.recordCode
        (conditionalRecordIndex incidence).val =
      2 * incidence.1.val + if incidence.2 then 1 else 0 := by
  decide

/-- Restrict the global incidence-record equivalence to one typed
group/packet fiber. -/
def conditionalFiberRecordEquiv
    (target : PacketChildGroup conditionalPacketBundle)
    (selectedPacket : PacketChildPacket conditionalPacketBundle) :
    {incidence // childGroup conditionalPacketBundle
        conditionalPacketBundle_valid incidence = target ∧
      childPacket conditionalPacketBundle
        conditionalPacketBundle_valid incidence = selectedPacket} ≃
    {record : Fin conditionalPacketBundle.values.keys.order.order.recordCount //
      conditionalPacketBundle.values.keys.order.order.recordGroup record.val =
          target.val ∧
      conditionalPacketBundle.values.keys.order.order.recordPacket record.val =
          selectedPacket.val} where
  toFun incidence := ⟨conditionalIncidenceRecordEquiv incidence.val, by
    constructor
    · exact (conditionalRecordIndex_group incidence.val).trans
        (congrArg Fin.val incidence.property.1)
    · exact (conditionalRecordIndex_packet incidence.val).trans
        (congrArg Fin.val incidence.property.2)⟩
  invFun record := ⟨conditionalIncidenceRecordEquiv.symm record.val, by
    constructor
    · apply Fin.ext
      have hgroup := conditionalRecordIndex_group
        (conditionalIncidenceRecordEquiv.symm record.val)
      have hindex :
          conditionalRecordIndex
              (conditionalIncidenceRecordEquiv.symm record.val) = record.val :=
        conditionalIncidenceRecordEquiv.apply_symm_apply record.val
      rw [hindex] at hgroup
      exact hgroup.symm.trans record.property.1
    · apply Fin.ext
      have hpacket := conditionalRecordIndex_packet
        (conditionalIncidenceRecordEquiv.symm record.val)
      have hindex :
          conditionalRecordIndex
              (conditionalIncidenceRecordEquiv.symm record.val) = record.val :=
        conditionalIncidenceRecordEquiv.apply_symm_apply record.val
      rw [hindex] at hpacket
      exact hpacket.symm.trans record.property.2⟩
  left_inv incidence := by
    apply Subtype.ext
    exact conditionalIncidenceRecordEquiv.symm_apply_apply incidence.val
  right_inv record := by
    apply Subtype.ext
    exact conditionalIncidenceRecordEquiv.apply_symm_apply record.val

/-- Tuple-zero table index in the checked `tuple/group/packet` nested-loop
order. -/
def conditionalPacketTable
    (target : PacketChildGroup conditionalPacketBundle)
    (selectedPacket : PacketChildPacket conditionalPacketBundle) : ℕ :=
  2 * target.val + selectedPacket.val

/-- Boolean assignment encoded in the native record positions of its typed
group/packet fiber. -/
def conditionalPacketMask
    (target : PacketChildGroup conditionalPacketBundle)
    (selectedPacket : PacketChildPacket conditionalPacketBundle)
    (assignment : {incidence // childGroup conditionalPacketBundle
        conditionalPacketBundle_valid incidence = target ∧
      childPacket conditionalPacketBundle
        conditionalPacketBundle_valid incidence = selectedPacket} → Bool) : ℕ :=
  ∑ incidence, if assignment incidence then
    2 ^ conditionalPacketBundle.values.keys.order.order.recordPosition
      ((conditionalFiberRecordEquiv target selectedPacket incidence).val.val)
    else 0

/-- Every tuple-zero group/packet table index is in the imported table range. -/
theorem conditionalPacketTable_mem : ∀ target selectedPacket,
    conditionalPacketTable target selectedPacket ∈
      List.range conditionalPacketBundle.values.keys.keys.tableCount := by
  decide

/-- Every encoded typed assignment lies in its imported table's mask range. -/
theorem conditionalPacketMask_mem : ∀ target selectedPacket assignment,
    conditionalPacketMask target selectedPacket assignment ∈ List.range
      (conditionalPacketBundle.values.keys.keys.recordValueCount
        (conditionalPacketTable target selectedPacket)) := by
  decide

/-- Reading a concrete mask at the corresponding native record recovers the
typed Boolean assignment. -/
theorem conditionalPacketMask_selected :
    ∀ target selectedPacket assignment incidence,
      artifactRecordSelected conditionalPacketBundle
          (conditionalPacketMask target selectedPacket assignment)
          ((conditionalFiberRecordEquiv target selectedPacket incidence).val.val) =
        assignment incidence := by
  decide

/-- Fully concrete coordinate adapter for the committed conditional fixture.
Its table and mask functions are executable, while every range and alignment
field is discharged by transparent kernel computation. -/
def conditionalPacketChildTableCoordinates :
    PacketChildTableCoordinates conditionalPacketBundle
      conditionalPacketBundle_valid where
  coefficientTuple := 0
  table := conditionalPacketTable
  mask := conditionalPacketMask
  table_mem := conditionalPacketTable_mem
  mask_mem := conditionalPacketMask_mem
  table_tuple := by decide
  table_group := by decide
  table_packet := by decide
  recordEquiv := conditionalFiberRecordEquiv
  record_code := by
    intro target selectedPacket incidence
    exact conditionalRecordIndex_code incidence.val
  mask_selected := conditionalPacketMask_selected

end ConditionalCoordinates

set_option maxRecDepth 10000 in
/-- The native-generated conditional fixture specializes the complete
composition with concrete table coordinates.  Its old term is constructed
from the checked retained-entry artifact and its incidence partition; no
opaque old-term function or equality to an unserialized predicate callback is
assumed. -/
theorem conditionalPacketBundle_childFamilyFactorization :
    (∑ assignment : PacketChildIncidence conditionalPacketBundle → Bool,
        ∏ target,
          groupChildTerm
            (childGroup conditionalPacketBundle conditionalPacketBundle_valid)
            (childPacket conditionalPacketBundle conditionalPacketBundle_valid)
            (retainedOldTerm conditionalPacketBundle conditionalLowerCoefficient
              conditionalPacketBundle_valid conditionalRetainedTensorData)
            (claimedPacketEntry conditionalPacketBundle conditionalLowerCoefficient
              conditionalPacketBundle_valid
              conditionalPacketChildTableCoordinates)
            target (fun incidence => assignment incidence.1)) =
      ∏ target, ∑ assignment,
        groupChildTerm
          (childGroup conditionalPacketBundle conditionalPacketBundle_valid)
          (childPacket conditionalPacketBundle conditionalPacketBundle_valid)
          (retainedOldTerm conditionalPacketBundle conditionalLowerCoefficient
            conditionalPacketBundle_valid conditionalRetainedTensorData)
          (expectedPacketEntry conditionalPacketBundle conditionalLowerCoefficient
            conditionalPacketBundle_valid
            conditionalPacketChildTableCoordinates)
          target assignment := by
  exact packetChildFamilyFactorization conditionalPacketBundle
    conditionalLowerCoefficient conditionalPacketBundle_valid
    conditionalPacketBundle_tableSemantics
    conditionalPacketChildTableCoordinates
    (retainedOldTerm conditionalPacketBundle conditionalLowerCoefficient
      conditionalPacketBundle_valid conditionalRetainedTensorData)

end Curve25519PacketChildTableSemantics
