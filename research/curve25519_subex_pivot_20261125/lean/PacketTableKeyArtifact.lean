module

public import PacketTableOrderArtifact

@[expose] public section

/-!
# Native packet truth-table key and mask domain

This module imports the complete native coefficient-tuple array and one
fixed-width shape record for every tuple/group/packet table. It aligns those
records with the authenticated packet incidence order and checks the exact
`2^arity` mask domain. Packet entry ring values remain outside this artifact.
-/

namespace Curve25519PacketTableKeyArtifact

open Curve25519PacketTableOrderArtifact

/-- Flattened native tuple array and fixed-width table-key records. -/
structure PacketTableKeyArtifact where
  schema : ℕ
  modeCount : ℕ
  tupleCount : ℕ
  radix : ℕ
  packetCount : ℕ
  tableCount : ℕ
  tupleFieldCount : ℕ
  recordWidth : ℕ
  recordFieldCount : ℕ
  tuples : List ℕ
  records : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- Direct shape contract for the native table-key projection. -/
def PacketTableKeyArtifact.WellFormed
    (artifact : PacketTableKeyArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.tupleCount ∧
    0 < artifact.radix ∧
    0 < artifact.packetCount ∧
    artifact.tupleFieldCount = artifact.tupleCount * artifact.modeCount ∧
    artifact.tuples.length = artifact.tupleFieldCount ∧
    artifact.tableCount = artifact.tupleCount * artifact.radix * artifact.packetCount ∧
    artifact.recordWidth = 5 ∧
    artifact.recordFieldCount = artifact.recordWidth * artifact.tableCount ∧
    artifact.records.length = artifact.recordFieldCount

/-- Executable table-key shape checker. -/
def PacketTableKeyArtifact.wellFormed
    (artifact : PacketTableKeyArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.tupleCount) &&
    decide (0 < artifact.radix) &&
    decide (0 < artifact.packetCount) &&
    artifact.tupleFieldCount == artifact.tupleCount * artifact.modeCount &&
    artifact.tuples.length == artifact.tupleFieldCount &&
    artifact.tableCount == artifact.tupleCount * artifact.radix * artifact.packetCount &&
    artifact.recordWidth == 5 &&
    artifact.recordFieldCount == artifact.recordWidth * artifact.tableCount &&
    artifact.records.length == artifact.recordFieldCount

/-- Executable shape checking is exactly the named contract. -/
theorem PacketTableKeyArtifact.wellFormed_eq_true_iff
    (artifact : PacketTableKeyArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [PacketTableKeyArtifact.wellFormed,
    PacketTableKeyArtifact.WellFormed, and_assoc]

/-- Fixed native field order: nine header fields, the complete flattened tuple
array, then five fields per table. -/
def PacketTableKeyArtifact.projectionValues
    (artifact : PacketTableKeyArtifact) : List ℕ :=
  [artifact.schema, artifact.modeCount, artifact.tupleCount, artifact.radix,
    artifact.packetCount, artifact.tableCount, artifact.tupleFieldCount,
    artifact.recordWidth, artifact.recordFieldCount] ++
      artifact.tuples ++ artifact.records

/-- Split the flat projection after its declared tuple-field count. -/
def parsePacketTableKeyArtifactUnchecked :
    List ℕ → Option PacketTableKeyArtifact
  | schema :: modeCount :: tupleCount :: radix :: packetCount :: tableCount ::
      tupleFieldCount :: recordWidth :: recordFieldCount :: values =>
      let (tuples, records) := values.splitAt tupleFieldCount
      some {
        schema, modeCount, tupleCount, radix, packetCount, tableCount,
        tupleFieldCount, recordWidth, recordFieldCount, tuples, records
      }
  | _ => none

/-- Parse and check exact tuple and record-array shapes. -/
def parsePacketTableKeyArtifact
    (values : List ℕ) : Option PacketTableKeyArtifact := do
  let artifact ← parsePacketTableKeyArtifactUnchecked values
  if artifact.wellFormed then some artifact else none

/-- Canonical key projections round-trip through the unchecked parser. -/
theorem parsePacketTableKeyArtifactUnchecked_projectionValues
    (artifact : PacketTableKeyArtifact)
    (htuples : artifact.tuples.length = artifact.tupleFieldCount) :
    parsePacketTableKeyArtifactUnchecked artifact.projectionValues =
      some artifact := by
  simp [PacketTableKeyArtifact.projectionValues,
    parsePacketTableKeyArtifactUnchecked, htuples]

/-- Every well-formed canonical key projection survives checked parsing. -/
theorem parsePacketTableKeyArtifact_projectionValues
    (artifact : PacketTableKeyArtifact) (hvalid : artifact.WellFormed) :
    parsePacketTableKeyArtifact artifact.projectionValues = some artifact := by
  unfold parsePacketTableKeyArtifact
  rw [parsePacketTableKeyArtifactUnchecked_projectionValues artifact
    hvalid.2.2.2.2.2.1]
  simp [PacketTableKeyArtifact.wellFormed_eq_true_iff, hvalid]

/-- Every successful parse satisfies the direct tuple/record contract. -/
theorem parsePacketTableKeyArtifact_wellFormed
    {values : List ℕ} {artifact : PacketTableKeyArtifact}
    (hparse : parsePacketTableKeyArtifact values = some artifact) :
    artifact.WellFormed := by
  unfold parsePacketTableKeyArtifact at hparse
  rcases Option.bind_eq_some_iff.mp hparse with
    ⟨candidate, _, hchecked⟩
  split at hchecked
  next hvalid =>
    have hartifact : candidate = artifact := Option.some.inj hchecked
    subst candidate
    exact artifact.wellFormed_eq_true_iff.mp hvalid
  next => simp at hchecked

def PacketTableKeyArtifact.recordTuple
    (artifact : PacketTableKeyArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (5 * index) 0

def PacketTableKeyArtifact.recordGroup
    (artifact : PacketTableKeyArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (5 * index + 1) 0

def PacketTableKeyArtifact.recordPacket
    (artifact : PacketTableKeyArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (5 * index + 2) 0

def PacketTableKeyArtifact.recordArity
    (artifact : PacketTableKeyArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (5 * index + 3) 0

def PacketTableKeyArtifact.recordValueCount
    (artifact : PacketTableKeyArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (5 * index + 4) 0

/-- Complete incidence-order and table-key artifact. -/
structure PacketTableKeyBundle where
  schema : ℕ
  order : PacketTableOrderBundle
  keys : PacketTableKeyArtifact
  deriving DecidableEq, Inhabited, Repr

/-- Incidence arity selected by one group/packet key in the authenticated
native order artifact. -/
def PacketTableKeyBundle.orderArity
    (bundle : PacketTableKeyBundle) (group packet : ℕ) : ℕ :=
  ((List.range bundle.order.order.recordCount).filter (fun index =>
    bundle.order.order.recordGroup index == group &&
      bundle.order.order.recordPacket index == packet)).length

/-- Every table record follows tuple/group/packet nested-loop order and has
the exact incidence arity and Boolean-mask count. -/
def PacketTableKeyBundle.recordsMatch
    (bundle : PacketTableKeyBundle) : Bool :=
  (List.range bundle.keys.tableCount).all (fun index =>
    let tablesPerTuple := bundle.keys.radix * bundle.keys.packetCount
    let tuple := index / tablesPerTuple
    let withinTuple := index % tablesPerTuple
    let group := withinTuple / bundle.keys.packetCount
    let packet := withinTuple % bundle.keys.packetCount
    let arity := bundle.orderArity group packet
    decide (bundle.keys.recordTuple index = tuple ∧
      bundle.keys.recordGroup index = group ∧
      bundle.keys.recordPacket index = packet ∧
      bundle.keys.recordArity index = arity ∧
      bundle.keys.recordValueCount index = 2 ^ arity))

/-- Complete checked key-domain contract over the authenticated incidence
order. -/
def PacketTableKeyBundle.Valid (bundle : PacketTableKeyBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.order.Valid ∧
    bundle.keys.WellFormed ∧
    bundle.keys.radix = bundle.order.order.radix ∧
    bundle.keys.packetCount = bundle.order.order.packetCount ∧
    bundle.recordsMatch = true

/-- Executable complete key-domain checker. -/
def PacketTableKeyBundle.valid (bundle : PacketTableKeyBundle) : Bool :=
  bundle.schema == 1 &&
    bundle.order.valid &&
    bundle.keys.wellFormed &&
    bundle.keys.radix == bundle.order.order.radix &&
    bundle.keys.packetCount == bundle.order.order.packetCount &&
    bundle.recordsMatch

/-- Executable key-domain checking is exactly the named contract. -/
theorem PacketTableKeyBundle.valid_eq_true_iff
    (bundle : PacketTableKeyBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [PacketTableKeyBundle.valid, PacketTableKeyBundle.Valid,
    PacketTableOrderBundle.valid_eq_true_iff,
    PacketTableKeyArtifact.wellFormed_eq_true_iff, and_assoc]

/-- Joint native field order: schema and order-prefix length followed by the
complete order and key projections. -/
def PacketTableKeyBundle.projectionValues
    (bundle : PacketTableKeyBundle) : List ℕ :=
  [bundle.schema, bundle.order.projectionValues.length] ++
    bundle.order.projectionValues ++ bundle.keys.projectionValues

/-- Parse, check, and align the incidence-order and table-key components. -/
def parsePacketTableKeyBundle : List ℕ → Option PacketTableKeyBundle
  | schema :: orderLength :: values => do
      let (orderValues, keyValues) := values.splitAt orderLength
      let order ← parsePacketTableOrderBundle orderValues
      let keys ← parsePacketTableKeyArtifact keyValues
      let bundle : PacketTableKeyBundle := { schema, order, keys }
      if bundle.valid then some bundle else none
  | _ => none

/-- Every valid key bundle survives the complete checked importer. -/
theorem parsePacketTableKeyBundle_projectionValues
    (bundle : PacketTableKeyBundle) (hvalid : bundle.Valid) :
    parsePacketTableKeyBundle bundle.projectionValues = some bundle := by
  rcases bundle with ⟨schema, order, keys⟩
  rcases hvalid with
    ⟨hschema, horder, hkeys, hradix, hpackets, hrecords⟩
  dsimp only at hschema horder hkeys hradix hpackets hrecords ⊢
  subst schema
  have hrecord :
      ({ schema := 1, order, keys } : PacketTableKeyBundle).Valid :=
    ⟨rfl, horder, hkeys, hradix, hpackets, hrecords⟩
  have hchecked :
      ({ schema := 1, order, keys } : PacketTableKeyBundle).valid = true :=
    (PacketTableKeyBundle.valid_eq_true_iff _).mpr hrecord
  simp [parsePacketTableKeyBundle, PacketTableKeyBundle.projectionValues,
    parsePacketTableOrderBundle_projectionValues order horder,
    parsePacketTableKeyArtifact_projectionValues keys hkeys, hchecked]

/-- Every successful key-bundle parse satisfies source validity, alignment,
canonical key order, exact arities, and exact mask counts. -/
theorem parsePacketTableKeyBundle_valid
    {values : List ℕ} {bundle : PacketTableKeyBundle}
    (hparse : parsePacketTableKeyBundle values = some bundle) : bundle.Valid := by
  unfold parsePacketTableKeyBundle at hparse
  split at hparse
  next schema orderLength values =>
    rcases Option.bind_eq_some_iff.mp hparse with
      ⟨order, horder, hafterOrder⟩
    rcases Option.bind_eq_some_iff.mp hafterOrder with
      ⟨keys, hkeys, hchecked⟩
    dsimp only at hchecked
    split at hchecked
    next hvalid =>
      have hbundle : ({ schema, order, keys } : PacketTableKeyBundle) =
          bundle := Option.some.inj hchecked
      subst bundle
      exact (PacketTableKeyBundle.valid_eq_true_iff _).mp hvalid
    next => simp at hchecked
  next => simp at hparse

end Curve25519PacketTableKeyArtifact
