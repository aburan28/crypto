module

public import PacketTableNativeReplay
public import RetainedTensorNativeWitness

@[expose] public section

/-!
# Retained parent-tensor entry artifact

This module checks the finite projection emitted by the independent native
retained-entry verifier.  It imports parent endpoint topology, source creation
precisions, complete Boolean truth tables, and their coordinatewise lifts into
the current ring.  The artifact does not assert that an arbitrary unserialized
predicate callback produced those tables.
-/

namespace Curve25519RetainedTensorArtifact

open Curve25519PacketPolynomialDataArtifact
open Curve25519PacketTableNativeReplay
open Curve25519RetainedTensorNativeWitness

/-- Flat source-topology and retained-entry projection. -/
structure RetainedTensorArtifact where
  schema : ℕ
  degree : ℕ
  currentPrecision : ℕ
  limbCount : ℕ
  edgeCount : ℕ
  rowCount : ℕ
  columnCount : ℕ
  tableCount : ℕ
  valueCount : ℕ
  coordinateCount : ℕ
  sourceLimbFieldCount : ℕ
  edgeFieldCount : ℕ
  tableRecordWidth : ℕ
  tableFieldCount : ℕ
  liftedLimbFieldCount : ℕ
  totalFieldCount : ℕ
  edgeFields : List ℕ
  tableFields : List ℕ
  sourceLimbs : List ℕ
  liftedLimbs : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- One endpoint record field.  Fields are left vertex, left port, right
vertex, and right port. -/
def RetainedTensorArtifact.edgeField
    (artifact : RetainedTensorArtifact) (edge field : ℕ) : ℕ :=
  artifact.edgeFields.getD (4 * edge + field) 0

/-- One retained-table record field.  Fields are side, vertex, arity, creation
precision, value count, and global value offset. -/
def RetainedTensorArtifact.tableField
    (artifact : RetainedTensorArtifact) (table field : ℕ) : ℕ :=
  artifact.tableFields.getD
    (artifact.tableRecordWidth * table + field) 0

def RetainedTensorArtifact.tableSide
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 0

def RetainedTensorArtifact.tableVertex
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 1

def RetainedTensorArtifact.tableArity
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 2

def RetainedTensorArtifact.tableCreationPrecision
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 3

def RetainedTensorArtifact.tableValueCount
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 4

def RetainedTensorArtifact.tableValueOffset
    (artifact : RetainedTensorArtifact) (table : ℕ) : ℕ :=
  artifact.tableField table 5

/-- Decode one fixed-width little-endian coordinate from a limb array. -/
def RetainedTensorArtifact.coordinateValue
    (artifact : RetainedTensorArtifact) (limbs : List ℕ)
    (coordinate : ℕ) : ℕ :=
  (List.range artifact.limbCount).foldl (fun value limb =>
    value + limbs.getD (coordinate * artifact.limbCount + limb) 0 *
      2 ^ (32 * limb)) 0

def RetainedTensorArtifact.sourceCoordinateValue
    (artifact : RetainedTensorArtifact) (table mask coordinate : ℕ) : ℕ :=
  artifact.coordinateValue artifact.sourceLimbs
    ((artifact.tableValueOffset table + mask) * artifact.degree + coordinate)

def RetainedTensorArtifact.liftedCoordinateValue
    (artifact : RetainedTensorArtifact) (table mask coordinate : ℕ) : ℕ :=
  artifact.coordinateValue artifact.liftedLimbs
    ((artifact.tableValueOffset table + mask) * artifact.degree + coordinate)

/-- Direct finite contract for topology, table coverage, source canonicality,
and identity of every upward coordinate lift. -/
def RetainedTensorArtifact.WellFormed
    (artifact : RetainedTensorArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.degree ∧
    0 < artifact.currentPrecision ∧
    artifact.limbCount = (artifact.currentPrecision + 31) / 32 ∧
    artifact.tableCount = artifact.rowCount + artifact.columnCount ∧
    artifact.coordinateCount = artifact.valueCount * artifact.degree ∧
    artifact.sourceLimbFieldCount =
      artifact.coordinateCount * artifact.limbCount ∧
    artifact.liftedLimbFieldCount = artifact.sourceLimbFieldCount ∧
    artifact.edgeFieldCount = 4 * artifact.edgeCount ∧
    artifact.tableRecordWidth = 6 ∧
    artifact.tableFieldCount =
      artifact.tableCount * artifact.tableRecordWidth ∧
    artifact.edgeFields.length = artifact.edgeFieldCount ∧
    artifact.tableFields.length = artifact.tableFieldCount ∧
    artifact.sourceLimbs.length = artifact.sourceLimbFieldCount ∧
    artifact.liftedLimbs.length = artifact.liftedLimbFieldCount ∧
    artifact.totalFieldCount = 16 + artifact.edgeFieldCount +
      artifact.tableFieldCount + artifact.sourceLimbFieldCount +
      artifact.liftedLimbFieldCount ∧
    (∀ limb ∈ artifact.sourceLimbs, limb < 2 ^ 32) ∧
    (∀ limb ∈ artifact.liftedLimbs, limb < 2 ^ 32) ∧
    (∀ edge ∈ List.range artifact.edgeCount,
      artifact.edgeField edge 0 < artifact.rowCount ∧
      artifact.edgeField edge 2 < artifact.columnCount) ∧
    (∀ first ∈ List.range artifact.edgeCount,
      ∀ second ∈ List.range artifact.edgeCount,
      first = second ∨
        ((artifact.edgeField first 0 ≠ artifact.edgeField second 0 ∨
          artifact.edgeField first 1 ≠ artifact.edgeField second 1) ∧
        (artifact.edgeField first 2 ≠ artifact.edgeField second 2 ∨
          artifact.edgeField first 3 ≠ artifact.edgeField second 3))) ∧
    (∀ table ∈ List.range artifact.tableCount,
      artifact.tableSide table =
        (if table < artifact.rowCount then 0 else 1) ∧
      artifact.tableVertex table =
        (if table < artifact.rowCount then table
         else table - artifact.rowCount) ∧
      0 < artifact.tableCreationPrecision table ∧
      artifact.tableCreationPrecision table ≤ artifact.currentPrecision ∧
      artifact.tableValueCount table = 2 ^ artifact.tableArity table ∧
      artifact.tableValueOffset table =
        ((List.range table).map artifact.tableValueCount).sum ∧
      artifact.tableArity table =
        (List.range artifact.edgeCount).countP (fun edge =>
          if table < artifact.rowCount then
            artifact.edgeField edge 0 = artifact.tableVertex table
          else artifact.edgeField edge 2 = artifact.tableVertex table) ∧
      (∀ edge ∈ List.range artifact.edgeCount,
        (if table < artifact.rowCount then
          artifact.edgeField edge 0 ≠ artifact.tableVertex table
        else artifact.edgeField edge 2 ≠ artifact.tableVertex table) ∨
          (if table < artifact.rowCount then artifact.edgeField edge 1
           else artifact.edgeField edge 3) < artifact.tableArity table)) ∧
    artifact.valueCount =
      ((List.range artifact.tableCount).map artifact.tableValueCount).sum ∧
    ∀ table ∈ List.range artifact.tableCount,
      ∀ mask ∈ List.range (artifact.tableValueCount table),
        ∀ coordinate ∈ List.range artifact.degree,
          artifact.sourceCoordinateValue table mask coordinate <
              2 ^ artifact.tableCreationPrecision table ∧
            artifact.liftedCoordinateValue table mask coordinate <
              2 ^ artifact.currentPrecision ∧
            artifact.sourceCoordinateValue table mask coordinate =
              artifact.liftedCoordinateValue table mask coordinate

/-- Executable checker for the direct finite retained-entry contract. -/
def RetainedTensorArtifact.wellFormed
    (artifact : RetainedTensorArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.degree) &&
    decide (0 < artifact.currentPrecision) &&
    artifact.limbCount == (artifact.currentPrecision + 31) / 32 &&
    artifact.tableCount == artifact.rowCount + artifact.columnCount &&
    artifact.coordinateCount == artifact.valueCount * artifact.degree &&
    artifact.sourceLimbFieldCount ==
      artifact.coordinateCount * artifact.limbCount &&
    artifact.liftedLimbFieldCount == artifact.sourceLimbFieldCount &&
    artifact.edgeFieldCount == 4 * artifact.edgeCount &&
    artifact.tableRecordWidth == 6 &&
    artifact.tableFieldCount ==
      artifact.tableCount * artifact.tableRecordWidth &&
    artifact.edgeFields.length == artifact.edgeFieldCount &&
    artifact.tableFields.length == artifact.tableFieldCount &&
    artifact.sourceLimbs.length == artifact.sourceLimbFieldCount &&
    artifact.liftedLimbs.length == artifact.liftedLimbFieldCount &&
    artifact.totalFieldCount == 16 + artifact.edgeFieldCount +
      artifact.tableFieldCount + artifact.sourceLimbFieldCount +
      artifact.liftedLimbFieldCount &&
    artifact.sourceLimbs.all (fun limb => decide (limb < 2 ^ 32)) &&
    artifact.liftedLimbs.all (fun limb => decide (limb < 2 ^ 32)) &&
    (List.range artifact.edgeCount).all (fun edge =>
      decide (artifact.edgeField edge 0 < artifact.rowCount) &&
      decide (artifact.edgeField edge 2 < artifact.columnCount)) &&
    (List.range artifact.edgeCount).all (fun first =>
      (List.range artifact.edgeCount).all (fun second =>
        decide (first ≠ second →
          (artifact.edgeField first 0 = artifact.edgeField second 0 →
            artifact.edgeField first 1 ≠ artifact.edgeField second 1) ∧
          (artifact.edgeField first 2 = artifact.edgeField second 2 →
            artifact.edgeField first 3 ≠ artifact.edgeField second 3)))) &&
    (List.range artifact.tableCount).all (fun table =>
      artifact.tableSide table ==
        (if table < artifact.rowCount then 0 else 1) &&
      artifact.tableVertex table ==
        (if table < artifact.rowCount then table
         else table - artifact.rowCount) &&
      decide (0 < artifact.tableCreationPrecision table) &&
      decide (artifact.tableCreationPrecision table ≤
        artifact.currentPrecision) &&
      artifact.tableValueCount table == 2 ^ artifact.tableArity table &&
      artifact.tableValueOffset table ==
        ((List.range table).map artifact.tableValueCount).sum &&
      artifact.tableArity table ==
        (List.range artifact.edgeCount).countP (fun edge =>
          if table < artifact.rowCount then
            artifact.edgeField edge 0 = artifact.tableVertex table
          else artifact.edgeField edge 2 = artifact.tableVertex table) &&
      (List.range artifact.edgeCount).all (fun edge =>
        decide ((if table < artifact.rowCount then
          artifact.edgeField edge 0 = artifact.tableVertex table
        else artifact.edgeField edge 2 = artifact.tableVertex table) →
          (if table < artifact.rowCount then artifact.edgeField edge 1
           else artifact.edgeField edge 3) < artifact.tableArity table))) &&
    artifact.valueCount ==
      ((List.range artifact.tableCount).map artifact.tableValueCount).sum &&
    (List.range artifact.tableCount).all (fun table =>
      (List.range (artifact.tableValueCount table)).all (fun mask =>
        (List.range artifact.degree).all (fun coordinate =>
          decide (artifact.sourceCoordinateValue table mask coordinate <
              2 ^ artifact.tableCreationPrecision table) &&
          decide (artifact.liftedCoordinateValue table mask coordinate <
              2 ^ artifact.currentPrecision) &&
          artifact.sourceCoordinateValue table mask coordinate ==
            artifact.liftedCoordinateValue table mask coordinate)))

theorem RetainedTensorArtifact.wellFormed_eq_true_iff
    (artifact : RetainedTensorArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [RetainedTensorArtifact.wellFormed,
    RetainedTensorArtifact.WellFormed, List.all_eq_true, and_assoc]

/-- Parse and check the complete retained-entry projection. -/
def parseRetainedTensorArtifact : List ℕ → Option RetainedTensorArtifact
  | schema :: degree :: currentPrecision :: limbCount :: edgeCount ::
      rowCount :: columnCount :: tableCount :: valueCount :: coordinateCount ::
      sourceLimbFieldCount :: edgeFieldCount :: tableRecordWidth ::
      tableFieldCount :: liftedLimbFieldCount :: totalFieldCount :: fields => do
      let (edgeFields, afterEdges) := fields.splitAt edgeFieldCount
      let (tableFields, afterTables) := afterEdges.splitAt tableFieldCount
      let (sourceLimbs, liftedLimbs) := afterTables.splitAt sourceLimbFieldCount
      let artifact : RetainedTensorArtifact := {
        schema, degree, currentPrecision, limbCount, edgeCount, rowCount,
        columnCount, tableCount, valueCount, coordinateCount,
        sourceLimbFieldCount, edgeFieldCount, tableRecordWidth, tableFieldCount,
        liftedLimbFieldCount, totalFieldCount, edgeFields, tableFields,
        sourceLimbs, liftedLimbs
      }
      if artifact.wellFormed then some artifact else none
  | _ => none

/-- Joint packet-polynomial and retained-entry artifact. -/
structure RetainedTensorDataBundle where
  schema : ℕ
  packet : PacketPolynomialDataBundle
  retained : RetainedTensorArtifact
  deriving DecidableEq, Inhabited, Repr

def RetainedTensorDataBundle.Valid
    (bundle : RetainedTensorDataBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.packet.Valid ∧
    bundle.retained.WellFormed ∧
    bundle.packet.data.degree = bundle.retained.degree ∧
    bundle.packet.data.precision = bundle.retained.currentPrecision ∧
    bundle.packet.values.keys.order.groups.edgeCount = bundle.retained.edgeCount

def RetainedTensorDataBundle.valid
    (bundle : RetainedTensorDataBundle) : Bool :=
  bundle.schema == 1 && bundle.packet.valid && bundle.retained.wellFormed &&
    bundle.packet.data.degree == bundle.retained.degree &&
    bundle.packet.data.precision == bundle.retained.currentPrecision &&
    bundle.packet.values.keys.order.groups.edgeCount == bundle.retained.edgeCount

theorem RetainedTensorDataBundle.valid_eq_true_iff
    (bundle : RetainedTensorDataBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [RetainedTensorDataBundle.valid, RetainedTensorDataBundle.Valid,
    PacketPolynomialDataBundle.valid_eq_true_iff,
    RetainedTensorArtifact.wellFormed_eq_true_iff, and_assoc]

/-- Parse exact packet and retained suffix lengths before checking both. -/
def parseRetainedTensorDataBundle : List ℕ → Option RetainedTensorDataBundle
  | schema :: packetLength :: retainedLength :: values => do
      if values.length != packetLength + retainedLength then none else
      let (packetValues, retainedValues) := values.splitAt packetLength
      let packet ← parsePacketPolynomialDataBundle packetValues
      let retained ← parseRetainedTensorArtifact retainedValues
      let bundle : RetainedTensorDataBundle := { schema, packet, retained }
      if bundle.valid then some bundle else none
  | _ => none

theorem parseRetainedTensorDataBundle_valid
    {values : List ℕ} {bundle : RetainedTensorDataBundle}
    (hparse : parseRetainedTensorDataBundle values = some bundle) :
    bundle.Valid := by
  unfold parseRetainedTensorDataBundle at hparse
  split at hparse
  next schema packetLength retainedLength values =>
    split at hparse
    next => simp at hparse
    next hlength =>
      rcases Option.bind_eq_some_iff.mp hparse with
        ⟨packet, _, hafterPacket⟩
      rcases Option.bind_eq_some_iff.mp hafterPacket with
        ⟨retained, _, hchecked⟩
      dsimp only at hchecked
      split at hchecked
      next hvalid =>
        have hbundle :
            ({ schema, packet, retained } : RetainedTensorDataBundle) =
              bundle := Option.some.inj hchecked
        subst bundle
        exact (RetainedTensorDataBundle.valid_eq_true_iff _).mp hvalid
      next => simp at hchecked
  next => simp at hparse

/-- The committed joint witness contains 626 natural-number fields. -/
theorem conditionalRetainedTensorBundleWitnessNumbers_length :
    conditionalRetainedTensorBundleWitnessNumbers.length = 626 := by
  set_option maxRecDepth 10000 in
    decide

/-- Checked joint conditional-fixture import. -/
def conditionalRetainedTensorBundle : RetainedTensorDataBundle :=
  (parseRetainedTensorDataBundle
    conditionalRetainedTensorBundleWitnessNumbers).getD default

theorem conditionalRetainedTensorBundle_parsed :
    parseRetainedTensorDataBundle
        conditionalRetainedTensorBundleWitnessNumbers =
      some conditionalRetainedTensorBundle := by
  set_option maxHeartbeats 5000000 in
    set_option maxRecDepth 100000 in
      decide

theorem conditionalRetainedTensorBundle_valid :
    conditionalRetainedTensorBundle.Valid :=
  parseRetainedTensorDataBundle_valid conditionalRetainedTensorBundle_parsed

/-- The joint prefix is exactly the previously imported packet bundle. -/
theorem conditionalRetainedTensorBundle_packet :
    conditionalRetainedTensorBundle.packet = conditionalPacketBundle := by
  set_option maxHeartbeats 5000000 in
    set_option maxRecDepth 100000 in
      decide

end Curve25519RetainedTensorArtifact
