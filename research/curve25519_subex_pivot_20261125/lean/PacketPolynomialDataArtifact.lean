module

public import PacketTableValueArtifact

@[expose] public section

/-!
# Native packet-polynomial weight and mode data

This module imports every packet weight matrix, mode header, mode-row
extension-ring element, and mode-column scalar used by the native packet
truth-table polynomial. Fixed-width limbs preserve arbitrary precision. The
joint bundle aligns these inputs with the already authenticated table values,
packet lengths, slots, groups, and coefficient tuples. Equality between a
table value and the resulting formal polynomial is the next semantic layer.
-/

namespace Curve25519PacketPolynomialDataArtifact

open Curve25519PacketTableValueArtifact

/-- Flat fixed-width packet-polynomial input projection. -/
structure PacketPolynomialDataArtifact where
  schema : ℕ
  degree : ℕ
  precision : ℕ
  limbCount : ℕ
  packetCount : ℕ
  weightCount : ℕ
  weightCoordinateCount : ℕ
  weightLimbFieldCount : ℕ
  modeCount : ℕ
  modeRecordWidth : ℕ
  modeFieldCount : ℕ
  rowRecordCount : ℕ
  rowRecordWidth : ℕ
  rowFieldCount : ℕ
  columnRecordCount : ℕ
  columnRecordWidth : ℕ
  columnFieldCount : ℕ
  weightLimbs : List ℕ
  modeFields : List ℕ
  rowFields : List ℕ
  columnFields : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- Decode one fixed-width little-endian packet-weight coordinate. -/
def PacketPolynomialDataArtifact.weightCoordinateValue
    (artifact : PacketPolynomialDataArtifact) (coordinate : ℕ) : ℕ :=
  (List.range artifact.limbCount).foldl (fun value limb =>
    value + artifact.weightLimbs.getD
      (coordinate * artifact.limbCount + limb) 0 * 2 ^ (32 * limb)) 0

/-- Read one limb from a mode-row extension-ring coordinate. -/
def PacketPolynomialDataArtifact.rowLimb
    (artifact : PacketPolynomialDataArtifact)
    (record coordinate limb : ℕ) : ℕ :=
  artifact.rowFields.getD
    (record * artifact.rowRecordWidth + 2 +
      coordinate * artifact.limbCount + limb) 0

/-- Decode one coordinate from a mode-row extension-ring element. -/
def PacketPolynomialDataArtifact.rowCoordinateValue
    (artifact : PacketPolynomialDataArtifact)
    (record coordinate : ℕ) : ℕ :=
  (List.range artifact.limbCount).foldl (fun value limb =>
    value + artifact.rowLimb record coordinate limb * 2 ^ (32 * limb)) 0

/-- Read one limb from a mode-column scalar. -/
def PacketPolynomialDataArtifact.columnLimb
    (artifact : PacketPolynomialDataArtifact) (record limb : ℕ) : ℕ :=
  artifact.columnFields.getD
    (record * artifact.columnRecordWidth + 2 + limb) 0

/-- Decode one mode-column scalar. -/
def PacketPolynomialDataArtifact.columnScalarValue
    (artifact : PacketPolynomialDataArtifact) (record : ℕ) : ℕ :=
  (List.range artifact.limbCount).foldl (fun value limb =>
    value + artifact.columnLimb record limb * 2 ^ (32 * limb)) 0

/-- Direct array-shape, limb-width, and coordinate-canonicality contract. -/
def PacketPolynomialDataArtifact.WellFormed
    (artifact : PacketPolynomialDataArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.degree ∧
    0 < artifact.precision ∧
    0 < artifact.packetCount ∧
    artifact.limbCount = (artifact.precision + 31) / 32 ∧
    artifact.weightCoordinateCount = artifact.weightCount * artifact.degree ∧
    artifact.weightLimbFieldCount =
      artifact.weightCoordinateCount * artifact.limbCount ∧
    artifact.weightLimbs.length = artifact.weightLimbFieldCount ∧
    artifact.modeRecordWidth = 7 ∧
    artifact.modeFieldCount = artifact.modeCount * artifact.modeRecordWidth ∧
    artifact.modeFields.length = artifact.modeFieldCount ∧
    artifact.rowRecordWidth = 2 + artifact.degree * artifact.limbCount ∧
    artifact.rowFieldCount = artifact.rowRecordCount * artifact.rowRecordWidth ∧
    artifact.rowFields.length = artifact.rowFieldCount ∧
    artifact.columnRecordWidth = 2 + artifact.limbCount ∧
    artifact.columnFieldCount =
      artifact.columnRecordCount * artifact.columnRecordWidth ∧
    artifact.columnFields.length = artifact.columnFieldCount ∧
    (∀ limb ∈ artifact.weightLimbs, limb < 2 ^ 32) ∧
    (∀ coordinate ∈ List.range artifact.weightCoordinateCount,
      artifact.weightCoordinateValue coordinate < 2 ^ artifact.precision) ∧
    (∀ record ∈ List.range artifact.rowRecordCount,
      ∀ coordinate ∈ List.range artifact.degree,
        (∀ limb ∈ List.range artifact.limbCount,
          artifact.rowLimb record coordinate limb < 2 ^ 32) ∧
        artifact.rowCoordinateValue record coordinate < 2 ^ artifact.precision) ∧
    ∀ record ∈ List.range artifact.columnRecordCount,
      (∀ limb ∈ List.range artifact.limbCount,
        artifact.columnLimb record limb < 2 ^ 32) ∧
      artifact.columnScalarValue record < 2 ^ artifact.precision

/-- Executable direct artifact checker. -/
def PacketPolynomialDataArtifact.wellFormed
    (artifact : PacketPolynomialDataArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.degree) &&
    decide (0 < artifact.precision) &&
    decide (0 < artifact.packetCount) &&
    artifact.limbCount == (artifact.precision + 31) / 32 &&
    artifact.weightCoordinateCount == artifact.weightCount * artifact.degree &&
    artifact.weightLimbFieldCount ==
      artifact.weightCoordinateCount * artifact.limbCount &&
    artifact.weightLimbs.length == artifact.weightLimbFieldCount &&
    artifact.modeRecordWidth == 7 &&
    artifact.modeFieldCount == artifact.modeCount * artifact.modeRecordWidth &&
    artifact.modeFields.length == artifact.modeFieldCount &&
    artifact.rowRecordWidth == 2 + artifact.degree * artifact.limbCount &&
    artifact.rowFieldCount == artifact.rowRecordCount * artifact.rowRecordWidth &&
    artifact.rowFields.length == artifact.rowFieldCount &&
    artifact.columnRecordWidth == 2 + artifact.limbCount &&
    artifact.columnFieldCount ==
      artifact.columnRecordCount * artifact.columnRecordWidth &&
    artifact.columnFields.length == artifact.columnFieldCount &&
    artifact.weightLimbs.all (fun limb => decide (limb < 2 ^ 32)) &&
    (List.range artifact.weightCoordinateCount).all (fun coordinate =>
      decide (artifact.weightCoordinateValue coordinate < 2 ^ artifact.precision)) &&
    (List.range artifact.rowRecordCount).all (fun record =>
      (List.range artifact.degree).all (fun coordinate =>
        (List.range artifact.limbCount).all (fun limb =>
          decide (artifact.rowLimb record coordinate limb < 2 ^ 32)) &&
        decide (artifact.rowCoordinateValue record coordinate <
          2 ^ artifact.precision))) &&
    (List.range artifact.columnRecordCount).all (fun record =>
      (List.range artifact.limbCount).all (fun limb =>
        decide (artifact.columnLimb record limb < 2 ^ 32)) &&
      decide (artifact.columnScalarValue record < 2 ^ artifact.precision))

/-- Executable checking is exactly the named direct contract. -/
theorem PacketPolynomialDataArtifact.wellFormed_eq_true_iff
    (artifact : PacketPolynomialDataArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [PacketPolynomialDataArtifact.wellFormed,
    PacketPolynomialDataArtifact.WellFormed, List.all_eq_true, and_assoc]

/-- Fixed native field order: seventeen header fields followed by weights,
mode headers, mode rows, and mode columns. -/
def PacketPolynomialDataArtifact.projectionValues
    (artifact : PacketPolynomialDataArtifact) : List ℕ :=
  [artifact.schema, artifact.degree, artifact.precision, artifact.limbCount,
    artifact.packetCount, artifact.weightCount,
    artifact.weightCoordinateCount, artifact.weightLimbFieldCount,
    artifact.modeCount, artifact.modeRecordWidth, artifact.modeFieldCount,
    artifact.rowRecordCount, artifact.rowRecordWidth, artifact.rowFieldCount,
    artifact.columnRecordCount, artifact.columnRecordWidth,
    artifact.columnFieldCount] ++ artifact.weightLimbs ++
      artifact.modeFields ++ artifact.rowFields ++ artifact.columnFields

/-- Parse the four declared projection segments without semantic checks. -/
def parsePacketPolynomialDataArtifactUnchecked :
    List ℕ → Option PacketPolynomialDataArtifact
  | schema :: degree :: precision :: limbCount :: packetCount :: weightCount ::
      weightCoordinateCount :: weightLimbFieldCount :: modeCount ::
      modeRecordWidth :: modeFieldCount :: rowRecordCount :: rowRecordWidth ::
      rowFieldCount :: columnRecordCount :: columnRecordWidth ::
      columnFieldCount :: values =>
      let (weightLimbs, afterWeights) := values.splitAt weightLimbFieldCount
      let (modeFields, afterModes) := afterWeights.splitAt modeFieldCount
      let (rowFields, columnFields) := afterModes.splitAt rowFieldCount
      some {
        schema, degree, precision, limbCount, packetCount, weightCount,
        weightCoordinateCount, weightLimbFieldCount, modeCount,
        modeRecordWidth, modeFieldCount, rowRecordCount, rowRecordWidth,
        rowFieldCount, columnRecordCount, columnRecordWidth, columnFieldCount,
        weightLimbs, modeFields, rowFields, columnFields
      }
  | _ => none

/-- Parse and check exact array widths and canonical coordinates. -/
def parsePacketPolynomialDataArtifact
    (values : List ℕ) : Option PacketPolynomialDataArtifact := do
  let artifact ← parsePacketPolynomialDataArtifactUnchecked values
  if artifact.wellFormed then some artifact else none

/-- Canonical projections round-trip through the unchecked parser. -/
theorem parsePacketPolynomialDataArtifactUnchecked_projectionValues
    (artifact : PacketPolynomialDataArtifact)
    (hweights : artifact.weightLimbs.length = artifact.weightLimbFieldCount)
    (hmodes : artifact.modeFields.length = artifact.modeFieldCount)
    (hrows : artifact.rowFields.length = artifact.rowFieldCount) :
    parsePacketPolynomialDataArtifactUnchecked artifact.projectionValues =
      some artifact := by
  simp [PacketPolynomialDataArtifact.projectionValues,
    parsePacketPolynomialDataArtifactUnchecked, hweights, hmodes, hrows]

/-- Every well-formed canonical projection survives checked parsing. -/
theorem parsePacketPolynomialDataArtifact_projectionValues
    (artifact : PacketPolynomialDataArtifact) (hvalid : artifact.WellFormed) :
    parsePacketPolynomialDataArtifact artifact.projectionValues = some artifact := by
  unfold parsePacketPolynomialDataArtifact
  rw [parsePacketPolynomialDataArtifactUnchecked_projectionValues artifact
    hvalid.2.2.2.2.2.2.2.1 hvalid.2.2.2.2.2.2.2.2.2.2.1
    hvalid.2.2.2.2.2.2.2.2.2.2.2.2.2.1]
  simp [PacketPolynomialDataArtifact.wellFormed_eq_true_iff, hvalid]

/-- Every successful direct parse satisfies the named direct contract. -/
theorem parsePacketPolynomialDataArtifact_wellFormed
    {values : List ℕ} {artifact : PacketPolynomialDataArtifact}
    (hparse : parsePacketPolynomialDataArtifact values = some artifact) :
    artifact.WellFormed := by
  unfold parsePacketPolynomialDataArtifact at hparse
  rcases Option.bind_eq_some_iff.mp hparse with ⟨candidate, _, hchecked⟩
  split at hchecked
  next hvalid =>
    have hartifact : candidate = artifact := Option.some.inj hchecked
    subst candidate
    exact artifact.wellFormed_eq_true_iff.mp hvalid
  next => simp at hchecked

def PacketPolynomialDataArtifact.modeIndex
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode) 0

def PacketPolynomialDataArtifact.modePacket
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 1) 0

def PacketPolynomialDataArtifact.modeSource
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 2) 0

def PacketPolynomialDataArtifact.modeTarget
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 3) 0

def PacketPolynomialDataArtifact.modeWeight
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 4) 0

def PacketPolynomialDataArtifact.modeRowCount
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 5) 0

def PacketPolynomialDataArtifact.modeColumnCount
    (artifact : PacketPolynomialDataArtifact) (mode : ℕ) : ℕ :=
  artifact.modeFields.getD (7 * mode + 6) 0

def PacketPolynomialDataArtifact.rowMode
    (artifact : PacketPolynomialDataArtifact) (record : ℕ) : ℕ :=
  artifact.rowFields.getD (record * artifact.rowRecordWidth) 0

def PacketPolynomialDataArtifact.rowSlot
    (artifact : PacketPolynomialDataArtifact) (record : ℕ) : ℕ :=
  artifact.rowFields.getD (record * artifact.rowRecordWidth + 1) 0

def PacketPolynomialDataArtifact.columnMode
    (artifact : PacketPolynomialDataArtifact) (record : ℕ) : ℕ :=
  artifact.columnFields.getD (record * artifact.columnRecordWidth) 0

def PacketPolynomialDataArtifact.columnSlot
    (artifact : PacketPolynomialDataArtifact) (record : ℕ) : ℕ :=
  artifact.columnFields.getD (record * artifact.columnRecordWidth + 1) 0

/-- Complete table-value and packet-polynomial input artifact. -/
structure PacketPolynomialDataBundle where
  schema : ℕ
  values : PacketTableValueBundle
  data : PacketPolynomialDataArtifact
  deriving DecidableEq, Inhabited, Repr

/-- Matrix entry count forced by the imported packet lengths. -/
def PacketPolynomialDataBundle.expectedWeightCount
    (bundle : PacketPolynomialDataBundle) : ℕ :=
  (bundle.values.keys.order.layout.slots.packetLengths.map
    (fun length => length * length)).sum

/-- Mode headers preserve native indices and have bounded nontrivial fields. -/
def PacketPolynomialDataBundle.modeHeadersMatch
    (bundle : PacketPolynomialDataBundle) : Bool :=
  (List.range bundle.data.modeCount).all (fun mode =>
    decide (bundle.data.modeIndex mode = mode ∧
      bundle.data.modePacket mode < bundle.data.packetCount ∧
      bundle.data.modeSource mode < bundle.values.keys.keys.radix ∧
      bundle.data.modeTarget mode < bundle.values.keys.keys.radix ∧
      bundle.data.modeSource mode ≠ bundle.data.modeTarget mode ∧
      0 < bundle.data.modeWeight mode ∧
      bundle.data.modeWeight mode < bundle.data.precision ∧
      0 < bundle.data.modeRowCount mode ∧
      0 < bundle.data.modeColumnCount mode))

/-- A packet/slot pair names an imported parent edge. -/
def PacketPolynomialDataBundle.edgeMatches
    (bundle : PacketPolynomialDataBundle) (packet slot edge : ℕ) : Bool :=
  bundle.values.keys.order.layout.owners.owners.getD edge 0 == packet &&
    bundle.values.keys.order.layout.slots.slots.getD edge 0 == slot

/-- Every row record is unique, counted by its header, nonzero, and placed at
an occupied slot whose imported left group is the mode target. -/
def PacketPolynomialDataBundle.modeRowsMatch
    (bundle : PacketPolynomialDataBundle) : Bool :=
  (List.range bundle.data.rowRecordCount).all (fun record =>
    let mode := bundle.data.rowMode record
    let slot := bundle.data.rowSlot record
    decide (mode < bundle.data.modeCount) &&
      decide (slot < bundle.values.keys.order.layout.slots.packetLengths.getD
        (bundle.data.modePacket mode) 0) &&
      (List.range bundle.values.keys.order.order.edgeCount).any (fun edge =>
        bundle.edgeMatches (bundle.data.modePacket mode) slot edge &&
          bundle.values.keys.order.groups.leftGroups.getD edge 0 ==
            bundle.data.modeTarget mode) &&
      (List.range bundle.data.degree).any (fun coordinate =>
        decide (bundle.data.rowCoordinateValue record coordinate ≠ 0))) &&
    (List.range bundle.data.modeCount).all (fun mode =>
      decide (((List.range bundle.data.rowRecordCount).filter (fun record =>
        bundle.data.rowMode record = mode)).length =
          bundle.data.modeRowCount mode)) &&
    decide ((List.range bundle.data.rowRecordCount).map (fun record =>
      (bundle.data.rowMode record, bundle.data.rowSlot record))).Nodup

/-- Every column record is unique, counted by its header, nonzero, and placed
at an occupied slot whose imported right group is the mode source. -/
def PacketPolynomialDataBundle.modeColumnsMatch
    (bundle : PacketPolynomialDataBundle) : Bool :=
  (List.range bundle.data.columnRecordCount).all (fun record =>
    let mode := bundle.data.columnMode record
    let slot := bundle.data.columnSlot record
    decide (mode < bundle.data.modeCount) &&
      decide (slot < bundle.values.keys.order.layout.slots.packetLengths.getD
        (bundle.data.modePacket mode) 0) &&
      (List.range bundle.values.keys.order.order.edgeCount).any (fun edge =>
        bundle.edgeMatches (bundle.data.modePacket mode) slot edge &&
          bundle.values.keys.order.groups.rightGroups.getD edge 0 ==
            bundle.data.modeSource mode) &&
      decide (bundle.data.columnScalarValue record ≠ 0)) &&
    (List.range bundle.data.modeCount).all (fun mode =>
      decide (((List.range bundle.data.columnRecordCount).filter (fun record =>
        bundle.data.columnMode record = mode)).length =
          bundle.data.modeColumnCount mode)) &&
    decide ((List.range bundle.data.columnRecordCount).map (fun record =>
      (bundle.data.columnMode record, bundle.data.columnSlot record))).Nodup

/-- Complete alignment contract for table values and their polynomial inputs. -/
def PacketPolynomialDataBundle.Valid
    (bundle : PacketPolynomialDataBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.values.Valid ∧
    bundle.data.WellFormed ∧
    bundle.data.degree = bundle.values.values.degree ∧
    bundle.data.precision = bundle.values.values.precision ∧
    bundle.data.packetCount = bundle.values.keys.keys.packetCount ∧
    bundle.data.modeCount = bundle.values.keys.keys.modeCount ∧
    bundle.data.weightCount = bundle.expectedWeightCount ∧
    bundle.data.rowRecordCount =
      ((List.range bundle.data.modeCount).map bundle.data.modeRowCount).sum ∧
    bundle.data.columnRecordCount =
      ((List.range bundle.data.modeCount).map bundle.data.modeColumnCount).sum ∧
    bundle.modeHeadersMatch = true ∧
    bundle.modeRowsMatch = true ∧
    bundle.modeColumnsMatch = true

/-- Executable complete bundle checker. -/
def PacketPolynomialDataBundle.valid
    (bundle : PacketPolynomialDataBundle) : Bool :=
  bundle.schema == 1 &&
    bundle.values.valid &&
    bundle.data.wellFormed &&
    bundle.data.degree == bundle.values.values.degree &&
    bundle.data.precision == bundle.values.values.precision &&
    bundle.data.packetCount == bundle.values.keys.keys.packetCount &&
    bundle.data.modeCount == bundle.values.keys.keys.modeCount &&
    bundle.data.weightCount == bundle.expectedWeightCount &&
    bundle.data.rowRecordCount ==
      ((List.range bundle.data.modeCount).map bundle.data.modeRowCount).sum &&
    bundle.data.columnRecordCount ==
      ((List.range bundle.data.modeCount).map bundle.data.modeColumnCount).sum &&
    bundle.modeHeadersMatch && bundle.modeRowsMatch && bundle.modeColumnsMatch

/-- Executable bundle checking is exactly the named alignment contract. -/
theorem PacketPolynomialDataBundle.valid_eq_true_iff
    (bundle : PacketPolynomialDataBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [PacketPolynomialDataBundle.valid, PacketPolynomialDataBundle.Valid,
    PacketTableValueBundle.valid_eq_true_iff,
    PacketPolynomialDataArtifact.wellFormed_eq_true_iff, and_assoc]

/-- Joint native field order: schema and value-prefix length followed by the
complete table-value bundle and polynomial-data projection. -/
def PacketPolynomialDataBundle.projectionValues
    (bundle : PacketPolynomialDataBundle) : List ℕ :=
  [bundle.schema, bundle.values.projectionValues.length] ++
    bundle.values.projectionValues ++ bundle.data.projectionValues

/-- Parse, check, and align table values with all polynomial input data. -/
def parsePacketPolynomialDataBundle :
    List ℕ → Option PacketPolynomialDataBundle
  | schema :: valueLength :: values => do
      let (tableValues, polynomialValues) := values.splitAt valueLength
      let tableValues ← parsePacketTableValueBundle tableValues
      let data ← parsePacketPolynomialDataArtifact polynomialValues
      let bundle : PacketPolynomialDataBundle := {
        schema, values := tableValues, data
      }
      if bundle.valid then some bundle else none
  | _ => none

/-- Every valid joint projection survives the checked importer. -/
theorem parsePacketPolynomialDataBundle_projectionValues
    (bundle : PacketPolynomialDataBundle) (hvalid : bundle.Valid) :
    parsePacketPolynomialDataBundle bundle.projectionValues = some bundle := by
  rcases bundle with ⟨schema, values, data⟩
  rcases hvalid with
    ⟨hschema, hvalues, hdata, hdegree, hprecision, hpackets, hmodes,
      hweights, hrows, hcolumns, hheaders, hrowMatch, hcolumnMatch⟩
  dsimp only at hschema hvalues hdata hdegree hprecision hpackets hmodes hweights hrows hcolumns hheaders hrowMatch hcolumnMatch ⊢
  subst schema
  have hrecord :
      ({ schema := 1, values, data } : PacketPolynomialDataBundle).Valid :=
    ⟨rfl, hvalues, hdata, hdegree, hprecision, hpackets, hmodes,
      hweights, hrows, hcolumns, hheaders, hrowMatch, hcolumnMatch⟩
  have hchecked :
      ({ schema := 1, values, data } : PacketPolynomialDataBundle).valid = true :=
    (PacketPolynomialDataBundle.valid_eq_true_iff _).mpr hrecord
  simp [parsePacketPolynomialDataBundle,
    PacketPolynomialDataBundle.projectionValues,
    parsePacketTableValueBundle_projectionValues values hvalues,
    parsePacketPolynomialDataArtifact_projectionValues data hdata, hchecked]

/-- Every successful joint parse satisfies the complete alignment contract. -/
theorem parsePacketPolynomialDataBundle_valid
    {values : List ℕ} {bundle : PacketPolynomialDataBundle}
    (hparse : parsePacketPolynomialDataBundle values = some bundle) :
    bundle.Valid := by
  unfold parsePacketPolynomialDataBundle at hparse
  split at hparse
  next schema valueLength values =>
    rcases Option.bind_eq_some_iff.mp hparse with
      ⟨tableValues, hvalues, hafterValues⟩
    rcases Option.bind_eq_some_iff.mp hafterValues with
      ⟨data, hdata, hchecked⟩
    dsimp only at hchecked
    split at hchecked
    next hvalid =>
      have hbundle :
          ({ schema, values := tableValues, data } :
            PacketPolynomialDataBundle) = bundle := Option.some.inj hchecked
      subst bundle
      exact (PacketPolynomialDataBundle.valid_eq_true_iff _).mp hvalid
    next => simp at hchecked
  next => simp at hparse

end Curve25519PacketPolynomialDataArtifact
