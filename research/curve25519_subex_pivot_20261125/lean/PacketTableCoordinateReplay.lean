module

public import PacketTableNativeReplay

@[expose] public section

/-!
# Coordinate-level replay of imported packet tables

This module mirrors the finite control flow of the native `expected_entry`
routine over the raw records of a checked packet-polynomial bundle.  All ring
operations use the natural-coordinate arithmetic whose decoder refinements are
proved in `PacketTableNativeReplay`.
-/

namespace Curve25519PacketTableCoordinateReplay

open Curve25519ExtensionRingModel
open Curve25519PacketPolynomialDataArtifact
open Curve25519PacketPolynomialSemantics
open Curve25519PacketTableNativeReplay
open Curve25519PacketTableOrderArtifact

abbrev NaturalCoordinates (degree : ℕ) := Fin degree → ℕ

/-- Add a finite list of coordinate vectors. -/
def naturalSumCoordinates (precision degree : ℕ)
    (terms : List (NaturalCoordinates degree)) : NaturalCoordinates degree :=
  terms.foldl (naturalAddCoordinates precision degree)
    (naturalZeroCoordinates degree)

/-- Multiply a finite list of coordinate vectors. -/
def naturalProductCoordinateList
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (terms : List (NaturalCoordinates degree)) : NaturalCoordinates degree :=
  terms.foldl (naturalMulCoordinates precision degree lowerCoefficient)
    (naturalOneCoordinates degree)

/-- Coefficient-ring scalar in power-basis coordinates. -/
def naturalScalarCoordinates (precision degree scalar : ℕ) :
    NaturalCoordinates degree := fun coordinate =>
  if coordinate.val = 0 then scalar % (2 ^ precision) else 0

/-- Ordered raw row records in one table group/packet fiber. -/
def naturalArtifactRowRecords
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : List ℕ :=
  (List.range bundle.values.keys.order.order.recordCount).filter fun record =>
    bundle.values.keys.order.order.recordGroup record =
        artifactTableGroup bundle table ∧
      bundle.values.keys.order.order.recordPacket record =
        artifactTablePacket bundle table ∧
      incidenceSide (bundle.values.keys.order.order.recordCode record) = 0

/-- Ordered raw column records in one table group/packet fiber. -/
def naturalArtifactColumnRecords
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : List ℕ :=
  (List.range bundle.values.keys.order.order.recordCount).filter fun record =>
    bundle.values.keys.order.order.recordGroup record =
        artifactTableGroup bundle table ∧
      bundle.values.keys.order.order.recordPacket record =
        artifactTablePacket bundle table ∧
      incidenceSide (bundle.values.keys.order.order.recordCode record) = 1

/-- Ordered incoming global mode indices for one table. -/
def naturalArtifactIncomingModes
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : List ℕ :=
  (List.range bundle.data.modeCount).filter fun mode =>
    bundle.data.modePacket mode = artifactTablePacket bundle table ∧
      bundle.data.modeTarget mode = artifactTableGroup bundle table

/-- Ordered outgoing global mode indices for one table. -/
def naturalArtifactOutgoingModes
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : List ℕ :=
  (List.range bundle.data.modeCount).filter fun mode =>
    bundle.data.modePacket mode = artifactTablePacket bundle table ∧
      bundle.data.modeSource mode = artifactTableGroup bundle table

/-- One imported packet weight as canonical natural coordinates. -/
def naturalArtifactWeight
    (bundle : PacketPolynomialDataBundle) (packet row column : ℕ) :
    NaturalCoordinates bundle.data.degree := fun coordinate =>
  bundle.data.weightCoordinateValue
    (artifactWeightIndex bundle packet row column * bundle.data.degree +
      coordinate.val)

/-- Sparse natural-coordinate lookup of a mode-row element. -/
def naturalArtifactModeRow
    (bundle : PacketPolynomialDataBundle) (mode slot : ℕ) :
    NaturalCoordinates bundle.data.degree :=
  naturalSumCoordinates bundle.data.precision bundle.data.degree
    ((List.range bundle.data.rowRecordCount).map fun record =>
      if bundle.data.rowMode record = mode ∧
          bundle.data.rowSlot record = slot then
        fun coordinate => bundle.data.rowCoordinateValue record coordinate.val
      else naturalZeroCoordinates bundle.data.degree)

/-- Sparse natural-coordinate lookup of an embedded mode-column scalar. -/
def naturalArtifactModeColumn
    (bundle : PacketPolynomialDataBundle) (mode slot : ℕ) :
    NaturalCoordinates bundle.data.degree :=
  naturalScalarCoordinates bundle.data.precision bundle.data.degree
    (artifactModeColumnScalar bundle mode slot)

/-- Coordinate form of one affine local row term. -/
def naturalArtifactLocalTerm
    (bundle : PacketPolynomialDataBundle)
    (_lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask rowRecord : ℕ) : NaturalCoordinates bundle.data.degree :=
  let localSum := naturalSumCoordinates bundle.data.precision bundle.data.degree
    ((naturalArtifactColumnRecords bundle table).map fun columnRecord =>
      if artifactRecordSelected bundle mask columnRecord = true then
        naturalArtifactWeight bundle (artifactTablePacket bundle table)
          (artifactRecordSlot bundle rowRecord)
          (artifactRecordSlot bundle columnRecord)
      else naturalZeroCoordinates bundle.data.degree)
  if artifactRecordSelected bundle mask rowRecord = true then localSum
  else naturalSubCoordinates bundle.data.precision bundle.data.degree
    (naturalOneCoordinates bundle.data.degree) localSum

/-- Coordinate form of one signed incoming mode-row coefficient. -/
def naturalArtifactIncomingCoefficient
    (bundle : PacketPolynomialDataBundle)
    (_lowerCoefficient : Fin bundle.data.degree → Bool)
    (mask rowRecord mode : ℕ) : NaturalCoordinates bundle.data.degree :=
  let coefficient := naturalArtifactModeRow bundle mode
    (artifactRecordSlot bundle rowRecord)
  if artifactRecordSelected bundle mask rowRecord = true then coefficient
  else naturalSubCoordinates bundle.data.precision bundle.data.degree
    (naturalZeroCoordinates bundle.data.degree) coefficient

/-- Coordinate form of one selected outgoing column form. -/
def naturalArtifactOutgoingForm
    (bundle : PacketPolynomialDataBundle) (table mask mode : ℕ) :
    NaturalCoordinates bundle.data.degree :=
  naturalSumCoordinates bundle.data.precision bundle.data.degree
    ((naturalArtifactColumnRecords bundle table).map fun columnRecord =>
      if artifactRecordSelected bundle mask columnRecord = true then
        naturalArtifactModeColumn bundle mode
          (artifactRecordSlot bundle columnRecord)
      else naturalZeroCoordinates bundle.data.degree)

/-- Mixed-radix choice digit for one row position. Choice zero selects the
local term and positive choices select incoming modes in native order. -/
def naturalArtifactChoiceDigit (radix choices position : ℕ) : ℕ :=
  choices / radix ^ position % radix

/-- Multiplicity of one incoming-mode position in a mixed-radix choice. -/
def naturalArtifactModeChoiceCount
    (rowCount radix choices modePosition : ℕ) : ℕ :=
  ((List.range rowCount).filter fun position =>
    naturalArtifactChoiceDigit radix choices position = modePosition + 1).length

/-- Check one assignment against the tuple exponent of every incoming mode. -/
def naturalArtifactAssignmentMatches
    (bundle : PacketPolynomialDataBundle) (table choices : ℕ) : Bool :=
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  (List.range incoming.length).all fun modePosition =>
    naturalArtifactModeChoiceCount rows.length radix choices modePosition ==
      artifactTupleExponent bundle table (incoming.getD modePosition 0)

/-- Product selected by one complete mixed-radix row assignment. -/
def naturalArtifactChoiceProduct
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask choices : ℕ) : NaturalCoordinates bundle.data.degree :=
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  (List.range rows.length).foldl (fun product position =>
    let rowRecord := rows.getD position 0
    let digit := naturalArtifactChoiceDigit radix choices position
    let factor := if digit = 0 then
      naturalArtifactLocalTerm bundle lowerCoefficient table mask rowRecord
    else
      naturalArtifactIncomingCoefficient bundle lowerCoefficient mask rowRecord
        (incoming.getD (digit - 1) 0)
    naturalMulCoordinates bundle.data.precision bundle.data.degree
      lowerCoefficient product factor) (naturalOneCoordinates bundle.data.degree)

/-- Sum all assignments having exactly the requested incoming multiplicities. -/
def naturalArtifactRowCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  let rows := naturalArtifactRowRecords bundle table
  let radix := (naturalArtifactIncomingModes bundle table).length + 1
  (List.range (radix ^ rows.length)).foldl (fun coefficient choices =>
    if naturalArtifactAssignmentMatches bundle table choices then
      naturalAddCoordinates bundle.data.precision bundle.data.degree coefficient
        (naturalArtifactChoiceProduct bundle lowerCoefficient table mask choices)
    else coefficient) (naturalZeroCoordinates bundle.data.degree)

/-- Product of every selected outgoing form at its imported tuple exponent. -/
def naturalArtifactOutgoingMonomial
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  let outgoing := naturalArtifactOutgoingModes bundle table
  (List.range outgoing.length).foldl (fun product modePosition =>
    let mode := outgoing.getD modePosition 0
    naturalMulCoordinates bundle.data.precision bundle.data.degree
      lowerCoefficient product
      (naturalPowCoordinates bundle.data.precision bundle.data.degree
        lowerCoefficient (naturalArtifactOutgoingForm bundle table mask mode)
        (artifactTupleExponent bundle table mode)))
    (naturalOneCoordinates bundle.data.degree)

/-- Complete natural-coordinate replay of one imported table/mask entry. -/
def naturalArtifactExpectedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  naturalMulCoordinates bundle.data.precision bundle.data.degree lowerCoefficient
    (naturalArtifactRowCoefficient bundle lowerCoefficient table mask)
    (naturalArtifactOutgoingMonomial bundle lowerCoefficient table mask)

/-- Raw claimed coordinate vector for one imported table/mask entry. -/
def naturalArtifactClaimedEntry
    (bundle : PacketPolynomialDataBundle) (table mask : ℕ) :
    NaturalCoordinates bundle.data.degree := fun coordinate =>
  bundle.values.values.coordinateValue
    ((artifactTableValueOffset bundle table + mask) * bundle.data.degree +
      coordinate.val)

/-- Executable comparison of every table, mask, and retained coordinate. -/
def naturalArtifactTableSemantics
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool) : Bool :=
  (List.range bundle.values.keys.keys.tableCount).all fun table =>
    (List.range (bundle.values.keys.keys.recordValueCount table)).all fun mask =>
      (List.finRange bundle.data.degree).all fun coordinate =>
        naturalArtifactClaimedEntry bundle table mask coordinate ==
          naturalArtifactExpectedEntry bundle lowerCoefficient table mask coordinate

/-- Degree-four lower polynomial used by the native conditional fixture. -/
def conditionalLowerCoefficient
    (index : Fin conditionalPacketBundle.data.degree) : Bool :=
  [true, true, false, false].getD index.val false

/-- The imported conditional fixture passes the complete coordinate-level
table/mask comparison. -/
theorem conditionalNaturalArtifactTableSemantics :
    naturalArtifactTableSemantics conditionalPacketBundle
      conditionalLowerCoefficient = true := by
  set_option maxHeartbeats 4000000 in
    set_option maxRecDepth 10000 in
      decide

end Curve25519PacketTableCoordinateReplay
