module

public import GroupFactorization
public import PacketPolynomialDataArtifact
public import ExtensionRingModel

@[expose] public section

/-!
# Packet row-choice coefficient semantics

This module refines the generic row-choice expansion into the coefficient form
used by the native packet-table verifier.  Each row choice splits into a pure
coefficient factor and one source-form factor.  Regrouping by the complete
mode-multiplicity vector therefore yields an explicit coefficient multiplied
by the corresponding source monomial.
-/

open scoped BigOperators

namespace Curve25519PacketPolynomialSemantics

open Curve25519GroupFactorization
open Curve25519PacketTableOrderArtifact
open Curve25519PacketTableKeyArtifact
open Curve25519PacketTableValueArtifact
open Curve25519PacketPolynomialDataArtifact
open Curve25519ExtensionRingModel

/-- The part of one row choice independent of the mode source form. -/
def packetRowCoefficientFactor
    {Row Mode R : Type*}
    (localTerm : Row → R) (coefficient : Row → Mode → R)
    (row : Row) : Option Mode → R
  | none => localTerm row
  | some mode => coefficient row mode

/-- The source-form part of one row choice; the local choice contributes one. -/
def packetRowSourceFactor
    {Mode R : Type*} [One R]
    (sourceForm : Mode → R) : Option Mode → R
  | none => 1
  | some mode => sourceForm mode

/-- One row factor is exactly its coefficient part times its source part. -/
theorem packetRowFactor_eq_coefficient_mul_source
    {Row Mode R : Type*} [Monoid R]
    (localTerm : Row → R) (coefficient : Row → Mode → R)
    (sourceForm : Mode → R) (row : Row) (choice : Option Mode) :
    packetRowFactor localTerm coefficient sourceForm row choice =
      packetRowCoefficientFactor localTerm coefficient row choice *
        packetRowSourceFactor sourceForm choice := by
  cases choice <;> simp [packetRowFactor, packetRowCoefficientFactor,
    packetRowSourceFactor]

/-- Natural-number multiplicity of one mode in a complete row selection. -/
def selectionMultiplicity
    {Row Mode : Type*} [Fintype Row] [DecidableEq Mode]
    (selection : Row → Option Mode) (mode : Mode) : ℕ :=
  (Finset.univ.filter fun row ↦ selection row = some mode).card

/-- The natural multiplicity is the value stored by the bounded exponent. -/
theorem selectionExponent_val
    {Row Mode : Type*} [Fintype Row] [DecidableEq Row] [DecidableEq Mode]
    (selection : Row → Option Mode) (mode : Mode) :
    (selectionExponent selection mode).val =
      selectionMultiplicity selection mode := by
  rfl

/-- Source-form product selected by all rows is the monomial whose exponents
are the corresponding mode multiplicities. -/
theorem packetRowSourceFactor_product
    {Row Mode R : Type*}
    [Fintype Row] [DecidableEq Row]
    [Fintype Mode] [DecidableEq Mode] [CommMonoid R]
    (sourceForm : Mode → R) (selection : Row → Option Mode) :
    (∏ row, packetRowSourceFactor sourceForm (selection row)) =
      ∏ mode, sourceForm mode ^ selectionMultiplicity selection mode := by
  rw [← Finset.prod_fiberwise (s := Finset.univ) selection
    (fun row => packetRowSourceFactor sourceForm (selection row))]
  rw [Fintype.prod_option]
  have hnone :
      (∏ row ∈ Finset.univ with selection row = none,
        packetRowSourceFactor sourceForm (selection row)) = 1 := by
    apply Finset.prod_eq_one
    intro row hrow
    have hselection : selection row = none :=
      (Finset.mem_filter.mp hrow).2
    simp [hselection, packetRowSourceFactor]
  rw [hnone, one_mul]
  apply Finset.prod_congr rfl
  intro mode _
  calc
    (∏ row ∈ Finset.univ with selection row = some mode,
        packetRowSourceFactor sourceForm (selection row)) =
      ∏ _row ∈ Finset.univ.filter (fun row => selection row = some mode),
        sourceForm mode := by
          apply Finset.prod_congr rfl
          intro row hrow
          have hselection : selection row = some mode :=
            (Finset.mem_filter.mp hrow).2
          simp [hselection, packetRowSourceFactor]
    _ = sourceForm mode ^ selectionMultiplicity selection mode := by
      simp [selectionMultiplicity]

/-- A complete row-selection term factors into its pure coefficient and its
mode source monomial. -/
theorem packetRowFactor_product
    {Row Mode R : Type*}
    [Fintype Row] [DecidableEq Row]
    [Fintype Mode] [DecidableEq Mode] [CommMonoid R]
    (localTerm : Row → R) (coefficient : Row → Mode → R)
    (sourceForm : Mode → R) (selection : Row → Option Mode) :
    (∏ row, packetRowFactor localTerm coefficient sourceForm row (selection row)) =
      (∏ row, packetRowCoefficientFactor localTerm coefficient row
        (selection row)) *
      ∏ mode, sourceForm mode ^ selectionMultiplicity selection mode := by
  simp_rw [packetRowFactor_eq_coefficient_mul_source]
  rw [Finset.prod_mul_distrib, packetRowSourceFactor_product]

/-- Coefficient of one requested natural mode-multiplicity vector. -/
def packetRowCoefficient
    {Row Mode R : Type*}
    [Fintype Row] [DecidableEq Row]
    [Fintype Mode] [DecidableEq Mode] [CommSemiring R]
    (localTerm : Row → R) (coefficient : Row → Mode → R)
    (beta : Mode → ℕ) : R :=
  ∑ selection : Row → Option Mode,
    if (fun mode => selectionMultiplicity selection mode) = beta then
      ∏ row, packetRowCoefficientFactor localTerm coefficient row (selection row)
    else 0

/-- Source monomial associated with a natural mode-multiplicity vector. -/
def packetSourceMonomial
    {Mode R : Type*} [Fintype Mode] [CommMonoid R]
    (sourceForm : Mode → R) (beta : Mode → ℕ) : R :=
  ∏ mode, sourceForm mode ^ beta mode

/-- The direct packet row product is the sum of its explicit coefficient for
each bounded exponent vector times the matching source monomial.  This is the
algebraic normal form implemented by the native `expected_entry` row-choice
loop before outgoing source-form powers are multiplied. -/
theorem packet_row_product_eq_coefficient_sum
    {Row Mode R : Type*}
    [Fintype Row] [DecidableEq Row]
    [Fintype Mode] [DecidableEq Mode] [CommSemiring R]
    (localTerm : Row → R) (coefficient : Row → Mode → R)
    (sourceForm : Mode → R) :
    (∏ row, (localTerm row +
      ∑ mode, coefficient row mode * sourceForm mode)) =
      ∑ beta : Mode → Fin (Fintype.card Row + 1),
        packetRowCoefficient localTerm coefficient
            (fun mode => (beta mode).val) *
          packetSourceMonomial sourceForm (fun mode => (beta mode).val) := by
  rw [packet_row_choice_expansion_by_exponent]
  apply Finset.sum_congr rfl
  intro beta _
  rw [packetRowCoefficient, packetSourceMonomial, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro selection _
  by_cases hbeta : selectionExponent selection = beta
  · have hmultiplicity :
        (fun mode => selectionMultiplicity selection mode) =
          (fun mode => (beta mode).val) := by
      funext mode
      rw [← selectionExponent_val selection mode, hbeta]
    simp [hbeta, hmultiplicity, packetRowFactor_product]
  · have hmultiplicity :
        (fun mode => selectionMultiplicity selection mode) ≠
          (fun mode => (beta mode).val) := by
      intro heq
      apply hbeta
      funext mode
      exact Fin.ext ((selectionExponent_val selection mode).trans
        (congrFun heq mode))
    simp [hbeta, hmultiplicity]

/-! ## Imported packet-table evaluator -/

/-- Tuple index attached to one canonical table record. -/
def artifactTableTuple
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : ℕ :=
  bundle.values.keys.keys.recordTuple table

/-- Group index attached to one canonical table record. -/
def artifactTableGroup
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : ℕ :=
  bundle.values.keys.keys.recordGroup table

/-- Packet index attached to one canonical table record. -/
def artifactTablePacket
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : ℕ :=
  bundle.values.keys.keys.recordPacket table

/-- Exponent of one global mode in the tuple selected by a table. -/
def artifactTupleExponent
    (bundle : PacketPolynomialDataBundle) (table mode : ℕ) : ℕ :=
  bundle.values.keys.keys.tuples.getD
    (artifactTableTuple bundle table * bundle.data.modeCount + mode) 0

/-- Ordered row-incidence fiber of one table's group and packet. -/
abbrev ArtifactTableRow
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :=
  {record : Fin bundle.values.keys.order.order.recordCount //
    bundle.values.keys.order.order.recordGroup record.val =
        artifactTableGroup bundle table ∧
      bundle.values.keys.order.order.recordPacket record.val =
        artifactTablePacket bundle table ∧
      incidenceSide
        (bundle.values.keys.order.order.recordCode record.val) = 0}

/-- Ordered column-incidence fiber of one table's group and packet. -/
abbrev ArtifactTableColumn
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :=
  {record : Fin bundle.values.keys.order.order.recordCount //
    bundle.values.keys.order.order.recordGroup record.val =
        artifactTableGroup bundle table ∧
      bundle.values.keys.order.order.recordPacket record.val =
        artifactTablePacket bundle table ∧
      incidenceSide
        (bundle.values.keys.order.order.recordCode record.val) = 1}

/-- Modes entering the selected group inside the selected packet. -/
abbrev ArtifactIncomingMode
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :=
  {mode : Fin bundle.data.modeCount //
    bundle.data.modePacket mode.val = artifactTablePacket bundle table ∧
      bundle.data.modeTarget mode.val = artifactTableGroup bundle table}

/-- Modes leaving the selected group inside the selected packet. -/
abbrev ArtifactOutgoingMode
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :=
  {mode : Fin bundle.data.modeCount //
    bundle.data.modePacket mode.val = artifactTablePacket bundle table ∧
      bundle.data.modeSource mode.val = artifactTableGroup bundle table}

/-- Native packet slot named by an ordered incidence record. -/
def artifactRecordSlot
    (bundle : PacketPolynomialDataBundle) (record : ℕ) : ℕ :=
  slotForCode bundle.values.keys.order.layout
    (bundle.values.keys.order.order.recordCode record)

/-- Padded length of one imported packet. -/
def artifactPacketLength
    (bundle : PacketPolynomialDataBundle) (packet : ℕ) : ℕ :=
  bundle.values.keys.order.layout.slots.packetLengths.getD packet 0

/-- Number of matrix entries preceding one packet's square weight matrix. -/
def artifactWeightOffset
    (bundle : PacketPolynomialDataBundle) (packet : ℕ) : ℕ :=
  ((List.range packet).map (fun prior =>
    let length := artifactPacketLength bundle prior
    length * length)).sum

/-- Flat native index of one packet weight. -/
def artifactWeightIndex
    (bundle : PacketPolynomialDataBundle)
    (packet row column : ℕ) : ℕ :=
  artifactWeightOffset bundle packet +
    row * artifactPacketLength bundle packet + column

/-- Decode one imported packet weight into the formal extension ring. -/
noncomputable def artifactWeight
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (packet row column : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
    (fun coordinate => bundle.data.weightCoordinateValue
      (artifactWeightIndex bundle packet row column * bundle.data.degree +
        coordinate.val))

/-- Decode one serialized sparse mode-row record. -/
noncomputable def artifactModeRowRecord
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool) (record : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
    (fun coordinate => bundle.data.rowCoordinateValue record coordinate.val)

/-- Sparse lookup of a mode-row element by `(mode,slot)`. The checked bundle
proves those keys are unique. -/
noncomputable def artifactModeRow
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (mode slot : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  ∑ record : Fin bundle.data.rowRecordCount,
    if bundle.data.rowMode record.val = mode ∧
        bundle.data.rowSlot record.val = slot then
      artifactModeRowRecord bundle lowerCoefficient record.val
    else 0

/-- Sparse natural lookup of a mode-column scalar by `(mode,slot)`. -/
def artifactModeColumnScalar
    (bundle : PacketPolynomialDataBundle) (mode slot : ℕ) : ℕ :=
  ((List.range bundle.data.columnRecordCount).map (fun record =>
    if bundle.data.columnMode record = mode ∧
        bundle.data.columnSlot record = slot then
      bundle.data.columnScalarValue record
    else 0)).sum

/-- Decode a sparse mode-column scalar through the coefficient-ring embedding. -/
noncomputable def artifactModeColumn
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (mode slot : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  AdjoinRoot.of (binaryPolynomial bundle.data.precision bundle.data.degree
    lowerCoefficient) (artifactModeColumnScalar bundle mode slot)

/-- Boolean selected by one ordered incidence position in a table mask. -/
def artifactRecordSelected
    (bundle : PacketPolynomialDataBundle) (mask record : ℕ) : Bool :=
  mask.testBit (bundle.values.keys.order.order.recordPosition record)

/-- Affine local row term: selected rows use the selected weight sum, while
unselected rows use one minus that sum. -/
noncomputable def artifactLocalTerm
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  let localSum := ∑ column : ArtifactTableColumn bundle table,
    if artifactRecordSelected bundle mask column.val.val = true then
      artifactWeight bundle lowerCoefficient
        (artifactTablePacket bundle table)
        (artifactRecordSlot bundle row.val.val)
        (artifactRecordSlot bundle column.val.val)
    else 0
  if artifactRecordSelected bundle mask row.val.val = true then localSum
  else 1 - localSum

/-- Signed incoming row coefficient selected by the row mask bit. -/
noncomputable def artifactIncomingCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table)
    (mode : ArtifactIncomingMode bundle table) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  let coefficient := artifactModeRow bundle lowerCoefficient mode.val.val
    (artifactRecordSlot bundle row.val.val)
  if artifactRecordSelected bundle mask row.val.val = true then coefficient
  else -coefficient

/-- Selected outgoing column form for one mode. -/
noncomputable def artifactOutgoingForm
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (mode : ArtifactOutgoingMode bundle table) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  ∑ column : ArtifactTableColumn bundle table,
    if artifactRecordSelected bundle mask column.val.val = true then
      artifactModeColumn bundle lowerCoefficient mode.val.val
        (artifactRecordSlot bundle column.val.val)
    else 0

/-- Formal value computed by the native `expected_entry` formula: the exact
incoming row-choice coefficient times every outgoing source-form power. -/
noncomputable def artifactExpectedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  packetRowCoefficient
      (artifactLocalTerm bundle lowerCoefficient table mask)
      (artifactIncomingCoefficient bundle lowerCoefficient table mask)
      (fun mode => artifactTupleExponent bundle table mode.val.val) *
    packetSourceMonomial
      (artifactOutgoingForm bundle lowerCoefficient table mask)
      (fun mode => artifactTupleExponent bundle table mode.val.val)

/-- Number of table values preceding one canonical table. -/
def artifactTableValueOffset
    (bundle : PacketPolynomialDataBundle) (table : ℕ) : ℕ :=
  ((List.range table).map bundle.values.keys.keys.recordValueCount).sum

/-- Decode the value claimed by one imported table/mask coordinate vector. -/
noncomputable def artifactClaimedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
    (fun coordinate => bundle.values.values.coordinateValue
      ((artifactTableValueOffset bundle table + mask) * bundle.data.degree +
        coordinate.val))

/-- Exact semantic statement still to be discharged for a checked imported
bundle: every claimed table value equals the formal native-shaped evaluator. -/
def PacketPolynomialDataBundle.TableSemantics
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool) : Prop :=
  ∀ table ∈ List.range bundle.values.keys.keys.tableCount,
    ∀ mask ∈ List.range (bundle.values.keys.keys.recordValueCount table),
      artifactClaimedEntry bundle lowerCoefficient table mask =
        artifactExpectedEntry bundle lowerCoefficient table mask

/-- The generic coefficient theorem specializes directly to the concrete
row and incoming-mode fibers selected by an imported table. -/
theorem artifact_row_product_eq_coefficient_sum
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ)
    (sourceForm : ArtifactIncomingMode bundle table →
      NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient) :
    (∏ row : ArtifactTableRow bundle table,
      (artifactLocalTerm bundle lowerCoefficient table mask row +
        ∑ mode : ArtifactIncomingMode bundle table,
          artifactIncomingCoefficient bundle lowerCoefficient table mask row mode *
            sourceForm mode)) =
      ∑ beta : ArtifactIncomingMode bundle table →
          Fin (Fintype.card (ArtifactTableRow bundle table) + 1),
        packetRowCoefficient
            (artifactLocalTerm bundle lowerCoefficient table mask)
            (artifactIncomingCoefficient bundle lowerCoefficient table mask)
            (fun mode => (beta mode).val) *
          packetSourceMonomial sourceForm (fun mode => (beta mode).val) := by
  exact packet_row_product_eq_coefficient_sum
    (artifactLocalTerm bundle lowerCoefficient table mask)
    (artifactIncomingCoefficient bundle lowerCoefficient table mask)
    sourceForm

end Curve25519PacketPolynomialSemantics
