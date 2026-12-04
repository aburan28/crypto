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

/-- A filtered natural range and the corresponding bounded subtype have the
same additive enumeration. -/
theorem sum_filtered_range_eq_subtype
    {α : Type} [AddCommMonoid α] (count : ℕ)
    (predicate : ℕ → Prop) [DecidablePred predicate] (term : ℕ → α) :
    (((List.range count).filter fun index => predicate index).map term).sum =
      ∑ index : {index : Fin count // predicate index.val}, term index.val := by
  calc
    (((List.range count).filter fun index => predicate index).map term).sum =
        ∑ index ∈ ((List.range count).filter fun index =>
          predicate index).toFinset, term index := by
      exact (List.sum_toFinset term
        (List.nodup_range.filter fun index => predicate index)).symm
    _ = ∑ index ∈ Finset.range count with predicate index, term index := by
      simp [List.toFinset_filter, List.toFinset_range]
    _ = ∑ index ∈ Finset.range count,
          if predicate index then term index else 0 := by
      exact Finset.sum_filter predicate term
    _ = ∑ index : Fin count,
          if predicate index.val then term index.val else 0 := by
      exact (Fin.sum_univ_eq_sum_range
        (fun index => if predicate index then term index else 0) count).symm
    _ = ∑ index : {index : Fin count // predicate index.val},
          term index.val := by
      rw [← Finset.sum_filter]
      exact Finset.sum_subtype
        (Finset.univ.filter fun index : Fin count => predicate index.val)
        (by simp) (fun index : Fin count => term index.val)

/-- A filtered natural range and the corresponding bounded subtype have the
same multiplicative enumeration. -/
theorem prod_filtered_range_eq_subtype
    {α : Type} [CommMonoid α] (count : ℕ)
    (predicate : ℕ → Prop) [DecidablePred predicate] (term : ℕ → α) :
    (((List.range count).filter fun index => predicate index).map term).prod =
      ∏ index : {index : Fin count // predicate index.val}, term index.val := by
  calc
    (((List.range count).filter fun index => predicate index).map term).prod =
        ∏ index ∈ ((List.range count).filter fun index =>
          predicate index).toFinset, term index := by
      exact (List.prod_toFinset term
        (List.nodup_range.filter fun index => predicate index)).symm
    _ = ∏ index ∈ Finset.range count with predicate index, term index := by
      simp [List.toFinset_filter, List.toFinset_range]
    _ = ∏ index ∈ Finset.range count,
          if predicate index then term index else 1 := by
      exact Finset.prod_filter predicate term
    _ = ∏ index : Fin count,
          if predicate index.val then term index.val else 1 := by
      exact (Fin.prod_univ_eq_prod_range
        (fun index => if predicate index then term index else 1) count).symm
    _ = ∏ index : {index : Fin count // predicate index.val},
          term index.val := by
      rw [← Finset.prod_filter]
      exact Finset.prod_subtype
        (Finset.univ.filter fun index : Fin count => predicate index.val)
        (by simp) (fun index : Fin count => term index.val)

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

private theorem decode_naturalSumCoordinates_foldl
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (terms : List (NaturalCoordinates degree))
    (accumulator : NaturalCoordinates degree) :
    decodeSerialized precision degree lowerCoefficient
        (terms.foldl (naturalAddCoordinates precision degree) accumulator) =
      decodeSerialized precision degree lowerCoefficient accumulator +
        (terms.map fun term =>
          decodeSerialized precision degree lowerCoefficient term).sum := by
  induction terms generalizing accumulator with
  | nil => simp
  | cons term terms ih =>
      rw [List.foldl_cons, ih,
        decode_naturalAddCoordinates precision degree lowerCoefficient]
      simp only [List.map_cons, List.sum_cons]
      ac_rfl

/-- Decoding a finite natural-coordinate sum gives the corresponding ring
sum. -/
theorem decode_naturalSumCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (terms : List (NaturalCoordinates degree)) :
    decodeSerialized precision degree lowerCoefficient
        (naturalSumCoordinates precision degree terms) =
      (terms.map fun term =>
        decodeSerialized precision degree lowerCoefficient term).sum := by
  rw [naturalSumCoordinates,
    decode_naturalSumCoordinates_foldl precision degree lowerCoefficient]
  simp [decode_naturalZeroCoordinates]

private theorem decode_naturalProductCoordinateList_foldl
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (terms : List (NaturalCoordinates degree))
    (accumulator : NaturalCoordinates degree) (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (terms.foldl
          (naturalMulCoordinates precision degree lowerCoefficient) accumulator) =
      decodeSerialized precision degree lowerCoefficient accumulator *
        (terms.map fun term =>
          decodeSerialized precision degree lowerCoefficient term).prod := by
  induction terms generalizing accumulator with
  | nil => simp
  | cons term terms ih =>
      rw [List.foldl_cons, ih,
        decode_naturalMulCoordinates precision degree lowerCoefficient _ _ hdegree]
      simp only [List.map_cons, List.prod_cons]
      ac_rfl

/-- Decoding a finite natural-coordinate product gives the corresponding ring
product. -/
theorem decode_naturalProductCoordinateList
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (terms : List (NaturalCoordinates degree)) (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (naturalProductCoordinateList precision degree lowerCoefficient terms) =
      (terms.map fun term =>
        decodeSerialized precision degree lowerCoefficient term).prod := by
  rw [naturalProductCoordinateList,
    decode_naturalProductCoordinateList_foldl precision degree lowerCoefficient
      _ _ hdegree]
  simp [decode_naturalOneCoordinates precision degree lowerCoefficient hdegree]

/-- Coefficient-ring scalar in power-basis coordinates. -/
def naturalScalarCoordinates (precision degree scalar : ℕ) :
    NaturalCoordinates degree := fun coordinate =>
  if coordinate.val = 0 then scalar % (2 ^ precision) else 0

/-- Decoding the natural-coordinate scalar vector gives the coefficient-ring
embedding of that scalar. -/
theorem decode_naturalScalarCoordinates
    (precision degree scalar : ℕ) (lowerCoefficient : Fin degree → Bool)
    (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (naturalScalarCoordinates precision degree scalar) =
      AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
        (scalar : ZMod (2 ^ precision)) := by
  let zero : Fin degree := ⟨0, hdegree⟩
  rw [decodeSerialized, decodePowerBasis]
  calc
    (∑ index,
      AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
          (naturalScalarCoordinates precision degree scalar index) *
        AdjoinRoot.root (binaryPolynomial precision degree lowerCoefficient) ^
          (index : ℕ)) =
        AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
            (naturalScalarCoordinates precision degree scalar zero) *
          AdjoinRoot.root (binaryPolynomial precision degree lowerCoefficient) ^
            (zero : ℕ) := by
      apply Finset.sum_eq_single zero
      · intro index _ hindex
        have hne : index.val ≠ 0 := by
          intro hzero
          apply hindex
          exact Fin.ext hzero
        simp [naturalScalarCoordinates, hne]
      · simp
    _ = AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
          (scalar : ZMod (2 ^ precision)) := by
      simp [zero, naturalScalarCoordinates, ZMod.natCast_mod]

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

/-- Natural packet-weight coordinates decode to the existing formal imported
weight. -/
theorem decode_naturalArtifactWeight
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (packet row column : ℕ) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactWeight bundle packet row column) =
      artifactWeight bundle lowerCoefficient packet row column := by
  rfl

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

/-- Natural sparse mode-row coordinates decode to the formal typed-record
sum. -/
theorem decode_naturalArtifactModeRow
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (mode slot : ℕ) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactModeRow bundle mode slot) =
      artifactModeRow bundle lowerCoefficient mode slot := by
  rw [naturalArtifactModeRow, decode_naturalSumCoordinates]
  unfold artifactModeRow
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun record =>
          if bundle.data.rowMode record = mode ∧
              bundle.data.rowSlot record = slot then
            fun coordinate => bundle.data.rowCoordinateValue record coordinate.val
          else naturalZeroCoordinates bundle.data.degree)
        (List.range bundle.data.rowRecordCount))).sum =
        ((List.range bundle.data.rowRecordCount).map fun record =>
          if bundle.data.rowMode record = mode ∧
              bundle.data.rowSlot record = slot then
            artifactModeRowRecord bundle lowerCoefficient record
          else 0).sum := by
      apply congrArg List.sum
      rw [List.map_map]
      apply List.map_congr_left
      intro record _
      dsimp [Function.comp_def]
      split <;>
        simp_all [artifactModeRowRecord, decode_naturalZeroCoordinates]
    _ = ∑ record ∈ Finset.range bundle.data.rowRecordCount,
          if bundle.data.rowMode record = mode ∧
              bundle.data.rowSlot record = slot then
            artifactModeRowRecord bundle lowerCoefficient record
          else 0 := by
      simpa [List.toFinset_range] using (List.sum_toFinset
        (fun record =>
          if bundle.data.rowMode record = mode ∧
              bundle.data.rowSlot record = slot then
            artifactModeRowRecord bundle lowerCoefficient record
          else 0)
        (List.nodup_range :
          (List.range bundle.data.rowRecordCount).Nodup)).symm
    _ = ∑ record : Fin bundle.data.rowRecordCount,
          if bundle.data.rowMode record.val = mode ∧
              bundle.data.rowSlot record.val = slot then
            artifactModeRowRecord bundle lowerCoefficient record.val
          else 0 := by
      exact (Fin.sum_univ_eq_sum_range
        (fun record =>
          if bundle.data.rowMode record = mode ∧
              bundle.data.rowSlot record = slot then
            artifactModeRowRecord bundle lowerCoefficient record
          else 0) bundle.data.rowRecordCount).symm

/-- Sparse natural-coordinate lookup of an embedded mode-column scalar. -/
def naturalArtifactModeColumn
    (bundle : PacketPolynomialDataBundle) (mode slot : ℕ) :
    NaturalCoordinates bundle.data.degree :=
  naturalScalarCoordinates bundle.data.precision bundle.data.degree
    (artifactModeColumnScalar bundle mode slot)

/-- Natural sparse mode-column coordinates decode to the formal embedded
column scalar. -/
theorem decode_naturalArtifactModeColumn
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (mode slot : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactModeColumn bundle mode slot) =
      artifactModeColumn bundle lowerCoefficient mode slot := by
  exact decode_naturalScalarCoordinates bundle.data.precision bundle.data.degree
    (artifactModeColumnScalar bundle mode slot) lowerCoefficient hdegree

/-- The selected natural packet-weight sum over raw column records decodes to
the corresponding typed column-fiber sum. -/
theorem decode_naturalArtifactSelectedWeightSum
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask rowRecord : ℕ) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalSumCoordinates bundle.data.precision bundle.data.degree
          ((naturalArtifactColumnRecords bundle table).map fun columnRecord =>
            if artifactRecordSelected bundle mask columnRecord = true then
              naturalArtifactWeight bundle (artifactTablePacket bundle table)
                (artifactRecordSlot bundle rowRecord)
                (artifactRecordSlot bundle columnRecord)
            else naturalZeroCoordinates bundle.data.degree)) =
      ∑ column : ArtifactTableColumn bundle table,
        if artifactRecordSelected bundle mask column.val.val = true then
          artifactWeight bundle lowerCoefficient
            (artifactTablePacket bundle table)
            (artifactRecordSlot bundle rowRecord)
            (artifactRecordSlot bundle column.val.val)
        else 0 := by
  rw [decode_naturalSumCoordinates]
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            naturalArtifactWeight bundle (artifactTablePacket bundle table)
              (artifactRecordSlot bundle rowRecord)
              (artifactRecordSlot bundle columnRecord)
          else naturalZeroCoordinates bundle.data.degree)
        (naturalArtifactColumnRecords bundle table))).sum =
        ((naturalArtifactColumnRecords bundle table).map fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            artifactWeight bundle lowerCoefficient
              (artifactTablePacket bundle table)
              (artifactRecordSlot bundle rowRecord)
              (artifactRecordSlot bundle columnRecord)
          else 0).sum := by
      apply congrArg List.sum
      rw [List.map_map]
      apply List.map_congr_left
      intro columnRecord _
      dsimp [Function.comp_def]
      by_cases hselected :
          artifactRecordSelected bundle mask columnRecord = true
      · simp [hselected, decode_naturalArtifactWeight]
      · simp [hselected, decode_naturalZeroCoordinates]
    _ = ∑ column : ArtifactTableColumn bundle table,
          if artifactRecordSelected bundle mask column.val.val = true then
            artifactWeight bundle lowerCoefficient
              (artifactTablePacket bundle table)
              (artifactRecordSlot bundle rowRecord)
              (artifactRecordSlot bundle column.val.val)
          else 0 := by
      unfold naturalArtifactColumnRecords
      exact sum_filtered_range_eq_subtype
        bundle.values.keys.order.order.recordCount
        (fun record =>
          bundle.values.keys.order.order.recordGroup record =
              artifactTableGroup bundle table ∧
            bundle.values.keys.order.order.recordPacket record =
              artifactTablePacket bundle table ∧
            incidenceSide
              (bundle.values.keys.order.order.recordCode record) = 1)
        (fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            artifactWeight bundle lowerCoefficient
              (artifactTablePacket bundle table)
              (artifactRecordSlot bundle rowRecord)
              (artifactRecordSlot bundle columnRecord)
          else 0)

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

/-- A natural affine local term decodes to the typed table-row term. -/
theorem decode_naturalArtifactLocalTerm
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table)
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactLocalTerm bundle lowerCoefficient table mask row.val.val) =
      artifactLocalTerm bundle lowerCoefficient table mask row := by
  unfold naturalArtifactLocalTerm artifactLocalTerm
  by_cases hselected :
      artifactRecordSelected bundle mask row.val.val = true
  · simp [hselected, decode_naturalArtifactSelectedWeightSum]
  · simp [hselected,
      decode_naturalArtifactSelectedWeightSum,
      decode_naturalSubCoordinates bundle.data.precision bundle.data.degree,
      decode_naturalOneCoordinates bundle.data.precision bundle.data.degree
        lowerCoefficient hdegree]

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

/-- A natural signed incoming coefficient decodes to the typed table-mode
coefficient. -/
theorem decode_naturalArtifactIncomingCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table)
    (mode : ArtifactIncomingMode bundle table) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactIncomingCoefficient bundle lowerCoefficient mask
          row.val.val mode.val.val) =
      artifactIncomingCoefficient bundle lowerCoefficient table mask row mode := by
  unfold naturalArtifactIncomingCoefficient artifactIncomingCoefficient
  by_cases hselected :
      artifactRecordSelected bundle mask row.val.val = true
  · simp [hselected, decode_naturalArtifactModeRow]
  · simp [hselected, decode_naturalArtifactModeRow,
      decode_naturalSubCoordinates,
      decode_naturalZeroCoordinates]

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

/-- Raw-index version of the formal outgoing form, used to bridge filtered
natural lists before packaging their bounded mode indices. -/
noncomputable def artifactOutgoingFormRaw
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask mode : ℕ) :
    NativeExtension bundle.data.precision bundle.data.degree lowerCoefficient :=
  ∑ column : ArtifactTableColumn bundle table,
    if artifactRecordSelected bundle mask column.val.val = true then
      artifactModeColumn bundle lowerCoefficient mode
        (artifactRecordSlot bundle column.val.val)
    else 0

/-- A natural outgoing column form decodes to the raw-index formal form. -/
theorem decode_naturalArtifactOutgoingFormRaw
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask mode : ℕ)
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactOutgoingForm bundle table mask mode) =
      artifactOutgoingFormRaw bundle lowerCoefficient table mask mode := by
  rw [naturalArtifactOutgoingForm, decode_naturalSumCoordinates]
  unfold artifactOutgoingFormRaw
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            naturalArtifactModeColumn bundle mode
              (artifactRecordSlot bundle columnRecord)
          else naturalZeroCoordinates bundle.data.degree)
        (naturalArtifactColumnRecords bundle table))).sum =
        ((naturalArtifactColumnRecords bundle table).map fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            artifactModeColumn bundle lowerCoefficient mode
              (artifactRecordSlot bundle columnRecord)
          else 0).sum := by
      apply congrArg List.sum
      rw [List.map_map]
      apply List.map_congr_left
      intro columnRecord _
      dsimp [Function.comp_def]
      by_cases hselected :
          artifactRecordSelected bundle mask columnRecord = true
      · simp [hselected, decode_naturalArtifactModeColumn, hdegree]
      · simp [hselected, decode_naturalZeroCoordinates]
    _ = ∑ column : ArtifactTableColumn bundle table,
          if artifactRecordSelected bundle mask column.val.val = true then
            artifactModeColumn bundle lowerCoefficient mode
              (artifactRecordSlot bundle column.val.val)
          else 0 := by
      unfold naturalArtifactColumnRecords
      exact sum_filtered_range_eq_subtype
        bundle.values.keys.order.order.recordCount
        (fun record =>
          bundle.values.keys.order.order.recordGroup record =
              artifactTableGroup bundle table ∧
            bundle.values.keys.order.order.recordPacket record =
              artifactTablePacket bundle table ∧
            incidenceSide
              (bundle.values.keys.order.order.recordCode record) = 1)
        (fun columnRecord =>
          if artifactRecordSelected bundle mask columnRecord = true then
            artifactModeColumn bundle lowerCoefficient mode
              (artifactRecordSlot bundle columnRecord)
          else 0)

/-- The raw-index form agrees definitionally with the typed outgoing-mode
form. -/
theorem artifactOutgoingFormRaw_typed
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (mode : ArtifactOutgoingMode bundle table) :
    artifactOutgoingFormRaw bundle lowerCoefficient table mask mode.val.val =
      artifactOutgoingForm bundle lowerCoefficient table mask mode := by
  rfl

/-- A natural outgoing column form decodes to the typed outgoing-mode form. -/
theorem decode_naturalArtifactOutgoingForm
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (mode : ArtifactOutgoingMode bundle table)
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactOutgoingForm bundle table mask mode.val.val) =
      artifactOutgoingForm bundle lowerCoefficient table mask mode := by
  rw [decode_naturalArtifactOutgoingFormRaw bundle lowerCoefficient table mask
    mode.val.val hdegree]
  exact artifactOutgoingFormRaw_typed bundle lowerCoefficient table mask mode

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
  naturalProductCoordinateList bundle.data.precision bundle.data.degree
    lowerCoefficient (outgoing.map fun mode =>
      naturalPowCoordinates bundle.data.precision bundle.data.degree
        lowerCoefficient (naturalArtifactOutgoingForm bundle table mask mode)
        (artifactTupleExponent bundle table mode))

/-- The natural outgoing monomial decodes to the product over the typed
outgoing-mode fiber. -/
theorem decode_naturalArtifactOutgoingMonomial
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactOutgoingMonomial bundle lowerCoefficient table mask) =
      ∏ mode : ArtifactOutgoingMode bundle table,
        artifactOutgoingForm bundle lowerCoefficient table mask mode ^
          artifactTupleExponent bundle table mode.val.val := by
  rw [naturalArtifactOutgoingMonomial,
    decode_naturalProductCoordinateList bundle.data.precision bundle.data.degree
      lowerCoefficient _ hdegree]
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun mode =>
          naturalPowCoordinates bundle.data.precision bundle.data.degree
            lowerCoefficient
            (naturalArtifactOutgoingForm bundle table mask mode)
            (artifactTupleExponent bundle table mode))
        (naturalArtifactOutgoingModes bundle table))).prod =
        ((naturalArtifactOutgoingModes bundle table).map fun mode =>
          artifactOutgoingFormRaw bundle lowerCoefficient table mask mode ^
            artifactTupleExponent bundle table mode).prod := by
      apply congrArg List.prod
      rw [List.map_map]
      apply List.map_congr_left
      intro mode _
      dsimp [Function.comp_def]
      rw [decode_naturalPowCoordinates bundle.data.precision bundle.data.degree
        lowerCoefficient _ hdegree]
      rw [decode_naturalArtifactOutgoingFormRaw bundle lowerCoefficient
        table mask mode hdegree]
    _ = ∏ mode : ArtifactOutgoingMode bundle table,
          artifactOutgoingFormRaw bundle lowerCoefficient table mask
              mode.val.val ^
            artifactTupleExponent bundle table mode.val.val := by
      unfold naturalArtifactOutgoingModes
      exact prod_filtered_range_eq_subtype bundle.data.modeCount
        (fun mode =>
          bundle.data.modePacket mode = artifactTablePacket bundle table ∧
            bundle.data.modeSource mode = artifactTableGroup bundle table)
        (fun mode =>
          artifactOutgoingFormRaw bundle lowerCoefficient table mask mode ^
            artifactTupleExponent bundle table mode)
    _ = ∏ mode : ArtifactOutgoingMode bundle table,
          artifactOutgoingForm bundle lowerCoefficient table mask mode ^
            artifactTupleExponent bundle table mode.val.val := by
      apply Finset.prod_congr rfl
      intro mode _
      rw [artifactOutgoingFormRaw_typed]

/-- Complete natural-coordinate replay of one imported table/mask entry. -/
def naturalArtifactExpectedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  naturalMulCoordinates bundle.data.precision bundle.data.degree lowerCoefficient
    (naturalArtifactRowCoefficient bundle lowerCoefficient table mask)
    (naturalArtifactOutgoingMonomial bundle lowerCoefficient table mask)

/-- Decoding the complete natural expected entry leaves only the decoded raw
row coefficient before the fully bridged typed outgoing product. -/
theorem decode_naturalArtifactExpectedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactExpectedEntry bundle lowerCoefficient table mask) =
      decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
          (naturalArtifactRowCoefficient bundle lowerCoefficient table mask) *
        ∏ mode : ArtifactOutgoingMode bundle table,
          artifactOutgoingForm bundle lowerCoefficient table mask mode ^
            artifactTupleExponent bundle table mode.val.val := by
  rw [naturalArtifactExpectedEntry,
    decode_naturalMulCoordinates bundle.data.precision bundle.data.degree
      lowerCoefficient _ _ hdegree,
    decode_naturalArtifactOutgoingMonomial bundle lowerCoefficient table mask
      hdegree]

/-- Raw claimed coordinate vector for one imported table/mask entry. -/
def naturalArtifactClaimedEntry
    (bundle : PacketPolynomialDataBundle) (table mask : ℕ) :
    NaturalCoordinates bundle.data.degree := fun coordinate =>
  bundle.values.values.coordinateValue
    ((artifactTableValueOffset bundle table + mask) * bundle.data.degree +
      coordinate.val)

/-- The raw claimed vector decodes definitionally to the existing formal
claimed entry. -/
theorem decode_naturalArtifactClaimedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool) (table mask : ℕ) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactClaimedEntry bundle table mask) =
      artifactClaimedEntry bundle lowerCoefficient table mask := by
  rfl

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
