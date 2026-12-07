module

public import PacketTableNativeReplay
public import Mathlib.Data.List.NodupEquivFin
public import Mathlib.Data.Fin.Tuple.Basic
public import Mathlib.Logic.Equiv.Fin.Basic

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

/-- Least-significant-digit-first equivalence between a bounded base-`radix`
counter and a finite digit vector. -/
def mixedRadixEquiv (radix : ℕ) : (count : ℕ) →
    Fin (radix ^ count) ≃ (Fin count → Fin radix)
  | 0 => (finCongr (Nat.pow_zero radix)).trans (Equiv.ofUnique _ _)
  | count + 1 =>
      (finCongr (Nat.pow_succ radix count)).trans
        (finProdFinEquiv.symm.trans
          ((Equiv.prodCongr (mixedRadixEquiv radix count) (Equiv.refl _)).trans
            ((Equiv.prodComm _ _).trans
              (Fin.consEquiv fun _ => Fin radix))))

/-- The finite-vector equivalence exposes exactly the least-significant-first
digit used by the executable counter. -/
theorem mixedRadixEquiv_apply_val
    (radix count : ℕ) (choices : Fin (radix ^ count))
    (position : Fin count) :
    (mixedRadixEquiv radix count choices position).val =
      choices.val / radix ^ position.val % radix := by
  induction count with
  | zero => exact Fin.elim0 position
  | succ count ih =>
      refine Fin.cases ?_ (fun tail => ?_) position
      · simp [mixedRadixEquiv, finProdFinEquiv, Fin.consEquiv]
      · simp only [mixedRadixEquiv, Equiv.trans_apply, finCongr_apply,
          Equiv.prodCongr_apply, Equiv.prodComm_apply, Fin.consEquiv_apply,
          Fin.cons_succ]
        let castChoices : Fin (radix ^ count * radix) :=
          Fin.cast (Nat.pow_succ radix count) choices
        have hcastChoices : castChoices.val = choices.val :=
          Fin.val_cast (Nat.pow_succ radix count) choices
        change (mixedRadixEquiv radix count
          (finProdFinEquiv.symm castChoices).1 tail).val =
              choices.val / radix ^ tail.succ.val % radix
        rw [ih]
        simp [finProdFinEquiv, Nat.pow_succ, Nat.div_div_eq_div_mul,
          Nat.mul_comm, hcastChoices]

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

theorem naturalArtifactRowRecords_nodup
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    (naturalArtifactRowRecords bundle table).Nodup := by
  unfold naturalArtifactRowRecords
  exact List.nodup_range.filter _

theorem naturalArtifactIncomingModes_nodup
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    (naturalArtifactIncomingModes bundle table).Nodup := by
  unfold naturalArtifactIncomingModes
  exact List.nodup_range.filter _

/-- Membership in the raw row-record list is equivalent to the typed table-row
fiber. -/
def artifactRowMemberEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    {record : ℕ // record ∈ naturalArtifactRowRecords bundle table} ≃
      ArtifactTableRow bundle table where
  toFun member := by
    have hmember := List.mem_filter.mp member.property
    exact ⟨⟨member.val, List.mem_range.mp hmember.1⟩, by
      simpa using hmember.2⟩
  invFun row := ⟨row.val.val, by
    unfold naturalArtifactRowRecords
    apply List.mem_filter.mpr
    exact ⟨List.mem_range.mpr row.val.isLt, by simpa using row.property⟩⟩
  left_inv member := by
    apply Subtype.ext
    rfl
  right_inv row := by
    apply Subtype.ext
    apply Fin.ext
    rfl

/-- Membership in the raw incoming-mode list is equivalent to the typed
incoming-mode fiber. -/
def artifactIncomingMemberEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    {mode : ℕ // mode ∈ naturalArtifactIncomingModes bundle table} ≃
      ArtifactIncomingMode bundle table where
  toFun member := by
    have hmember := List.mem_filter.mp member.property
    exact ⟨⟨member.val, List.mem_range.mp hmember.1⟩, by
      simpa using hmember.2⟩
  invFun mode := ⟨mode.val.val, by
    unfold naturalArtifactIncomingModes
    apply List.mem_filter.mpr
    exact ⟨List.mem_range.mpr mode.val.isLt, by simpa using mode.property⟩⟩
  left_inv member := by
    apply Subtype.ext
    rfl
  right_inv mode := by
    apply Subtype.ext
    apply Fin.ext
    rfl

/-- Raw row-list positions in native order are equivalent to typed table rows. -/
def artifactRowPositionEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    Fin (naturalArtifactRowRecords bundle table).length ≃
      ArtifactTableRow bundle table :=
  (naturalArtifactRowRecords_nodup bundle table).getEquiv
    (naturalArtifactRowRecords bundle table) |>.trans
      (artifactRowMemberEquiv bundle table)

/-- Raw incoming-mode-list positions in native order are equivalent to typed
incoming modes. -/
def artifactIncomingPositionEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    Fin (naturalArtifactIncomingModes bundle table).length ≃
      ArtifactIncomingMode bundle table :=
  (naturalArtifactIncomingModes_nodup bundle table).getEquiv
    (naturalArtifactIncomingModes bundle table) |>.trans
      (artifactIncomingMemberEquiv bundle table)

/-- Choice zero maps to the local term; positive raw choices map to incoming
modes in native order. -/
def artifactChoiceEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    Fin ((naturalArtifactIncomingModes bundle table).length + 1) ≃
      Option (ArtifactIncomingMode bundle table) :=
  (finSuccEquiv (naturalArtifactIncomingModes bundle table).length).trans
    (Equiv.optionCongr (artifactIncomingPositionEquiv bundle table))

/-- A bounded mixed-radix counter is equivalent to one typed choice for every
typed row. -/
def artifactSelectionEquiv
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    Fin (((naturalArtifactIncomingModes bundle table).length + 1) ^
      (naturalArtifactRowRecords bundle table).length) ≃
      (ArtifactTableRow bundle table →
        Option (ArtifactIncomingMode bundle table)) :=
  (mixedRadixEquiv ((naturalArtifactIncomingModes bundle table).length + 1)
    (naturalArtifactRowRecords bundle table).length).trans
      (Equiv.arrowCongr (artifactRowPositionEquiv bundle table)
        (artifactChoiceEquiv bundle table))

theorem artifactRowPositionEquiv_val
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (position : Fin (naturalArtifactRowRecords bundle table).length) :
    (artifactRowPositionEquiv bundle table position).val.val =
      (naturalArtifactRowRecords bundle table).get position := by
  rfl

theorem artifactIncomingPositionEquiv_val
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (position : Fin (naturalArtifactIncomingModes bundle table).length) :
    (artifactIncomingPositionEquiv bundle table position).val.val =
      (naturalArtifactIncomingModes bundle table).get position := by
  rfl

theorem artifactChoiceEquiv_zero
    (bundle : PacketPolynomialDataBundle) (table : ℕ) :
    artifactChoiceEquiv bundle table 0 = none := by
  simp [artifactChoiceEquiv]

theorem artifactChoiceEquiv_succ
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (position : Fin (naturalArtifactIncomingModes bundle table).length) :
    artifactChoiceEquiv bundle table position.succ =
      some (artifactIncomingPositionEquiv bundle table position) := by
  simp [artifactChoiceEquiv]

theorem artifactSelectionEquiv_apply_position
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (choices : Fin (((naturalArtifactIncomingModes bundle table).length + 1) ^
      (naturalArtifactRowRecords bundle table).length))
    (position : Fin (naturalArtifactRowRecords bundle table).length) :
    artifactSelectionEquiv bundle table choices
        (artifactRowPositionEquiv bundle table position) =
      artifactChoiceEquiv bundle table
        (mixedRadixEquiv
          ((naturalArtifactIncomingModes bundle table).length + 1)
          (naturalArtifactRowRecords bundle table).length choices position) := by
  simp [artifactSelectionEquiv, Equiv.arrowCongr_apply]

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

/-- The native mixed-radix digit count is exactly the multiplicity of the
corresponding incoming mode in the transported typed selection. -/
theorem naturalArtifactModeChoiceCount_eq_selectionMultiplicity
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (choices : Fin (((naturalArtifactIncomingModes bundle table).length + 1) ^
      (naturalArtifactRowRecords bundle table).length))
    (modePosition : Fin (naturalArtifactIncomingModes bundle table).length) :
    naturalArtifactModeChoiceCount
        (naturalArtifactRowRecords bundle table).length
        ((naturalArtifactIncomingModes bundle table).length + 1)
        choices.val modePosition.val =
      selectionMultiplicity (artifactSelectionEquiv bundle table choices)
        (artifactIncomingPositionEquiv bundle table modePosition) := by
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  let selection := artifactSelectionEquiv bundle table choices
  let typedMode := artifactIncomingPositionEquiv bundle table modePosition
  let rawPredicate : ℕ → Prop := fun position =>
    naturalArtifactChoiceDigit radix choices.val position =
      modePosition.val + 1
  have hpredicate (position : Fin rows.length) :
      rawPredicate position.val ↔
        selection (artifactRowPositionEquiv bundle table position) =
          some typedMode := by
    have hdigit :
        naturalArtifactChoiceDigit radix choices.val position.val =
            modePosition.val + 1 ↔
          mixedRadixEquiv radix rows.length choices position =
            modePosition.succ := by
      constructor
      · intro h
        apply Fin.ext
        rw [mixedRadixEquiv_apply_val]
        exact h
      · intro h
        have := congrArg Fin.val h
        rw [mixedRadixEquiv_apply_val] at this
        simpa [naturalArtifactChoiceDigit] using this
    rw [show rawPredicate position.val ↔
        mixedRadixEquiv radix rows.length choices position =
          modePosition.succ by exact hdigit]
    constructor
    · intro h
      simp [selection, typedMode, rows, incoming, radix,
        artifactSelectionEquiv_apply_position, h,
        artifactChoiceEquiv_succ]
    · intro h
      apply (artifactChoiceEquiv bundle table).injective
      calc
        artifactChoiceEquiv bundle table
            (mixedRadixEquiv radix rows.length choices position) =
            selection (artifactRowPositionEquiv bundle table position) := by
              simp [selection, rows, incoming, radix,
                artifactSelectionEquiv_apply_position]
        _ = some typedMode := h
        _ = artifactChoiceEquiv bundle table modePosition.succ := by
          simp [typedMode, artifactChoiceEquiv_succ]
  have hraw :
      naturalArtifactModeChoiceCount rows.length radix choices.val
          modePosition.val =
        Fintype.card
          {position : Fin rows.length // rawPredicate position.val} := by
    unfold naturalArtifactModeChoiceCount
    change ((List.range rows.length).filter rawPredicate).length = _
    calc
      ((List.range rows.length).filter rawPredicate).length =
          (((List.range rows.length).filter rawPredicate).map fun _ =>
            (1 : ℕ)).sum := by simp
      _ = ∑ position :
            {position : Fin rows.length // rawPredicate position.val},
            (1 : ℕ) := by
          exact sum_filtered_range_eq_subtype rows.length rawPredicate
            (fun _ => (1 : ℕ))
      _ = Fintype.card
          {position : Fin rows.length // rawPredicate position.val} := by simp
  calc
    naturalArtifactModeChoiceCount rows.length radix choices.val
        modePosition.val =
        Fintype.card
          {position : Fin rows.length // rawPredicate position.val} := hraw
    _ = Fintype.card
        {row : ArtifactTableRow bundle table // selection row = some typedMode} :=
      Fintype.card_congr
        ((artifactRowPositionEquiv bundle table).subtypeEquiv hpredicate)
    _ = selectionMultiplicity selection typedMode := by
      simpa [selectionMultiplicity] using
        (Fintype.card_subtype fun row : ArtifactTableRow bundle table =>
          selection row = some typedMode)

/-- Check one assignment against the tuple exponent of every incoming mode. -/
def naturalArtifactAssignmentMatches
    (bundle : PacketPolynomialDataBundle) (table choices : ℕ) : Bool :=
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  (List.range incoming.length).all fun modePosition =>
    naturalArtifactModeChoiceCount rows.length radix choices modePosition ==
      artifactTupleExponent bundle table (incoming.getD modePosition 0)

/-- The native assignment filter accepts exactly the typed selections whose
incoming-mode multiplicities equal the imported tuple exponents. -/
theorem naturalArtifactAssignmentMatches_eq_true
    (bundle : PacketPolynomialDataBundle) (table : ℕ)
    (choices : Fin (((naturalArtifactIncomingModes bundle table).length + 1) ^
      (naturalArtifactRowRecords bundle table).length)) :
    naturalArtifactAssignmentMatches bundle table choices.val = true ↔
      (fun mode => selectionMultiplicity
          (artifactSelectionEquiv bundle table choices) mode) =
        (fun mode => artifactTupleExponent bundle table mode.val.val) := by
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  let selection := artifactSelectionEquiv bundle table choices
  have hmodeValue
      (position : Fin incoming.length) :
      incoming.getD position.val 0 =
        (artifactIncomingPositionEquiv bundle table position).val.val := by
    calc
      incoming.getD position.val 0 = incoming.get position :=
        List.getD_eq_getElem incoming 0 position.isLt
      _ = (artifactIncomingPositionEquiv bundle table position).val.val :=
        (artifactIncomingPositionEquiv_val bundle table position).symm
  constructor
  · intro hmatches
    have hall :
        (List.range incoming.length).all (fun modePosition =>
          naturalArtifactModeChoiceCount rows.length radix choices.val
              modePosition ==
            artifactTupleExponent bundle table
              (incoming.getD modePosition 0)) = true := by
      simpa [naturalArtifactAssignmentMatches, rows, incoming, radix] using
        hmatches
    funext mode
    let position :=
      (artifactIncomingPositionEquiv bundle table).symm mode
    have hposition := (List.all_eq_true.mp hall) position.val
      (List.mem_range.mpr position.isLt)
    have hcount :
        naturalArtifactModeChoiceCount rows.length radix choices.val
            position.val =
          artifactTupleExponent bundle table
            (incoming.getD position.val 0) :=
      beq_iff_eq.mp hposition
    calc
      selectionMultiplicity selection mode =
          selectionMultiplicity selection
            (artifactIncomingPositionEquiv bundle table position) := by
        rw [Equiv.apply_symm_apply]
      _ = naturalArtifactModeChoiceCount rows.length radix choices.val
          position.val := by
        symm
        exact naturalArtifactModeChoiceCount_eq_selectionMultiplicity
          bundle table choices position
      _ = artifactTupleExponent bundle table
          (incoming.getD position.val 0) := hcount
      _ = artifactTupleExponent bundle table mode.val.val := by
        rw [hmodeValue, Equiv.apply_symm_apply]
  · intro hmatches
    unfold naturalArtifactAssignmentMatches
    apply List.all_eq_true.mpr
    intro modePosition hmodePosition
    have hlt : modePosition < incoming.length :=
      List.mem_range.mp hmodePosition
    let position : Fin incoming.length := ⟨modePosition, hlt⟩
    apply beq_iff_eq.mpr
    calc
      naturalArtifactModeChoiceCount rows.length radix choices.val
          modePosition =
          selectionMultiplicity selection
            (artifactIncomingPositionEquiv bundle table position) := by
        exact naturalArtifactModeChoiceCount_eq_selectionMultiplicity
          bundle table choices position
      _ = artifactTupleExponent bundle table
          (artifactIncomingPositionEquiv bundle table position).val.val := by
        exact congrFun hmatches
          (artifactIncomingPositionEquiv bundle table position)
      _ = artifactTupleExponent bundle table
          (incoming.getD modePosition 0) := by
        apply congrArg (artifactTupleExponent bundle table)
        exact (hmodeValue position).symm

/-- Product selected by one complete mixed-radix row assignment. -/
def naturalArtifactChoiceProduct
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask choices : ℕ) : NaturalCoordinates bundle.data.degree :=
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  naturalProductCoordinateList bundle.data.precision bundle.data.degree
    lowerCoefficient ((List.range rows.length).map fun position =>
      let rowRecord := rows.getD position 0
      let digit := naturalArtifactChoiceDigit radix choices position
      if digit = 0 then
        naturalArtifactLocalTerm bundle lowerCoefficient table mask rowRecord
      else
        naturalArtifactIncomingCoefficient bundle lowerCoefficient mask rowRecord
          (incoming.getD (digit - 1) 0))

/-- A native mixed-radix choice product decodes to the corresponding typed
row-selection product. -/
theorem decode_naturalArtifactChoiceProduct
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ)
    (choices : Fin (((naturalArtifactIncomingModes bundle table).length + 1) ^
      (naturalArtifactRowRecords bundle table).length))
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactChoiceProduct bundle lowerCoefficient table mask
          choices.val) =
      ∏ row : ArtifactTableRow bundle table,
        packetRowCoefficientFactor
          (artifactLocalTerm bundle lowerCoefficient table mask)
          (artifactIncomingCoefficient bundle lowerCoefficient table mask)
          row (artifactSelectionEquiv bundle table choices row) := by
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  let selection := artifactSelectionEquiv bundle table choices
  have hrowValue (position : Fin rows.length) :
      rows[position.val] =
        (artifactRowPositionEquiv bundle table position).val.val := by
    simpa [rows] using
      (artifactRowPositionEquiv_val bundle table position).symm
  have hmodeValue (position : Fin incoming.length) :
      incoming[position.val] =
        (artifactIncomingPositionEquiv bundle table position).val.val := by
    simpa [incoming] using
      (artifactIncomingPositionEquiv_val bundle table position).symm
  let rawFactor : ℕ → NaturalCoordinates bundle.data.degree := fun position =>
    let rowRecord := rows.getD position 0
    let digit := naturalArtifactChoiceDigit radix choices.val position
    if digit = 0 then
      naturalArtifactLocalTerm bundle lowerCoefficient table mask rowRecord
    else
      naturalArtifactIncomingCoefficient bundle lowerCoefficient mask rowRecord
        (incoming.getD (digit - 1) 0)
  change decodeSerialized bundle.data.precision bundle.data.degree
      lowerCoefficient
      (naturalProductCoordinateList bundle.data.precision bundle.data.degree
        lowerCoefficient ((List.range rows.length).map rawFactor)) = _
  rw [
    decode_naturalProductCoordinateList bundle.data.precision bundle.data.degree
      lowerCoefficient _ hdegree]
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      ((List.range rows.length).map rawFactor)).prod =
        ((List.range rows.length).map fun position =>
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawFactor position)).prod := by
      rw [List.map_map]
      rfl
    _ = ∏ position : Fin rows.length,
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawFactor position.val) := by
      exact (Fin.prod_univ_eq_prod_range
        (fun position =>
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawFactor position)) rows.length).symm
    _ = ∏ position : Fin rows.length,
          packetRowCoefficientFactor
            (artifactLocalTerm bundle lowerCoefficient table mask)
            (artifactIncomingCoefficient bundle lowerCoefficient table mask)
            (artifactRowPositionEquiv bundle table position)
            (selection (artifactRowPositionEquiv bundle table position)) := by
      apply Finset.prod_congr rfl
      intro position _
      let digit := mixedRadixEquiv radix rows.length choices position
      have hdigitValue :
          naturalArtifactChoiceDigit radix choices.val position.val =
            digit.val := by
        symm
        exact mixedRadixEquiv_apply_val radix rows.length choices position
      have hselection :
          selection (artifactRowPositionEquiv bundle table position) =
            artifactChoiceEquiv bundle table digit := by
        exact artifactSelectionEquiv_apply_position bundle table choices position
      rcases Fin.eq_zero_or_eq_succ digit with hzero | ⟨modePosition, hmode⟩
      · simp only [rawFactor]
        rw [hdigitValue, hzero]
        simp
        rw [hrowValue position,
          decode_naturalArtifactLocalTerm bundle lowerCoefficient table mask
            (artifactRowPositionEquiv bundle table position) hdegree]
        simp [selection, hselection, hzero, artifactChoiceEquiv_zero,
          packetRowCoefficientFactor]
      · simp only [rawFactor]
        rw [hdigitValue, hmode]
        simp
        rw [hrowValue position, hmodeValue modePosition,
          decode_naturalArtifactIncomingCoefficient bundle lowerCoefficient
            table mask (artifactRowPositionEquiv bundle table position)
            (artifactIncomingPositionEquiv bundle table modePosition)]
        simp [selection, hselection, hmode, artifactChoiceEquiv_succ,
          packetRowCoefficientFactor]
    _ = ∏ row : ArtifactTableRow bundle table,
          packetRowCoefficientFactor
            (artifactLocalTerm bundle lowerCoefficient table mask)
            (artifactIncomingCoefficient bundle lowerCoefficient table mask)
            row (selection row) := by
      exact (artifactRowPositionEquiv bundle table).prod_comp fun row =>
        packetRowCoefficientFactor
          (artifactLocalTerm bundle lowerCoefficient table mask)
          (artifactIncomingCoefficient bundle lowerCoefficient table mask)
          row (selection row)

/-- Sum all assignments having exactly the requested incoming multiplicities. -/
def naturalArtifactRowCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  let rows := naturalArtifactRowRecords bundle table
  let radix := (naturalArtifactIncomingModes bundle table).length + 1
  naturalSumCoordinates bundle.data.precision bundle.data.degree
    ((List.range (radix ^ rows.length)).map fun choices =>
      if naturalArtifactAssignmentMatches bundle table choices then
        naturalArtifactChoiceProduct bundle lowerCoefficient table mask choices
      else naturalZeroCoordinates bundle.data.degree)

/-- The complete native assignment sum decodes exactly to the formal packet
row coefficient. -/
theorem decode_naturalArtifactRowCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactRowCoefficient bundle lowerCoefficient table mask) =
      packetRowCoefficient
        (artifactLocalTerm bundle lowerCoefficient table mask)
        (artifactIncomingCoefficient bundle lowerCoefficient table mask)
        (fun mode => artifactTupleExponent bundle table mode.val.val) := by
  let rows := naturalArtifactRowRecords bundle table
  let incoming := naturalArtifactIncomingModes bundle table
  let radix := incoming.length + 1
  let total := radix ^ rows.length
  let rawTerm : ℕ → NaturalCoordinates bundle.data.degree := fun choices =>
    if naturalArtifactAssignmentMatches bundle table choices then
      naturalArtifactChoiceProduct bundle lowerCoefficient table mask choices
    else naturalZeroCoordinates bundle.data.degree
  change decodeSerialized bundle.data.precision bundle.data.degree
      lowerCoefficient
      (naturalSumCoordinates bundle.data.precision bundle.data.degree
        ((List.range total).map rawTerm)) = _
  rw [decode_naturalSumCoordinates]
  let typedTerm :
      (ArtifactTableRow bundle table →
        Option (ArtifactIncomingMode bundle table)) →
          NativeExtension bundle.data.precision bundle.data.degree
            lowerCoefficient := fun selection =>
    if (fun mode => selectionMultiplicity selection mode) =
        (fun mode => artifactTupleExponent bundle table mode.val.val) then
      ∏ row : ArtifactTableRow bundle table,
        packetRowCoefficientFactor
          (artifactLocalTerm bundle lowerCoefficient table mask)
          (artifactIncomingCoefficient bundle lowerCoefficient table mask)
          row (selection row)
    else 0
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      ((List.range total).map rawTerm)).sum =
        ((List.range total).map fun choices =>
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawTerm choices)).sum := by
      rw [List.map_map]
      rfl
    _ = ∑ choices : Fin total,
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawTerm choices.val) := by
      exact (Fin.sum_univ_eq_sum_range
        (fun choices =>
          decodeSerialized bundle.data.precision bundle.data.degree
            lowerCoefficient (rawTerm choices)) total).symm
    _ = ∑ choices : Fin total,
          typedTerm (artifactSelectionEquiv bundle table choices) := by
      apply Finset.sum_congr rfl
      intro choices _
      by_cases hmatches :
          naturalArtifactAssignmentMatches bundle table choices.val = true
      · have hselection :=
          (naturalArtifactAssignmentMatches_eq_true bundle table choices).mp
            hmatches
        simp [rawTerm, typedTerm, hmatches, hselection,
          decode_naturalArtifactChoiceProduct, hdegree]
      · have hselection :
          ¬ (fun mode => selectionMultiplicity
              (artifactSelectionEquiv bundle table choices) mode) =
            (fun mode => artifactTupleExponent bundle table mode.val.val) := by
          intro h
          exact hmatches
            ((naturalArtifactAssignmentMatches_eq_true bundle table choices).mpr h)
        simp [rawTerm, typedTerm, hmatches, hselection,
          decode_naturalZeroCoordinates]
    _ = ∑ selection : ArtifactTableRow bundle table →
            Option (ArtifactIncomingMode bundle table),
          typedTerm selection := by
      exact (artifactSelectionEquiv bundle table).sum_comp typedTerm
    _ = packetRowCoefficient
        (artifactLocalTerm bundle lowerCoefficient table mask)
        (artifactIncomingCoefficient bundle lowerCoefficient table mask)
        (fun mode => artifactTupleExponent bundle table mode.val.val) := by
      rfl

/-! ## Typed finite-selection bridge for row coefficients -/

/-- Natural-coordinate coefficient factor indexed directly by the typed row
and incoming-mode fibers. -/
def naturalTypedRowCoefficientFactor
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table) :
    Option (ArtifactIncomingMode bundle table) →
      NaturalCoordinates bundle.data.degree
  | none =>
      naturalArtifactLocalTerm bundle lowerCoefficient table mask row.val.val
  | some mode =>
      naturalArtifactIncomingCoefficient bundle lowerCoefficient mask
        row.val.val mode.val.val

/-- Product for one typed complete row selection. -/
noncomputable def naturalTypedSelectionProduct
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ)
    (selection : ArtifactTableRow bundle table →
      Option (ArtifactIncomingMode bundle table)) :
    NaturalCoordinates bundle.data.degree :=
  naturalProductCoordinateList bundle.data.precision bundle.data.degree
    lowerCoefficient
    ((Finset.univ.toList).map fun row =>
      naturalTypedRowCoefficientFactor bundle lowerCoefficient table mask row
        (selection row))

/-- Natural row coefficient enumerated directly over every typed selection. -/
noncomputable def naturalTypedRowCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) : NaturalCoordinates bundle.data.degree :=
  naturalSumCoordinates bundle.data.precision bundle.data.degree
    ((Finset.univ.toList).map fun selection :
        ArtifactTableRow bundle table →
          Option (ArtifactIncomingMode bundle table) =>
      if (fun mode => selectionMultiplicity selection mode) =
          (fun mode => artifactTupleExponent bundle table mode.val.val) then
        naturalTypedSelectionProduct bundle lowerCoefficient table mask selection
      else naturalZeroCoordinates bundle.data.degree)

/-- A typed natural row factor decodes to the formal coefficient factor. -/
theorem decode_naturalTypedRowCoefficientFactor
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (row : ArtifactTableRow bundle table)
    (choice : Option (ArtifactIncomingMode bundle table))
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalTypedRowCoefficientFactor bundle lowerCoefficient table mask row
          choice) =
      packetRowCoefficientFactor
        (artifactLocalTerm bundle lowerCoefficient table mask)
        (artifactIncomingCoefficient bundle lowerCoefficient table mask)
        row choice := by
  cases choice with
  | none =>
      exact decode_naturalArtifactLocalTerm bundle lowerCoefficient table mask
        row hdegree
  | some mode =>
      exact decode_naturalArtifactIncomingCoefficient bundle lowerCoefficient
        table mask row mode

/-- One typed natural selection product decodes to the corresponding formal
row product. -/
theorem decode_naturalTypedSelectionProduct
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ)
    (selection : ArtifactTableRow bundle table →
      Option (ArtifactIncomingMode bundle table))
    (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalTypedSelectionProduct bundle lowerCoefficient table mask
          selection) =
      ∏ row : ArtifactTableRow bundle table,
        packetRowCoefficientFactor
          (artifactLocalTerm bundle lowerCoefficient table mask)
          (artifactIncomingCoefficient bundle lowerCoefficient table mask)
          row (selection row) := by
  rw [naturalTypedSelectionProduct,
    decode_naturalProductCoordinateList bundle.data.precision bundle.data.degree
      lowerCoefficient _ hdegree]
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun row =>
          naturalTypedRowCoefficientFactor bundle lowerCoefficient table mask row
            (selection row))
        (Finset.univ.toList))).prod =
        ((Finset.univ.toList).map fun row : ArtifactTableRow bundle table =>
          packetRowCoefficientFactor
            (artifactLocalTerm bundle lowerCoefficient table mask)
            (artifactIncomingCoefficient bundle lowerCoefficient table mask)
            row (selection row)).prod := by
      apply congrArg List.prod
      rw [List.map_map]
      apply List.map_congr_left
      intro row _
      dsimp [Function.comp_def]
      rw [decode_naturalTypedRowCoefficientFactor bundle lowerCoefficient
        table mask row (selection row) hdegree]
    _ = ∏ row : ArtifactTableRow bundle table,
          packetRowCoefficientFactor
            (artifactLocalTerm bundle lowerCoefficient table mask)
            (artifactIncomingCoefficient bundle lowerCoefficient table mask)
            row (selection row) := by
      simp

/-- The typed natural row coefficient decodes exactly to
`packetRowCoefficient`. -/
theorem decode_naturalTypedRowCoefficient
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalTypedRowCoefficient bundle lowerCoefficient table mask) =
      packetRowCoefficient
        (artifactLocalTerm bundle lowerCoefficient table mask)
        (artifactIncomingCoefficient bundle lowerCoefficient table mask)
        (fun mode => artifactTupleExponent bundle table mode.val.val) := by
  rw [naturalTypedRowCoefficient, decode_naturalSumCoordinates]
  unfold packetRowCoefficient
  calc
    (List.map
      (fun term => decodeSerialized bundle.data.precision bundle.data.degree
        lowerCoefficient term)
      (List.map
        (fun selection : ArtifactTableRow bundle table →
            Option (ArtifactIncomingMode bundle table) =>
          if (fun mode => selectionMultiplicity selection mode) =
              (fun mode => artifactTupleExponent bundle table mode.val.val) then
            naturalTypedSelectionProduct bundle lowerCoefficient table mask
              selection
          else naturalZeroCoordinates bundle.data.degree)
        (Finset.univ.toList))).sum =
        ((Finset.univ.toList).map fun selection :
            ArtifactTableRow bundle table →
              Option (ArtifactIncomingMode bundle table) =>
          if (fun mode => selectionMultiplicity selection mode) =
              (fun mode => artifactTupleExponent bundle table mode.val.val) then
            ∏ row : ArtifactTableRow bundle table,
              packetRowCoefficientFactor
                (artifactLocalTerm bundle lowerCoefficient table mask)
                (artifactIncomingCoefficient bundle lowerCoefficient table mask)
                row (selection row)
          else 0).sum := by
      apply congrArg List.sum
      rw [List.map_map]
      apply List.map_congr_left
      intro selection _
      dsimp [Function.comp_def]
      by_cases hselection :
          (fun mode => selectionMultiplicity selection mode) =
            (fun mode => artifactTupleExponent bundle table mode.val.val)
      · simp [hselection, decode_naturalTypedSelectionProduct, hdegree]
      · simp [hselection, decode_naturalZeroCoordinates]
    _ = ∑ selection : ArtifactTableRow bundle table →
            Option (ArtifactIncomingMode bundle table),
          if (fun mode => selectionMultiplicity selection mode) =
              (fun mode => artifactTupleExponent bundle table mode.val.val) then
            ∏ row : ArtifactTableRow bundle table,
              packetRowCoefficientFactor
                (artifactLocalTerm bundle lowerCoefficient table mask)
                (artifactIncomingCoefficient bundle lowerCoefficient table mask)
                row (selection row)
          else 0 := by
      simp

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

/-- The complete natural expected-entry evaluator decodes to the formal
`artifactExpectedEntry` semantics. -/
theorem decode_naturalArtifactExpectedEntry_eq_artifactExpectedEntry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (table mask : ℕ) (hdegree : 0 < bundle.data.degree) :
    decodeSerialized bundle.data.precision bundle.data.degree lowerCoefficient
        (naturalArtifactExpectedEntry bundle lowerCoefficient table mask) =
      artifactExpectedEntry bundle lowerCoefficient table mask := by
  rw [decode_naturalArtifactExpectedEntry bundle lowerCoefficient table mask
      hdegree,
    decode_naturalArtifactRowCoefficient bundle lowerCoefficient table mask
      hdegree]
  rfl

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

/-- A successful executable all-table comparison yields equality of the raw
claimed and expected coordinate vectors at every admitted table and mask. -/
theorem naturalArtifactTableSemantics_entry
    (bundle : PacketPolynomialDataBundle)
    (lowerCoefficient : Fin bundle.data.degree → Bool)
    (hsemantics : naturalArtifactTableSemantics bundle lowerCoefficient = true)
    (table : ℕ) (htable : table ∈
      List.range bundle.values.keys.keys.tableCount)
    (mask : ℕ) (hmask : mask ∈
      List.range (bundle.values.keys.keys.recordValueCount table)) :
    naturalArtifactClaimedEntry bundle table mask =
      naturalArtifactExpectedEntry bundle lowerCoefficient table mask := by
  funext coordinate
  have htableResult := (List.all_eq_true.mp hsemantics) table htable
  have hmaskResult := (List.all_eq_true.mp htableResult) mask hmask
  have hcoordinateResult := (List.all_eq_true.mp hmaskResult) coordinate
    (List.mem_finRange coordinate)
  exact beq_iff_eq.mp hcoordinateResult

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

/-- The native-generated conditional fixture satisfies the formal imported
packet-table semantics. -/
theorem conditionalPacketBundle_tableSemantics :
    Curve25519PacketPolynomialSemantics.PacketPolynomialDataBundle.TableSemantics
      conditionalPacketBundle conditionalLowerCoefficient := by
  have hdegree : 0 < conditionalPacketBundle.data.degree := by
    rw [conditionalPacketBundle_context.1]
    decide
  intro table htable mask hmask
  have hcoordinates := naturalArtifactTableSemantics_entry
    conditionalPacketBundle conditionalLowerCoefficient
    conditionalNaturalArtifactTableSemantics table htable mask hmask
  calc
    artifactClaimedEntry conditionalPacketBundle conditionalLowerCoefficient
        table mask =
        decodeSerialized conditionalPacketBundle.data.precision
          conditionalPacketBundle.data.degree conditionalLowerCoefficient
          (naturalArtifactClaimedEntry conditionalPacketBundle table mask) := by
      symm
      exact decode_naturalArtifactClaimedEntry conditionalPacketBundle
        conditionalLowerCoefficient table mask
    _ = decodeSerialized conditionalPacketBundle.data.precision
          conditionalPacketBundle.data.degree conditionalLowerCoefficient
          (naturalArtifactExpectedEntry conditionalPacketBundle
            conditionalLowerCoefficient table mask) := by
      exact congrArg
        (decodeSerialized conditionalPacketBundle.data.precision
          conditionalPacketBundle.data.degree conditionalLowerCoefficient)
        hcoordinates
    _ = artifactExpectedEntry conditionalPacketBundle
          conditionalLowerCoefficient table mask := by
      exact decode_naturalArtifactExpectedEntry_eq_artifactExpectedEntry
        conditionalPacketBundle conditionalLowerCoefficient table mask hdegree

end Curve25519PacketTableCoordinateReplay
