module

public import PacketTableKeyArtifact

@[expose] public section

/-!
# Native packet truth-table value coordinates

This module imports every packet entry value in table/mask/coordinate order as
fixed-width little-endian 32-bit limbs. It aligns the total value count with
the checked key/mask domain and checks exact coordinate widths and canonical
precision bounds. The polynomial semantics of those values remain separate.
-/

namespace Curve25519PacketTableValueArtifact

open Curve25519PacketTableKeyArtifact

/-- Fixed-width limb representation of every native packet table value. -/
structure PacketTableValueArtifact where
  schema : ℕ
  degree : ℕ
  precision : ℕ
  limbCount : ℕ
  tableCount : ℕ
  valueCount : ℕ
  coordinateCount : ℕ
  limbFieldCount : ℕ
  limbs : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- Decode one fixed-width little-endian coordinate. -/
def PacketTableValueArtifact.coordinateValue
    (artifact : PacketTableValueArtifact) (coordinate : ℕ) : ℕ :=
  (List.range artifact.limbCount).foldl (fun value limb =>
    value + artifact.limbs.getD
      (coordinate * artifact.limbCount + limb) 0 * 2 ^ (32 * limb)) 0

/-- Direct shape and canonicality contract for the native value projection. -/
def PacketTableValueArtifact.WellFormed
    (artifact : PacketTableValueArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.degree ∧
    0 < artifact.precision ∧
    artifact.limbCount = (artifact.precision + 31) / 32 ∧
    artifact.coordinateCount = artifact.valueCount * artifact.degree ∧
    artifact.limbFieldCount = artifact.coordinateCount * artifact.limbCount ∧
    artifact.limbs.length = artifact.limbFieldCount ∧
    (∀ limb ∈ artifact.limbs, limb < 2 ^ 32) ∧
    ∀ coordinate ∈ List.range artifact.coordinateCount,
      artifact.coordinateValue coordinate < 2 ^ artifact.precision

/-- Executable shape and canonicality checker. -/
def PacketTableValueArtifact.wellFormed
    (artifact : PacketTableValueArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.degree) &&
    decide (0 < artifact.precision) &&
    artifact.limbCount == (artifact.precision + 31) / 32 &&
    artifact.coordinateCount == artifact.valueCount * artifact.degree &&
    artifact.limbFieldCount == artifact.coordinateCount * artifact.limbCount &&
    artifact.limbs.length == artifact.limbFieldCount &&
    artifact.limbs.all (fun limb => decide (limb < 2 ^ 32)) &&
    (List.range artifact.coordinateCount).all (fun coordinate =>
      decide (artifact.coordinateValue coordinate < 2 ^ artifact.precision))

/-- Executable value checking is exactly the named contract. -/
theorem PacketTableValueArtifact.wellFormed_eq_true_iff
    (artifact : PacketTableValueArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [PacketTableValueArtifact.wellFormed,
    PacketTableValueArtifact.WellFormed, List.all_eq_true, and_assoc]

/-- Fixed native field order: eight header fields followed by all padded limb
fields in table/mask/coordinate order. -/
def PacketTableValueArtifact.projectionValues
    (artifact : PacketTableValueArtifact) : List ℕ :=
  [artifact.schema, artifact.degree, artifact.precision, artifact.limbCount,
    artifact.tableCount, artifact.valueCount, artifact.coordinateCount,
    artifact.limbFieldCount] ++ artifact.limbs

/-- Parse the complete fixed-width value projection. -/
def parsePacketTableValueArtifactUnchecked :
    List ℕ → Option PacketTableValueArtifact
  | schema :: degree :: precision :: limbCount :: tableCount :: valueCount ::
      coordinateCount :: limbFieldCount :: limbs =>
      some {
        schema, degree, precision, limbCount, tableCount, valueCount,
        coordinateCount, limbFieldCount, limbs
      }
  | _ => none

/-- Parse and check exact limb widths and canonical coordinates. -/
def parsePacketTableValueArtifact
    (values : List ℕ) : Option PacketTableValueArtifact := do
  let artifact ← parsePacketTableValueArtifactUnchecked values
  if artifact.wellFormed then some artifact else none

/-- Canonical value projections round-trip through the unchecked parser. -/
theorem parsePacketTableValueArtifactUnchecked_projectionValues
    (artifact : PacketTableValueArtifact) :
    parsePacketTableValueArtifactUnchecked artifact.projectionValues =
      some artifact := by
  rfl

/-- Every well-formed canonical value projection survives checked parsing. -/
theorem parsePacketTableValueArtifact_projectionValues
    (artifact : PacketTableValueArtifact) (hvalid : artifact.WellFormed) :
    parsePacketTableValueArtifact artifact.projectionValues = some artifact := by
  simp [parsePacketTableValueArtifact,
    parsePacketTableValueArtifactUnchecked_projectionValues,
    PacketTableValueArtifact.wellFormed_eq_true_iff, hvalid]

/-- Every successful parse satisfies the direct limb/value contract. -/
theorem parsePacketTableValueArtifact_wellFormed
    {values : List ℕ} {artifact : PacketTableValueArtifact}
    (hparse : parsePacketTableValueArtifact values = some artifact) :
    artifact.WellFormed := by
  unfold parsePacketTableValueArtifact at hparse
  rcases Option.bind_eq_some_iff.mp hparse with
    ⟨candidate, _, hchecked⟩
  split at hchecked
  next hvalid =>
    have hartifact : candidate = artifact := Option.some.inj hchecked
    subst candidate
    exact artifact.wellFormed_eq_true_iff.mp hvalid
  next => simp at hchecked

/-- Complete table-key and value-coordinate artifact. -/
structure PacketTableValueBundle where
  schema : ℕ
  keys : PacketTableKeyBundle
  values : PacketTableValueArtifact
  deriving DecidableEq, Inhabited, Repr

/-- Total number of masks required by all checked table keys. -/
def PacketTableValueBundle.expectedValueCount
    (bundle : PacketTableValueBundle) : ℕ :=
  ((List.range bundle.keys.keys.tableCount).map
    bundle.keys.keys.recordValueCount).sum

/-- Complete checked value contract over the authenticated table-key domain. -/
def PacketTableValueBundle.Valid (bundle : PacketTableValueBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.keys.Valid ∧
    bundle.values.WellFormed ∧
    bundle.values.tableCount = bundle.keys.keys.tableCount ∧
    bundle.values.valueCount = bundle.expectedValueCount

/-- Executable complete value checker. -/
def PacketTableValueBundle.valid (bundle : PacketTableValueBundle) : Bool :=
  bundle.schema == 1 &&
    bundle.keys.valid &&
    bundle.values.wellFormed &&
    bundle.values.tableCount == bundle.keys.keys.tableCount &&
    bundle.values.valueCount == bundle.expectedValueCount

/-- Executable value checking is exactly the named bundle contract. -/
theorem PacketTableValueBundle.valid_eq_true_iff
    (bundle : PacketTableValueBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [PacketTableValueBundle.valid, PacketTableValueBundle.Valid,
    PacketTableKeyBundle.valid_eq_true_iff,
    PacketTableValueArtifact.wellFormed_eq_true_iff, and_assoc]

/-- Joint native field order: schema and key-prefix length followed by the
complete key and value projections. -/
def PacketTableValueBundle.projectionValues
    (bundle : PacketTableValueBundle) : List ℕ :=
  [bundle.schema, bundle.keys.projectionValues.length] ++
    bundle.keys.projectionValues ++ bundle.values.projectionValues

/-- Parse, check, and align the table-key and value components. -/
def parsePacketTableValueBundle : List ℕ → Option PacketTableValueBundle
  | schema :: keyLength :: values => do
      let (keyValues, tableValues) := values.splitAt keyLength
      let keys ← parsePacketTableKeyBundle keyValues
      let tableValues ← parsePacketTableValueArtifact tableValues
      let bundle : PacketTableValueBundle := {
        schema, keys, values := tableValues
      }
      if bundle.valid then some bundle else none
  | _ => none

/-- Every valid value bundle survives the complete checked importer. -/
theorem parsePacketTableValueBundle_projectionValues
    (bundle : PacketTableValueBundle) (hvalid : bundle.Valid) :
    parsePacketTableValueBundle bundle.projectionValues = some bundle := by
  rcases bundle with ⟨schema, keys, values⟩
  rcases hvalid with ⟨hschema, hkeys, hvalues, htables, hcount⟩
  dsimp only at hschema hkeys hvalues htables hcount ⊢
  subst schema
  have hrecord :
      ({ schema := 1, keys, values } : PacketTableValueBundle).Valid :=
    ⟨rfl, hkeys, hvalues, htables, hcount⟩
  have hchecked :
      ({ schema := 1, keys, values } : PacketTableValueBundle).valid = true :=
    (PacketTableValueBundle.valid_eq_true_iff _).mpr hrecord
  simp [parsePacketTableValueBundle, PacketTableValueBundle.projectionValues,
    parsePacketTableKeyBundle_projectionValues keys hkeys,
    parsePacketTableValueArtifact_projectionValues values hvalues, hchecked]

/-- Every successful value-bundle parse satisfies key validity, exact mask
coverage, fixed-width coordinates, and canonical precision bounds. -/
theorem parsePacketTableValueBundle_valid
    {values : List ℕ} {bundle : PacketTableValueBundle}
    (hparse : parsePacketTableValueBundle values = some bundle) : bundle.Valid := by
  unfold parsePacketTableValueBundle at hparse
  split at hparse
  next schema keyLength values =>
    rcases Option.bind_eq_some_iff.mp hparse with
      ⟨keys, hkeys, hafterKeys⟩
    rcases Option.bind_eq_some_iff.mp hafterKeys with
      ⟨tableValues, hvalues, hchecked⟩
    dsimp only at hchecked
    split at hchecked
    next hvalid =>
      have hbundle :
          ({ schema, keys, values := tableValues } : PacketTableValueBundle) =
            bundle := Option.some.inj hchecked
      subst bundle
      exact (PacketTableValueBundle.valid_eq_true_iff _).mp hvalid
    next => simp at hchecked
  next => simp at hparse

end Curve25519PacketTableValueArtifact
