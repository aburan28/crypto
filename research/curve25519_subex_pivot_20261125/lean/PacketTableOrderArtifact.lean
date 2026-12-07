module

public import GroupAssignmentArtifact
public import PacketLayoutArtifact

@[expose] public section

/-!
# Native packet truth-table incidence order

This module imports the fixed-width incidence records used by native packet
truth-table masks.  It checks group-major/packet-major blocks, row-before-column
slot order, exact source group and packet ownership, and complete nonduplicated
endpoint incidence coverage.  Packet entry values remain outside this artifact.
-/

namespace Curve25519PacketTableOrderArtifact

open Curve25519GroupAssignmentArtifact
open Curve25519PacketAssignmentArtifact
open Curve25519PacketLayoutArtifact

/-- Fixed-width ordered incidence records stored as one flat natural array. -/
structure PacketTableOrderArtifact where
  schema : ℕ
  radix : ℕ
  packetCount : ℕ
  edgeCount : ℕ
  recordCount : ℕ
  fieldCount : ℕ
  records : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- Direct shape contract for the native order projection. -/
def PacketTableOrderArtifact.WellFormed
    (artifact : PacketTableOrderArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.radix ∧
    0 < artifact.packetCount ∧
    artifact.recordCount = 2 * artifact.edgeCount ∧
    artifact.fieldCount = 4 * artifact.recordCount ∧
    artifact.records.length = artifact.fieldCount

/-- Executable shape checker. -/
def PacketTableOrderArtifact.wellFormed
    (artifact : PacketTableOrderArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.radix) &&
    decide (0 < artifact.packetCount) &&
    artifact.recordCount == 2 * artifact.edgeCount &&
    artifact.fieldCount == 4 * artifact.recordCount &&
    artifact.records.length == artifact.fieldCount

/-- Executable shape checking is exactly the named contract. -/
theorem PacketTableOrderArtifact.wellFormed_eq_true_iff
    (artifact : PacketTableOrderArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [PacketTableOrderArtifact.wellFormed,
    PacketTableOrderArtifact.WellFormed, and_assoc]

/-- Fixed native field order: six header values followed by four fields per
ordered incidence record. -/
def PacketTableOrderArtifact.projectionValues
    (artifact : PacketTableOrderArtifact) : List ℕ :=
  [artifact.schema, artifact.radix, artifact.packetCount,
    artifact.edgeCount, artifact.recordCount, artifact.fieldCount] ++
      artifact.records

/-- Parse the complete fixed-width record projection. -/
def parsePacketTableOrderArtifactUnchecked :
    List ℕ → Option PacketTableOrderArtifact
  | schema :: radix :: packetCount :: edgeCount :: recordCount ::
      fieldCount :: records =>
      some {
        schema, radix, packetCount, edgeCount, recordCount, fieldCount, records
      }
  | _ => none

/-- Parse and check exact header and record-array lengths. -/
def parsePacketTableOrderArtifact
    (values : List ℕ) : Option PacketTableOrderArtifact := do
  let artifact ← parsePacketTableOrderArtifactUnchecked values
  if artifact.wellFormed then some artifact else none

/-- Canonical order projections round-trip through the unchecked parser. -/
theorem parsePacketTableOrderArtifactUnchecked_projectionValues
    (artifact : PacketTableOrderArtifact) :
    parsePacketTableOrderArtifactUnchecked artifact.projectionValues =
      some artifact := by
  rfl

/-- Every well-formed canonical order projection survives checked parsing. -/
theorem parsePacketTableOrderArtifact_projectionValues
    (artifact : PacketTableOrderArtifact) (hvalid : artifact.WellFormed) :
    parsePacketTableOrderArtifact artifact.projectionValues = some artifact := by
  simp [parsePacketTableOrderArtifact,
    parsePacketTableOrderArtifactUnchecked_projectionValues,
    PacketTableOrderArtifact.wellFormed_eq_true_iff, hvalid]

/-- Every successful parse satisfies the direct record-array contract. -/
theorem parsePacketTableOrderArtifact_wellFormed
    {values : List ℕ} {artifact : PacketTableOrderArtifact}
    (hparse : parsePacketTableOrderArtifact values = some artifact) :
    artifact.WellFormed := by
  unfold parsePacketTableOrderArtifact at hparse
  rcases Option.bind_eq_some_iff.mp hparse with
    ⟨candidate, _, hchecked⟩
  split at hchecked
  next hvalid =>
    have hartifact : candidate = artifact := Option.some.inj hchecked
    subst candidate
    exact artifact.wellFormed_eq_true_iff.mp hvalid
  next => simp at hchecked

def PacketTableOrderArtifact.recordGroup
    (artifact : PacketTableOrderArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (4 * index) 0

def PacketTableOrderArtifact.recordPacket
    (artifact : PacketTableOrderArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (4 * index + 1) 0

def PacketTableOrderArtifact.recordPosition
    (artifact : PacketTableOrderArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (4 * index + 2) 0

def PacketTableOrderArtifact.recordCode
    (artifact : PacketTableOrderArtifact) (index : ℕ) : ℕ :=
  artifact.records.getD (4 * index + 3) 0

/-- Endpoint codes in their exact serialized order. -/
def PacketTableOrderArtifact.codes
    (artifact : PacketTableOrderArtifact) : List ℕ :=
  (List.range artifact.recordCount).map artifact.recordCode

/-- Decode the edge from `2*edge+side`. -/
def incidenceEdge (code : ℕ) : ℕ := code / 2

/-- Decode row side zero or column side one. -/
def incidenceSide (code : ℕ) : ℕ := code % 2

/-- Raw group value selected by one endpoint code. -/
def groupForCode (groups : GroupAssignmentArtifact) (code : ℕ) : ℕ :=
  if incidenceSide code = 0 then
    groups.leftGroups.getD (incidenceEdge code) 0
  else
    groups.rightGroups.getD (incidenceEdge code) 0

/-- Raw packet owner selected by one endpoint code. -/
def packetForCode (layout : PacketLayoutBundle) (code : ℕ) : ℕ :=
  layout.owners.owners.getD (incidenceEdge code) 0

/-- Raw packet slot selected by one endpoint code. -/
def slotForCode (layout : PacketLayoutBundle) (code : ℕ) : ℕ :=
  layout.slots.slots.getD (incidenceEdge code) 0

/-- Joint group, packet layout, and ordered-record artifact. -/
structure PacketTableOrderBundle where
  schema : ℕ
  groups : GroupAssignmentArtifact
  layout : PacketLayoutBundle
  order : PacketTableOrderArtifact
  deriving DecidableEq, Inhabited, Repr

/-- Every record has bounded fields and matches the group/packet selected by
its encoded endpoint incidence. -/
def PacketTableOrderBundle.recordsMatch
    (bundle : PacketTableOrderBundle) : Bool :=
  (List.range bundle.order.recordCount).all (fun index =>
    let code := bundle.order.recordCode index
    decide (bundle.order.recordGroup index < bundle.order.radix ∧
      bundle.order.recordPacket index < bundle.order.packetCount ∧
      code < 2 * bundle.order.edgeCount ∧
      bundle.order.recordGroup index = groupForCode bundle.groups code ∧
      bundle.order.recordPacket index = packetForCode bundle.layout code))

/-- Consecutive records have canonical group/packet blocks, positions starting
at zero, row before column, and strictly increasing slots on each side. -/
def PacketTableOrderBundle.transitionsMatch
    (bundle : PacketTableOrderBundle) : Bool :=
  (List.range (bundle.order.recordCount - 1)).all (fun index =>
    let next := index + 1
    let group := bundle.order.recordGroup index
    let nextGroup := bundle.order.recordGroup next
    let packet := bundle.order.recordPacket index
    let nextPacket := bundle.order.recordPacket next
    let code := bundle.order.recordCode index
    let nextCode := bundle.order.recordCode next
    let sameKey := group = nextGroup ∧ packet = nextPacket
    decide (
      (if sameKey then
        bundle.order.recordPosition next =
            bundle.order.recordPosition index + 1 ∧
          (incidenceSide code < incidenceSide nextCode ∨
            (incidenceSide code = incidenceSide nextCode ∧
              slotForCode bundle.layout code <
                slotForCode bundle.layout nextCode))
      else
        bundle.order.recordPosition next = 0 ∧
          (group < nextGroup ∨ (group = nextGroup ∧ packet < nextPacket)))))

/-- Complete checked order contract over the imported source arrays. -/
def PacketTableOrderBundle.Valid (bundle : PacketTableOrderBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.groups.WellFormed ∧
    bundle.layout.Valid ∧
    bundle.order.WellFormed ∧
    bundle.groups.edgeCount = bundle.layout.owners.edgeCount ∧
    bundle.groups.radix = bundle.order.radix ∧
    bundle.layout.owners.packetCount = bundle.order.packetCount ∧
    bundle.groups.edgeCount = bundle.order.edgeCount ∧
    (bundle.order.recordCount = 0 ∨ bundle.order.recordPosition 0 = 0) ∧
    bundle.recordsMatch = true ∧
    bundle.transitionsMatch = true ∧
    bundle.order.codes.Nodup

/-- Executable complete order checker. -/
def PacketTableOrderBundle.valid (bundle : PacketTableOrderBundle) : Bool :=
  bundle.schema == 1 &&
    bundle.groups.wellFormed &&
    bundle.layout.valid &&
    bundle.order.wellFormed &&
    bundle.groups.edgeCount == bundle.layout.owners.edgeCount &&
    bundle.groups.radix == bundle.order.radix &&
    bundle.layout.owners.packetCount == bundle.order.packetCount &&
    bundle.groups.edgeCount == bundle.order.edgeCount &&
    decide (bundle.order.recordCount = 0 ∨ bundle.order.recordPosition 0 = 0) &&
    bundle.recordsMatch &&
    bundle.transitionsMatch &&
    decide bundle.order.codes.Nodup

/-- Executable order checking is exactly the named contract. -/
theorem PacketTableOrderBundle.valid_eq_true_iff
    (bundle : PacketTableOrderBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [PacketTableOrderBundle.valid, PacketTableOrderBundle.Valid,
    GroupAssignmentArtifact.wellFormed_eq_true_iff,
    PacketLayoutBundle.valid_eq_true_iff,
    PacketTableOrderArtifact.wellFormed_eq_true_iff, and_assoc]

/-- Joint native field order: schema and two prefix lengths followed by the
complete group, layout, and order projections. -/
def PacketTableOrderBundle.projectionValues
    (bundle : PacketTableOrderBundle) : List ℕ :=
  [bundle.schema, bundle.groups.projectionValues.length,
    bundle.layout.projectionValues.length] ++
      bundle.groups.projectionValues ++
      bundle.layout.projectionValues ++ bundle.order.projectionValues

/-- Parse, check, and align the three complete native components. -/
def parsePacketTableOrderBundle : List ℕ → Option PacketTableOrderBundle
  | schema :: groupLength :: layoutLength :: values => do
      let (groupValues, afterGroups) := values.splitAt groupLength
      let (layoutValues, orderValues) := afterGroups.splitAt layoutLength
      let groups ← parseGroupAssignmentArtifact groupValues
      let layout ← parsePacketLayoutBundle layoutValues
      let order ← parsePacketTableOrderArtifact orderValues
      let bundle : PacketTableOrderBundle := { schema, groups, layout, order }
      if bundle.valid then some bundle else none
  | _ => none

/-- Every valid order bundle survives the complete checked importer. -/
theorem parsePacketTableOrderBundle_projectionValues
    (bundle : PacketTableOrderBundle) (hvalid : bundle.Valid) :
    parsePacketTableOrderBundle bundle.projectionValues = some bundle := by
  rcases bundle with ⟨schema, groups, layout, order⟩
  rcases hvalid with
    ⟨hschema, hgroups, hlayout, horder, hedgesLayout, hradix,
      hpackets, hedgesOrder, hfirst, hrecords, htransitions, hnodup⟩
  dsimp only at hschema hgroups hlayout horder hedgesLayout hradix hpackets hedgesOrder hfirst hrecords htransitions hnodup ⊢
  subst schema
  have hrecord :
      ({ schema := 1, groups, layout, order } : PacketTableOrderBundle).Valid :=
    ⟨rfl, hgroups, hlayout, horder, hedgesLayout, hradix, hpackets,
      hedgesOrder, hfirst, hrecords, htransitions, hnodup⟩
  have hchecked :
      ({ schema := 1, groups, layout, order } : PacketTableOrderBundle).valid =
        true :=
    (PacketTableOrderBundle.valid_eq_true_iff _).mpr hrecord
  simp [parsePacketTableOrderBundle, PacketTableOrderBundle.projectionValues,
    parseGroupAssignmentArtifact_projectionValues groups hgroups,
    parsePacketLayoutBundle_projectionValues layout hlayout,
    parsePacketTableOrderArtifact_projectionValues order horder, hchecked]

/-- Every successful order parse satisfies source validity, alignment, exact
record matching, transitions, and nonduplicated endpoint codes. -/
theorem parsePacketTableOrderBundle_valid
    {values : List ℕ} {bundle : PacketTableOrderBundle}
    (hparse : parsePacketTableOrderBundle values = some bundle) : bundle.Valid := by
  unfold parsePacketTableOrderBundle at hparse
  split at hparse
  next schema groupLength layoutLength values =>
    rcases Option.bind_eq_some_iff.mp hparse with
      ⟨groups, hgroups, hafterGroups⟩
    rcases Option.bind_eq_some_iff.mp hafterGroups with
      ⟨layout, hlayout, hafterLayout⟩
    rcases Option.bind_eq_some_iff.mp hafterLayout with
      ⟨order, horder, hchecked⟩
    dsimp only at hchecked
    split at hchecked
    next hvalid =>
      have hbundle :
          ({ schema, groups, layout, order } : PacketTableOrderBundle) =
            bundle := Option.some.inj hchecked
      subst bundle
      exact (PacketTableOrderBundle.valid_eq_true_iff _).mp hvalid
    next => simp at hchecked
  next => simp at hparse

/-- Accepted order bundles contain no repeated endpoint incidence code. -/
theorem PacketTableOrderBundle.codes_nodup
    (bundle : PacketTableOrderBundle) (hvalid : bundle.Valid) :
    bundle.order.codes.Nodup := by
  rcases hvalid with ⟨_, _, _, _, _, _, _, _, _, _, _, hnodup⟩
  exact hnodup

end Curve25519PacketTableOrderArtifact
