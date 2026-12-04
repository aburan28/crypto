module

public import PacketAssignmentArtifact

@[expose] public section

/-!
# Native packet-slot layout artifact

This module imports the native slot coordinate of every parent edge and every
packet's padded length, then aligns them with the packet-owner artifact.  The
result supplies the exact `(packet, slot)` layout needed for a later packet
truth-table order refinement; it does not import those table values here.
-/

namespace Curve25519PacketLayoutArtifact

open Curve25519PacketAssignmentArtifact

/-- Canonical per-edge slot array and packet lengths. -/
structure PacketSlotArtifact where
  schema : ℕ
  packetCount : ℕ
  edgeCount : ℕ
  slotCount : ℕ
  lengthCount : ℕ
  slots : List ℕ
  packetLengths : List ℕ
  deriving DecidableEq, Inhabited, Repr

/-- Direct shape contract for the native slot projection. -/
def PacketSlotArtifact.WellFormed (artifact : PacketSlotArtifact) : Prop :=
  artifact.schema = 1 ∧
    0 < artifact.packetCount ∧
    artifact.slots.length = artifact.slotCount ∧
    artifact.slotCount = artifact.edgeCount ∧
    artifact.packetLengths.length = artifact.lengthCount ∧
    artifact.lengthCount = artifact.packetCount

/-- Executable shape checker. -/
def PacketSlotArtifact.wellFormed (artifact : PacketSlotArtifact) : Bool :=
  artifact.schema == 1 &&
    decide (0 < artifact.packetCount) &&
    artifact.slots.length == artifact.slotCount &&
    artifact.slotCount == artifact.edgeCount &&
    artifact.packetLengths.length == artifact.lengthCount &&
    artifact.lengthCount == artifact.packetCount

/-- Executable slot checking is exactly the named shape contract. -/
theorem PacketSlotArtifact.wellFormed_eq_true_iff
    (artifact : PacketSlotArtifact) :
    artifact.wellFormed = true ↔ artifact.WellFormed := by
  simp [PacketSlotArtifact.wellFormed, PacketSlotArtifact.WellFormed,
    and_assoc]

/-- Fixed native field order: five header values, per-edge slots, then packet
lengths in packet order. -/
def PacketSlotArtifact.projectionValues
    (artifact : PacketSlotArtifact) : List ℕ :=
  [artifact.schema, artifact.packetCount, artifact.edgeCount,
    artifact.slotCount, artifact.lengthCount] ++
      artifact.slots ++ artifact.packetLengths

/-- Split the flat projection after its declared per-edge slot count. -/
def parsePacketSlotArtifactUnchecked : List ℕ → Option PacketSlotArtifact
  | schema :: packetCount :: edgeCount :: slotCount :: lengthCount :: values =>
      let (slots, packetLengths) := values.splitAt slotCount
      some {
        schema, packetCount, edgeCount, slotCount, lengthCount,
        slots, packetLengths
      }
  | _ => none

/-- Parse and check exact slot and packet-length array shapes. -/
def parsePacketSlotArtifact (values : List ℕ) : Option PacketSlotArtifact := do
  let artifact ← parsePacketSlotArtifactUnchecked values
  if artifact.wellFormed then some artifact else none

/-- Canonical slot projections round-trip through the unchecked parser. -/
theorem parsePacketSlotArtifactUnchecked_projectionValues
    (artifact : PacketSlotArtifact)
    (hslots : artifact.slots.length = artifact.slotCount) :
    parsePacketSlotArtifactUnchecked artifact.projectionValues =
      some artifact := by
  simp [PacketSlotArtifact.projectionValues,
    parsePacketSlotArtifactUnchecked, hslots]

/-- Every well-formed canonical slot projection survives checked parsing. -/
theorem parsePacketSlotArtifact_projectionValues
    (artifact : PacketSlotArtifact) (hvalid : artifact.WellFormed) :
    parsePacketSlotArtifact artifact.projectionValues = some artifact := by
  unfold parsePacketSlotArtifact
  rw [parsePacketSlotArtifactUnchecked_projectionValues artifact hvalid.2.2.1]
  simp [PacketSlotArtifact.wellFormed_eq_true_iff, hvalid]

/-- Every successful parse satisfies the direct slot-array contract. -/
theorem parsePacketSlotArtifact_wellFormed
    {values : List ℕ} {artifact : PacketSlotArtifact}
    (hparse : parsePacketSlotArtifact values = some artifact) :
    artifact.WellFormed := by
  unfold parsePacketSlotArtifact at hparse
  rcases Option.bind_eq_some_iff.mp hparse with
    ⟨candidate, _, hchecked⟩
  split at hchecked
  next hvalid =>
    have hartifact : candidate = artifact := Option.some.inj hchecked
    subst candidate
    exact artifact.wellFormed_eq_true_iff.mp hvalid
  next => simp at hchecked

/-- Joint owner/slot artifact with an explicit owner-prefix length. -/
structure PacketLayoutBundle where
  schema : ℕ
  owners : PacketAssignmentArtifact
  slots : PacketSlotArtifact
  deriving DecidableEq, Inhabited, Repr

/-- Complete checked layout contract.  Besides common dimensions, every slot
is in range for its packet and all `(packet, slot)` positions are distinct. -/
def PacketLayoutBundle.Valid (bundle : PacketLayoutBundle) : Prop :=
  bundle.schema = 1 ∧
    bundle.owners.WellFormed ∧
    bundle.slots.WellFormed ∧
    bundle.owners.packetCount = bundle.slots.packetCount ∧
    bundle.owners.edgeCount = bundle.slots.edgeCount ∧
    (∀ edge ∈ List.range bundle.owners.edgeCount,
      bundle.slots.slots.getD edge 0 <
        bundle.slots.packetLengths.getD
          (bundle.owners.owners.getD edge 0) 0) ∧
    (bundle.owners.owners.zip bundle.slots.slots).Nodup

/-- Executable joint layout checker. -/
def PacketLayoutBundle.valid (bundle : PacketLayoutBundle) : Bool :=
  bundle.schema == 1 &&
    bundle.owners.wellFormed &&
    bundle.slots.wellFormed &&
    bundle.owners.packetCount == bundle.slots.packetCount &&
    bundle.owners.edgeCount == bundle.slots.edgeCount &&
    (List.range bundle.owners.edgeCount).all (fun edge =>
      decide (bundle.slots.slots.getD edge 0 <
        bundle.slots.packetLengths.getD
          (bundle.owners.owners.getD edge 0) 0)) &&
    decide (bundle.owners.owners.zip bundle.slots.slots).Nodup

/-- Executable layout checking is exactly the named contract. -/
theorem PacketLayoutBundle.valid_eq_true_iff (bundle : PacketLayoutBundle) :
    bundle.valid = true ↔ bundle.Valid := by
  simp [PacketLayoutBundle.valid, PacketLayoutBundle.Valid,
    PacketAssignmentArtifact.wellFormed_eq_true_iff,
    PacketSlotArtifact.wellFormed_eq_true_iff, List.all_eq_true, and_assoc]

/-- Joint native field order: schema and owner-prefix length followed by both
complete projections. -/
def PacketLayoutBundle.projectionValues (bundle : PacketLayoutBundle) : List ℕ :=
  [bundle.schema, bundle.owners.projectionValues.length] ++
    bundle.owners.projectionValues ++ bundle.slots.projectionValues

/-- Parse, check, and align both sides of the native layout projection. -/
def parsePacketLayoutBundle : List ℕ → Option PacketLayoutBundle
  | schema :: ownerLength :: values => do
      let (ownerValues, slotValues) := values.splitAt ownerLength
      let owners ← parsePacketAssignmentArtifact ownerValues
      let slots ← parsePacketSlotArtifact slotValues
      let bundle : PacketLayoutBundle := { schema, owners, slots }
      if bundle.valid then some bundle else none
  | _ => none

/-- Every valid layout survives the complete checked importer. -/
theorem parsePacketLayoutBundle_projectionValues
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid) :
    parsePacketLayoutBundle bundle.projectionValues = some bundle := by
  rcases bundle with ⟨schema, owners, slots⟩
  rcases hvalid with
    ⟨hschema, howners, hslots, hpackets, hedges, hbounds, hnodup⟩
  dsimp only at hschema howners hslots hpackets hedges hbounds hnodup ⊢
  subst schema
  have hrecord :
      ({ schema := 1, owners, slots } : PacketLayoutBundle).Valid :=
    ⟨rfl, howners, hslots, hpackets, hedges, hbounds, hnodup⟩
  have hchecked :
      ({ schema := 1, owners, slots } : PacketLayoutBundle).valid = true :=
    (PacketLayoutBundle.valid_eq_true_iff _).mpr hrecord
  simp [parsePacketLayoutBundle, PacketLayoutBundle.projectionValues,
    parsePacketAssignmentArtifact_projectionValues owners howners,
    parsePacketSlotArtifact_projectionValues slots hslots,
    hchecked]

/-- Every successful layout parse satisfies both source contracts, alignment,
slot bounds, and unique native positions. -/
theorem parsePacketLayoutBundle_valid
    {values : List ℕ} {bundle : PacketLayoutBundle}
    (hparse : parsePacketLayoutBundle values = some bundle) : bundle.Valid := by
  unfold parsePacketLayoutBundle at hparse
  split at hparse
  next schema ownerLength values =>
    rcases Option.bind_eq_some_iff.mp hparse with
      ⟨owners, howners, hafterOwners⟩
    rcases Option.bind_eq_some_iff.mp hafterOwners with
      ⟨slots, hslots, hchecked⟩
    dsimp only at hchecked
    split at hchecked
    next hvalid =>
      have hbundle : ({ schema, owners, slots } : PacketLayoutBundle) =
          bundle := Option.some.inj hchecked
      subst bundle
      exact (PacketLayoutBundle.valid_eq_true_iff _).mp hvalid
    next => simp at hchecked
  next => simp at hparse

/-- Packet length selected by the exact owner of one edge. -/
def PacketLayoutBundle.edgePacketLength
    (bundle : PacketLayoutBundle) (edge : Fin bundle.owners.edgeCount) : ℕ :=
  bundle.slots.packetLengths.getD
    (bundle.owners.owners.getD edge.val 0) 0

/-- Exact native slot of one edge, typed by its selected packet length. -/
def PacketLayoutBundle.edgeSlot
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid)
    (edge : Fin bundle.owners.edgeCount) : Fin (bundle.edgePacketLength edge) :=
  ⟨bundle.slots.slots.getD edge.val 0, by
    rcases hvalid with ⟨_, _, _, _, _, hbounds, _⟩
    exact hbounds edge.val (List.mem_range.mpr edge.isLt)⟩

/-- Typed slots retain the exact serialized slot value. -/
theorem PacketLayoutBundle.edgeSlot_val
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid)
    (edge : Fin bundle.owners.edgeCount) :
    (bundle.edgeSlot hvalid edge).val =
      bundle.slots.slots.getD edge.val 0 := by
  rfl

/-- Row and column incidences of one edge inherit the same native slot. -/
def PacketLayoutBundle.endpointSlot
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid)
    (incidence : Fin bundle.owners.edgeCount × Bool) :
    Fin (bundle.edgePacketLength incidence.1) :=
  bundle.edgeSlot hvalid incidence.1

/-- Both endpoint incidences of one edge have the same slot coordinate. -/
theorem PacketLayoutBundle.endpointSlot_pair
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid)
    (edge : Fin bundle.owners.edgeCount) :
    bundle.endpointSlot hvalid (edge, false) =
      bundle.endpointSlot hvalid (edge, true) := by
  rfl

/-- Accepted layouts contain no duplicate native `(packet, slot)` positions. -/
theorem PacketLayoutBundle.positions_nodup
    (bundle : PacketLayoutBundle) (hvalid : bundle.Valid) :
    (bundle.owners.owners.zip bundle.slots.slots).Nodup := by
  rcases hvalid with ⟨_, _, _, _, _, _, hnodup⟩
  exact hnodup

end Curve25519PacketLayoutArtifact
