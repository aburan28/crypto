import SignedChain
import ShiftedLines
import PairGeometry

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant SplitOrder InvariantForm IntervalTarget LiftMean LastCoordinate

variable {K : Type} [Field K] [DecidableEq K] {a b : K}

private theorem firstPosition (P : Slot → Bool → (primary a b).Point) (r : Slot → Bool)
    (first : r (.inl 0) = true) : anchored P further r = prefixPoint P r := by
  have inside : Sum.inl (0 : Fin 7) ∈ Finset.univ.erase finalSlot := by simp [finalSlot]
  rw [anchored, further, Finset.toList_toFinset, prefixPoint,
    ← Finset.add_sum_erase _ _ inside, first]

set_option maxRecDepth 8192 in
/-- Retain the sign choices through the resultant before identifying the
opposite choices. This preserves multiplicities when two outputs coincide. -/
theorem prefixProduct (P : Slot → Bool → (primary a b).Point) (y : Slot → K)
    (aff : ∀ j s, P j s ≠ 0) (coord : ∀ j, (xy (P j true)).1 = y j)
    (op : ∀ j s, P j (!s) = -P j s) (b0 : Slot → Bool) :
    ∃ (s : K) (u v : Fin 4096 → K),
      (chain a b (y (.inl 0)) (further.map y)).comp (C (y finalSlot) + X) =
        C s * ∏ i, (C (u i) + C (v i) * X) ∧
      ∀ b : Slot → Bool, (u (code (compareBits b0 b)).1, v (code (compareBits b0 b)).1) =
        linePair (y finalSlot) (prefixPoint P b) := by
  have start : pointX (P (.inl 0) true) = some (y (.inl 0)) := by
    rw [pointXSome _ (aff _ _), coord]
  have ext (j : Slot) (Q : (primary a b).Point) :
      ∃ c : K, stepFactor a b (y j) (pointX Q) = C c *
        (FixedResultant.factor (pointX (Q + P j true)) *
          FixedResultant.factor (pointX (Q + P j false))) := by
    rw [← coord, show P j false = -P j true from op j true]
    exact pointPair Q _ (aff j true)
  obtain ⟨r,anchor,cover,c,prod⟩ := signedChain a b y P pointX start ext further
    (Finset.nodup_toList _) (by simp [further]) 4096 (by rw [furtherLength]; decide)
  refine shiftedLines P op b0 r anchor cover _ ⟨c,?_⟩ _
  refine prod.trans (congrArg (C c * ·) (Finset.prod_congr rfl fun i _ => ?_))
  rw [firstPosition P (r i) (anchor i)]

variable {p h : ℕ} [Fact p.Prime]

set_option maxRecDepth 8192 in
/-- The polynomial from the fixed-degree construction has the prescribed
factor for every representative and every reference orientation. -/
theorem rootIdentity (A B : ZMod p) (t : Slot → interval p h) :
    FixedResultant.Matches A B t := by
  intro L field dec φ U V ua vb b0 r P aff coord
  let y := fun j => φ (C (t j).val * X)
  have hx (j) : (xy (P j true)).1 = y j := congrArg Prod.fst (coord j true)
  have op (j s) : P j (!s) = -P j s := by
    refine opposite _ _ (aff j _) (aff j _) ?_ ?_
    · rw [coord, coord]
    · rw [coord, coord]
      cases s <;> simp
  rw [concrete, labelForm, map_comp, chainMap, Polynomial.map_add, map_C, map_X, ua, vb,
    List.map_map, List.map_map]
  exact prefixProduct P y aff hx op b0

end SignedExtension
#print axioms SignedExtension.prefixProduct
#print axioms SignedExtension.rootIdentity
