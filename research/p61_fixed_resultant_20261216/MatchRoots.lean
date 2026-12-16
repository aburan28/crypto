import StablePrefix

noncomputable section
namespace FixedResultant
open Polynomial SplitOrder InvariantForm IntervalTarget LiftMean LastCoordinate WordEnergy.Family

/-- After choosing the first slot, exactly twelve further positions remain.
Erase positions before reading labels, so repeated labels retain their multiplicity. -/
def further : List Slot :=
  ((Finset.univ.erase finalSlot).erase (Sum.inl 0)).toList

theorem furtherLength : further.length = 12 := by
  rw [further, Finset.length_toList, Finset.card_erase_of_mem (by simp [finalSlot]),
    Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
    Fintype.card_sum, Fintype.card_fin]

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

def concrete (A B : ZMod p) (t : Slot → interval p h) : Polynomial (ZMod p)[X] :=
  (labelForm A B (t (.inl 0)).val (further.map fun j => (t j).val)).comp
    (C (C (t finalSlot).val * X) + X)

/-- Only root identification, including multiplicities. No bidegree or
nonvanishing hypotheses are part of this predicate. -/
def Matches (A B : ZMod p) (t : Slot → interval p h) : Prop :=
  ∀ (L : Type) [Field L] [DecidableEq L] (φ : (ZMod p)[X] →+* L)
    (U V : L), φ (C A) = U → φ (C B) = V →
    ∀ (b0 : Slot → Bool) (r : Slot → L) (P : Slot → Bool → (primary U V).Point),
    (∀ j b, P j b ≠ 0) →
    (∀ j b, xy (P j b) = (φ (C (t j).val * X), if b then r j else -r j)) →
    ∃ (s : L) (u v : Fin 4096 → L),
      (concrete A B t).map φ = C s * ∏ i, (C (u i) + C (v i) * X) ∧
      ∀ b : Slot → Bool, (u (code (compareBits b0 b)).1, v (code (compareBits b0 b)).1) =
        linePair (φ (C (t finalSlot).val * X)) (prefixPoint P b)

variable [(primary A B).IsElliptic] (c : Inputs h A B) (i : Labels (interval p h))

include c in
theorem intervalBound (matchRoots : Matches A B (labelsAt i)) :
    c.family.projected i ≤ 114688 := by
  have four : (4 : ZMod p) ≠ 0 := by
    have big := c.large
    have val := ZMod.val_natCast_of_lt (n := p) (a := 4) (by omega)
    intro eq
    norm_num at val
    rw [eq, ZMod.val_zero] at val
    contradiction
  let t := labelsAt i
  obtain ⟨f,eq,ne⟩ := stablePrefix A B (t (.inl 0)).val four
    (further.map fun j => (t j).val) (by rw [List.length_map, furtherLength])
  suffices law : Law A B t (shift (t finalSlot).val f.entries) from
    (SplitOrder.bound c i f law).2
  intro L field dec φ U V ua vb b0 r P affine coord
  obtain ⟨s,u,v,prod,geom⟩ := matchRoots L φ U V ua vb b0 r P affine coord
  refine ⟨⟨ne L φ _, s, u, v, ?_, geom⟩⟩
  rw [eq]
  exact prod

end FixedResultant
#print axioms FixedResultant.furtherLength
#print axioms FixedResultant.intervalBound
