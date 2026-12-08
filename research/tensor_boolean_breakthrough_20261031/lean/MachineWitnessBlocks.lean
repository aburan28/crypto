import MachineLabelParserCost

/-! Exact framing and indexed-block contracts for the existing witness decoder. Existence proofs here are semantic and carry no execution-cost claim. -/

namespace TensorBoundaryBounds
theorem decodeCanonicalLabel_some_length (B width : ℕ) (bits : List Bool)
    (label : Fin (2*B)) (h : decodeCanonicalLabel B width bits = some label) :
    bits.length = width+1 := by
  by_contra hn
  simp [decodeCanonicalLabel, decodePointChunk, hn] at h

theorem decodeMachineLabels_some_lengths (B width arity : ℕ) (bits : List Bool)
    (labels : List (Fin (2*B)))
    (h : decodeMachineLabels B width arity bits = some labels) :
    bits.length = arity*(width+1) ∧ labels.length = arity := by
  induction arity generalizing bits labels with
  | zero =>
    simp only [decodeMachineLabels] at h
    split at h
    · simp_all
    · contradiction
  | succ arity ih =>
    cases hf : decodeCanonicalLabel B width (bits.take (width+1)) with
    | none => simp [decodeMachineLabels, hf] at h
    | some first =>
      cases hr : decodeMachineLabels B width arity (bits.drop (width+1)) with
      | none => simp [decodeMachineLabels, hf, hr] at h
      | some rest =>
        have hl := decodeCanonicalLabel_some_length B width _ first hf
        have ht := ih _ rest hr
        simp only [List.length_take, List.length_drop] at hl ht
        have he : labels = first :: rest := by simpa [decodeMachineLabels, hf, hr] using h.symm
        rw [he, List.length_cons, Nat.succ_mul]
        omega
end TensorBoundaryBounds

namespace TensorBoundaryBounds
theorem decodeMachineLabels_some_block (B width arity : ℕ) (bits : List Bool)
    (labels : List (Fin (2*B)))
    (h : decodeMachineLabels B width arity bits = some labels)
    (i : ℕ) (hi : i < arity) :
    decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1)) = labels[i]? := by
  induction arity generalizing bits labels i with
  | zero => omega
  | succ arity ih =>
    cases hf : decodeCanonicalLabel B width (bits.take (width+1)) with
    | none => simp [decodeMachineLabels, hf] at h
    | some first =>
      cases hr : decodeMachineLabels B width arity (bits.drop (width+1)) with
      | none => simp [decodeMachineLabels, hf, hr] at h
      | some rest =>
        have he : labels = first :: rest := by simpa [decodeMachineLabels, hf, hr] using h.symm
        rw [he]
        cases i with
        | zero => simpa using hf
        | succ i =>
          have hb := ih _ rest hr i (by omega)
          simpa [List.drop_drop, Nat.succ_mul, Nat.add_comm] using hb
end TensorBoundaryBounds

namespace TensorBoundaryBounds
theorem decodeMachineLabels_of_blocks (B width arity : ℕ) (bits : List Bool)
    (labels : List (Fin (2*B)))
    (hlen : bits.length = arity*(width+1)) (hlabels : labels.length = arity)
    (hblocks : ∀ i < arity,
      decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1)) = labels[i]?) :
    decodeMachineLabels B width arity bits = some labels := by
  induction arity generalizing bits labels with
  | zero =>
    have hb : bits = [] := by simpa using hlen
    have hl : labels = [] := by simpa using hlabels
    subst bits; subst labels
    rfl
  | succ arity ih =>
    cases labels with
    | nil => simp at hlabels
    | cons first rest =>
      have hf : decodeCanonicalLabel B width (bits.take (width+1)) = some first := by
        simpa using hblocks 0 (by omega)
      have hr : decodeMachineLabels B width arity (bits.drop (width+1)) = some rest := by
        apply ih
        · simp only [List.length_drop, hlen, Nat.succ_mul]
          omega
        · simpa using hlabels
        · intro i hi
          simpa [List.drop_drop, Nat.succ_mul, Nat.add_comm] using hblocks (i+1) (by omega)
      simp [decodeMachineLabels, hf, hr]

theorem decodeMachineLabels_iff_blocks (B width arity : ℕ) (bits : List Bool)
    (labels : List (Fin (2*B))) :
    decodeMachineLabels B width arity bits = some labels ↔
      bits.length = arity*(width+1) ∧ labels.length = arity ∧
      ∀ i < arity,
        decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1)) = labels[i]? := by
  constructor
  · intro h
    have hl := decodeMachineLabels_some_lengths B width arity bits labels h
    exact ⟨hl.1,hl.2,decodeMachineLabels_some_block B width arity bits labels h⟩
  · rintro ⟨hl,hn,hb⟩
    exact decodeMachineLabels_of_blocks B width arity bits labels hl hn hb
end TensorBoundaryBounds
namespace TensorBoundaryBounds
theorem decodeMachineLabels_exists_iff (B width arity : ℕ) (bits : List Bool) :
    (∃ labels, decodeMachineLabels B width arity bits = some labels) ↔
      bits.length = arity*(width+1) ∧ ∀ i < arity, ∃ label,
        decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1)) = some label := by
  classical
  constructor
  · rintro ⟨labels, h⟩
    have hl := decodeMachineLabels_some_lengths B width arity bits labels h
    refine ⟨hl.1, ?_⟩
    intro i hi
    have hi' : i < labels.length := by omega
    refine ⟨labels[i], ?_⟩
    rw [decodeMachineLabels_some_block B width arity bits labels h i hi]
    simp [hi']
  · rintro ⟨hlen, hb⟩
    let f : Fin arity → Fin (2*B) := fun i => Classical.choose (hb i i.isLt)
    refine ⟨List.ofFn f, decodeMachineLabels_of_blocks B width arity bits (List.ofFn f)
      hlen (List.length_ofFn) ?_⟩
    intro i hi
    simpa [f, hi] using Classical.choose_spec (hb i hi)
end TensorBoundaryBounds
