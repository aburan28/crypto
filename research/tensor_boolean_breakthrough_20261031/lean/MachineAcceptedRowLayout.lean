import MachineHistoryPositions
import MachineAcceptedRelationCollection

/-!
# Physical accepted-position order refines the abstract round row order

The abstract `L116.algSpec` numbers relation rows by accepted-draw order through
`posAlg`.  The physical history command writes accepted draw indices into an
array using the same order and a one-based representation.  This module proves
their exact equality under the serialized-history refinement hypotheses.
-/

namespace TensorBoundaryBounds

open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
open ECDLP.L116

/-- Under abstract round acceptance, physical accepted-position slot
`rowIdx r + 1` contains exactly the one-based draw index of `posAlg r`. -/
theorem historyPositions_posAlg_slot
    (B n source input payload output flags positions k : ℕ)
    {Nd s : ℕ} [NeZero Nd]
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload)
    (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload)
    (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (history : List (MachineDecompositionAnswer n))
    (offset : ℕ → ℕ)
    (hhistory : history.length = Nd)
    (hwidth : st.sc 0 = Nat.size B + 1) (hb : st.sc 2 = 2 * B)
    (hn : st.sc 3 = n + 1)
    (hcount : st.ar source 0 = Nd) (hstart : offset 0 = 1)
    (hoff : ∀ j < Nd, offset (j + 1) = offset j +
      ((encodeParsedMachineOutput (history[j]?.getD none)).length + 1))
    (hlen : ∀ j < Nd, st.ar source (offset j) =
      (encodeParsedMachineOutput (history[j]?.getD none)).length)
    (hbits : ∀ j < Nd, ∀ b
      (h : b < (encodeParsedMachineOutput (history[j]?.getD none)).length),
      decide (st.ar source (offset j + (b + 1)) ≠ 0) =
        (encodeParsedMachineOutput (history[j]?.getD none))[b])
    (hA : AccAlg (f := 2 * B) (s := s) (Nd := Nd)
      (machineAnswerDecoder B n) history)
    (r : Fin (2 * B) ⊕ Fin s) :
    (Cmd.run (historyPositions source input payload output flags positions k) st).1.ar
        positions (rowIdx r + 1) =
      (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r).val + 1 := by
  let dec := machineAnswerDecoder B n
  let answers : ℕ → MachineDecompositionAnswer n :=
    fun j => history[j]?.getD none
  let i := (posAlg (Nd := Nd) dec history r).val
  have hi : i < Nd := (posAlg (Nd := Nd) dec history r).isLt
  have hiHistory : i < history.length := by
    rw [hhistory]
    exact hi
  have haccepted : (dec (answers i)).isSome = true := by
    have h := posAlg_acc dec history hA r
    change (history[i]?.bind dec).isSome = true at h
    rw [List.getElem?_eq_getElem hiHistory] at h
    simpa only [answers, List.getElem?_eq_getElem hiHistory,
      Option.bind_some, Option.getD_some] using h
  have heq : ∀ j < i,
      ((dec (answers j)).isSome = true ↔ accD dec history j) := by
    intro j hj
    have hjHistory : j < history.length := lt_trans hj hiHistory
    simp only [accD, answers, List.getElem?_eq_getElem hjHistory,
      Option.bind_some, Option.getD_some]
  have hcountEq :
      Nat.count (fun j => (dec (answers j)).isSome = true) i =
        Nat.count (accD dec history) i :=
    le_antisymm
      (Nat.count_mono_left fun j hj => (heq j hj).mp)
      (Nat.count_mono_left fun j hj => (heq j hj).mpr)
  have hselected := historyPositions_selected B n source input payload output
    flags positions k Nd hpos hsi hsp hso hsf hip hpo hfi hfp hfo hk hv st
    answers offset hwidth hb hn hcount hstart hoff hlen hbits i hi haccepted
  have htake := nColl_take dec history i (by
    rw [hhistory]
    exact Nat.le_of_lt hi)
  have hrow := nColl_pos dec history hA r
  change (Cmd.run
    (historyPositions source input payload output flags positions k) st).1.ar
      positions (Nat.count (fun j => (dec (answers j)).isSome = true) i + 1) =
    i + 1 at hselected
  rw [hcountEq, ← htake, hrow] at hselected
  exact hselected

/-- Decode a factor-base row through a physical one-based accepted-position
slot. Out-of-range memory contents decode through the same explicit defaults as
the abstract row decoder. -/
def physicalAcceptedRow
    (B n positions : ℕ) (st : St)
    (history : List (MachineDecompositionAnswer n))
    (t0 : Fin (n + 1) → Fin (2 * B)) {s : ℕ}
    (r : Fin (2 * B) ⊕ Fin s) : Fin (n + 1) → Fin (2 * B) :=
  let draw := st.ar positions (rowIdx r + 1) - 1
  (machineAnswerDecoder B n (history[draw]?.getD none)).getD t0

/-- Once the physical slot equality is known, physical decoding is exactly the
`rowDec` used by `L116.algSpec`. -/
theorem physicalAcceptedRow_eq_rowDec
    (B n positions : ℕ) {Nd s : ℕ} [NeZero Nd]
    (st : St) (history : List (MachineDecompositionAnswer n))
    (hhistory : history.length = Nd)
    (t0 : Fin (n + 1) → Fin (2 * B))
    (r : Fin (2 * B) ⊕ Fin s)
    (hslot : st.ar positions (rowIdx r + 1) =
      (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r).val + 1) :
    physicalAcceptedRow B n positions st history t0 r =
      rowDec (machineAnswerDecoder B n) t0 history
        (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r) := by
  let i := (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r).val
  have hi : i < history.length := by
    rw [hhistory]
    exact (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r).isLt
  unfold physicalAcceptedRow rowDec
  rw [hslot]
  simp only [Nat.add_sub_cancel]
  change (machineAnswerDecoder B n (history[i]?.getD none)).getD t0 =
    ((history[i]?).bind (machineAnswerDecoder B n)).getD t0
  rw [List.getElem?_eq_getElem hi]
  rfl

/-- Physical matrices read rows from consecutive accepted-position slots. -/
def physicalAcceptedTtop
    (B n positions : ℕ) (st : St)
    (history : List (MachineDecompositionAnswer n))
    (t0 : Fin (n + 1) → Fin (2 * B)) :
    Matrix (Fin (2 * B)) (Fin (2 * B)) Int :=
  fun i F => ECDLP.L114.multRow
    (physicalAcceptedRow B n positions st history t0 (s := 0) (Sum.inl i)) F

def physicalAcceptedRint
    (B n positions : ℕ) (st : St)
    (history : List (MachineDecompositionAnswer n))
    (t0 : Fin (n + 1) → Fin (2 * B)) (s : ℕ) :
    Matrix (Fin s) (Fin (2 * B)) Int :=
  fun j F => ECDLP.L114.multRow
    (physicalAcceptedRow B n positions st history t0 (Sum.inr j)) F

/-- Exact physical-to-abstract matrix layout.  This theorem consumes only the
slot refinement; `historyPositions_posAlg_slot` supplies that refinement from
the actual serialized history command and `AccAlg`. -/
theorem physicalAcceptedMatrices_eq_algSpec
    {G : Type*} [AddCommGroup G]
    {N Nd s : ℕ} [NeZero N] [NeZero Nd]
    (B n positions : ℕ) (st : St)
    (history : List (MachineDecompositionAnswer n))
    (hhistory : history.length = Nd)
    (V : Fin 4 → G) (hN : ∀ g : G, N • g = 0)
    (FB : Fin (2 * B) → G)
    (Orc : List (MachineDecompositionAnswer n) → G →
      MachineDecompositionAnswer n)
    (t0 : Fin (n + 1) → Fin (2 * B))
    (hOrc : ∀ (h : List (MachineDecompositionAnswer n)) (R : G)
      (t : Fin (n + 1) → Fin (2 * B)),
      machineAnswerDecoder B n (Orc h R) = some t → ∑ j, FB (t j) = R)
    (hslot : ∀ r : Fin (2 * B) ⊕ Fin s,
      st.ar positions (rowIdx r + 1) =
        (posAlg (Nd := Nd) (machineAnswerDecoder B n) history r).val + 1) :
    physicalAcceptedTtop B n positions st history t0 =
        (algSpec (N := N) (s := s) (Nd := Nd) V hN FB Orc
          (machineAnswerDecoder B n) t0 hOrc).Ttop history ∧
      physicalAcceptedRint B n positions st history t0 s =
        (algSpec (N := N) (s := s) (Nd := Nd) V hN FB Orc
          (machineAnswerDecoder B n) t0 hOrc).Rint history := by
  constructor
  · ext i F
    change ECDLP.L114.multRow
      (physicalAcceptedRow B n positions st history t0 (s := 0) (Sum.inl i)) F =
      ECDLP.L114.multRow
        (rowDec (machineAnswerDecoder B n) t0 history
          (posAlg (Nd := Nd) (machineAnswerDecoder B n) history
            (Sum.inl i : Fin (2 * B) ⊕ Fin s))) F
    have hrow := physicalAcceptedRow_eq_rowDec B n positions st history
      hhistory t0 (Sum.inl i : Fin (2 * B) ⊕ Fin s) (hslot (Sum.inl i))
    simpa only [physicalAcceptedRow, rowIdx] using
      congrArg (fun decoded => ECDLP.L114.multRow decoded F) hrow
  · ext j F
    change ECDLP.L114.multRow
      (physicalAcceptedRow B n positions st history t0 (Sum.inr j)) F =
      ECDLP.L114.multRow
        (rowDec (machineAnswerDecoder B n) t0 history
          (posAlg (Nd := Nd) (machineAnswerDecoder B n) history
            (Sum.inr j : Fin (2 * B) ⊕ Fin s))) F
    have hrow := physicalAcceptedRow_eq_rowDec B n positions st history
      hhistory t0 (Sum.inr j : Fin (2 * B) ⊕ Fin s) (hslot (Sum.inr j))
    exact congrArg (fun decoded => ECDLP.L114.multRow decoded F) hrow

/-- Serialized physical history plus `AccAlg` directly refine to the exact
`Ttop`/`Rint` matrices of `L116.algSpec`.  Thus collection order and row layout
are discharged here; no rank or certificate-success statement is used. -/
theorem historyPositions_matrices_eq_algSpec
    {G : Type*} [AddCommGroup G]
    {N Nd s : ℕ} [NeZero N] [NeZero Nd]
    (B n source input payload output flags positions k : ℕ)
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload)
    (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload)
    (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (history : List (MachineDecompositionAnswer n))
    (offset : ℕ → ℕ)
    (hhistory : history.length = Nd)
    (hwidth : st.sc 0 = Nat.size B + 1) (hb : st.sc 2 = 2 * B)
    (hn : st.sc 3 = n + 1)
    (hcount : st.ar source 0 = Nd) (hstart : offset 0 = 1)
    (hoff : ∀ j < Nd, offset (j + 1) = offset j +
      ((encodeParsedMachineOutput (history[j]?.getD none)).length + 1))
    (hlen : ∀ j < Nd, st.ar source (offset j) =
      (encodeParsedMachineOutput (history[j]?.getD none)).length)
    (hbits : ∀ j < Nd, ∀ b
      (h : b < (encodeParsedMachineOutput (history[j]?.getD none)).length),
      decide (st.ar source (offset j + (b + 1)) ≠ 0) =
        (encodeParsedMachineOutput (history[j]?.getD none))[b])
    (hA : AccAlg (f := 2 * B) (s := s) (Nd := Nd)
      (machineAnswerDecoder B n) history)
    (V : Fin 4 → G) (hN : ∀ g : G, N • g = 0)
    (FB : Fin (2 * B) → G)
    (Orc : List (MachineDecompositionAnswer n) → G →
      MachineDecompositionAnswer n)
    (t0 : Fin (n + 1) → Fin (2 * B))
    (hOrc : ∀ (h : List (MachineDecompositionAnswer n)) (R : G)
      (t : Fin (n + 1) → Fin (2 * B)),
      machineAnswerDecoder B n (Orc h R) = some t → ∑ j, FB (t j) = R) :
    let final := (Cmd.run
      (historyPositions source input payload output flags positions k) st).1
    physicalAcceptedTtop B n positions final history t0 =
        (algSpec (N := N) (s := s) (Nd := Nd) V hN FB Orc
          (machineAnswerDecoder B n) t0 hOrc).Ttop history ∧
      physicalAcceptedRint B n positions final history t0 s =
        (algSpec (N := N) (s := s) (Nd := Nd) V hN FB Orc
          (machineAnswerDecoder B n) t0 hOrc).Rint history := by
  dsimp only
  apply physicalAcceptedMatrices_eq_algSpec B n positions
    (Cmd.run (historyPositions source input payload output flags positions k) st).1
    history hhistory V hN FB Orc t0 hOrc
  intro r
  exact historyPositions_posAlg_slot B n source input payload output flags
    positions k hpos hsi hsp hso hsf hip hpo hfi hfp hfo hk hv st history
    offset hhistory hwidth hb hn hcount hstart hoff hlen hbits hA r

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.historyPositions_posAlg_slot
#print axioms TensorBoundaryBounds.physicalAcceptedMatrices_eq_algSpec
#print axioms TensorBoundaryBounds.historyPositions_matrices_eq_algSpec
