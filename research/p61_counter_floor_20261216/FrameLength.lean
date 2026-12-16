import Frames
import ECDLPv2.L132_Final

namespace CounterFloor
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L71 ECDLP.L76 ECDLP.L77 ECDLP.L78 ECDLP.L92
open Factoring.Aux.Copied.PLib

/-- The least seventh-power bound is 421. Each of the seven positions
therefore has nine magnitude bits and one sign bit. -/
theorem lengthSeven (a b x y : ℕ) (π : List Bool) :
    nlen 7 (CostBridge.modulus,a,b,x,y,π) = 70 := by
  let S := {B : ℕ | CostBridge.modulus ≤ B^7}
  have high : 421 ∈ S := by change CostBridge.modulus ≤ 421^7; decide
  have low : 420^7 < CostBridge.modulus := by decide
  have least : sInf S = 421 := by
    refine le_antisymm (Nat.sInf_le high) ?_
    have mem : CostBridge.modulus ≤ (sInf S)^7 := Nat.sInf_mem ⟨421,high⟩
    by_contra! short
    exact low.not_ge (mem.trans (Nat.pow_le_pow_left (show sInf S ≤ 420 by omega) 7))
  change 7 * (Nat.size (sInf S) + 1) = 70
  rw [least]
  decide

private theorem passed {m : ℕ} {c : Cmd} {T : ℕ → ℕ} (test : LSpec m c T)
    (i : Inst) (st : St) (π : List Bool) (conf : Conf i π st) (ok : okInst m i π)
    (g : Gx i) (bound : π.length ≤ nlen m i) :
    (CostBridge.next c st).sc 3 ≠ 0 ∧ Conf i π (CostBridge.next c st) := by
  have flag := (test.spec i st π conf ok g).1
  rw [ite_eq_left bound] at flag
  obtain ⟨h0, hA, h2, bits⟩ := conf
  refine ⟨flag.trans_ne one_ne_zero, (test.keep.sc st 0 (by decide) (by decide)).trans h0,
    (test.keep.ar st 0 (by decide)).trans hA,
    (test.keep.sc st 2 (by decide) (by decide)).trans h2, ?_⟩
  intro j hj
  exact (congrFun (test.keep.ar st 1 (by decide)) j).trans (bits j hj)

private theorem readSeq (a b : Cmd) (s : St) (S : ℕ) :
    (unshift S (Cmd.run (.seq a b) s).1).sc 0 =
      (CostBridge.next b (CostBridge.next a s)).sc S := by
  rw [Cmd.run_seq, unshift_sc]
  rfl

private theorem frameBase (r S : ℕ) (hS : 1400 ≤ S) (i : Inst) (π : List Bool)
    (s : St) (conf : Conf i π s) (good : Good (r+1) i π) :
    (CostBridge.next (frameW' S) (CostBridge.next (checkC (r+1)) s)).sc S =
      (redInp i π).len := by
  have eq := (pre_frame' r S hS i π s conf good).1.1.1
  rw [readSeq] at eq
  exact eq

/-- On a valid input the length test preserves the configuration and sets
a nonzero flag. The frame stores the reduced input length at its base. -/
theorem frameLength (a b x y : ℕ) (π : List Bool) (st : St)
    (g : Gx (CostBridge.modulus,a,b,x,y,π)) (len : π.length ≤ 70)
    (conf : Conf (CostBridge.modulus,a,b,x,y,π) π st) :
    let s := CostBridge.next (lenCmd 7) st
    s.sc 3 ≠ 0 ∧
      (CostBridge.next (frameW' 1400) (CostBridge.next (checkC 7) s)).sc 1400 =
        CostBridge.lengthAt a b x y π := by
  dsimp only
  let i : Inst := (CostBridge.modulus,a,b,x,y,π)
  have ok : okInst 7 i π := ⟨List.prefix_refl _, le_max_right _ _⟩
  have bound : π.length ≤ nlen 7 i := len.trans_eq (lengthSeven a b x y π).symm
  obtain ⟨flag, saved⟩ := passed (lspec_len 7 (by decide)) i st π conf ok g bound
  have good := (good_iff 7 i π).mpr ⟨g,bound⟩
  have ready := frameBase 6 1400 le_rfl i π _ saved good
  rw [show 6 + 1 = (7 : ℕ) by rfl] at ready
  exact ⟨flag, ready⟩

end CounterFloor
#print axioms CounterFloor.lengthSeven
#print axioms CounterFloor.frameLength
