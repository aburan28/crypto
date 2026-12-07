import MachineHistoryProducerLoop

open ECDLP.L61
open scoped BigOperators

namespace Factoring.Aux.Copied.PLib
def produceHistory (m stream stage history k l h : ℕ) (c : Cmd) : Cmd :=
  .seq (.setK (l+9) 0) (.seq (.rd (l+8) stream (l+9) 0)
    (.seq (.setK (l+2) 1) (.seq (.setK (k+2) 1)
      (.seq (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c))
        (.wr history (l+9) 0 (l+8))))))
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem produceHistory_run (m stream stage history k l h : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history) (hs : stage ≠ 0)
    (hss : stream ≠ stage) (hs0 : stream ≠ 0) (hsh : stream ≠ history)
    (ha : (drvZ m c).narrs ≤ stream) (hv : (drvZ m c).nvars ≤ l+2)
    (hl9 : 9 ≤ l+2) (hkl : k+7 ≤ l) (hlh : l+9 < h)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    let t := (((st.setSc (l+9) 0).setSc (l+8) (st.ar stream 0)).setSc (l+2) 1).setSc (k+2) 1
    let result := Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) t
    Cmd.run (produceHistory m stream stage history k l h c) st =
      (result.1.setAr history 0 (st.ar stream 0), result.2+10) := by
  let t := (((st.setSc (l+9) 0).setSc (l+8) (st.ar stream 0)).setSc (l+2) 1).setSc (k+2) 1
  have ht : ∀ j, t.ar 0 0 < j → t.ar 0 j = 0 := htail
  have h8 := historyProducerLoop_high_frame m stream stage history k l h (l+8) c
    hk hne hh hs hss hs0 hsh ha hv hl9 hkl (by omega) (by omega) (by omega) t ht
  have h9 := historyProducerLoop_high_frame m stream stage history k l h (l+9) c
    hk hne hh hs hss hs0 hsh ha hv hl9 hkl (by omega) (by omega) hlh t ht
  have t8 : t.sc (l+8) = st.ar stream 0 := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have t9 : t.sc (l+9) = 0 := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  simp only [produceHistory, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd,
    St.setSc_sc, St.setSc_ar, Function.update_self, Nat.add_zero, Cmd.run_wr]
  change ((Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) t).1.setAr
      history ((Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) t).1.sc (l+9)+0)
        ((Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) t).1.sc (l+8)),
      1+(1+(1+(1+((Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) t).2+1+1)+1)+1)+1)+1) = _
  rw [h8,h9,t8,t9]
  simp only [Nat.zero_add, Nat.add_assoc]
  simp only [t]
  congr 1; omega
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem produceHistory_cost (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+9 < h)
    (st : St) (ino : ℕ → ℕ)
    (hcount : st.ar stream 0 = N) (hstart : ino 0 = 1)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) :
    (Cmd.run (produceHistory (n+1) stream stage history k l h c) st).2 ≤
      (∑ j ∈ Finset.range N,
        (14*((encB (xs j)).length+1)+
          6*((if j=0 then st.ar 0 0 else (encB (xs (j-1))).length)+1)+
          11*(encB (xs j)).length+62+
          (drvBound (n+1) (encB (xs j)).length (T j)+
            14*((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1)+40)+1))+11 := by
  let t := (((st.setSc (l+9) 0).setSc (l+8) (st.ar stream 0)).setSc (l+2) 1).setSc (k+2) 1
  have hb : t.sc (l+8) = N := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have hr : t.sc (l+2) = ino 0 := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have hc := historyProducerLoop_cost n stream stage history k l h N c xs T hkeep ho
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl (by omega)
    t ino hb hr htail hin hlen hbits
  rw [produceHistory_run (n+1) stream stage history k l h c hkeep hne (Ne.symm hh0) hs0
    hss hstream0 hstreamh has (by omega) (by omega) hkl hlh st htail]
  change (Cmd.run (.loop (l+8) (l+7) (stagedRecord (n+1) stream stage history k l h c)) t).2+10 ≤ _
  simpa only [t, St.setSc_ar, Nat.add_assoc] using Nat.add_le_add_right hc 10
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem produceHistory_output (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+9 < h)
    (st : St) (ino outo : ℕ → ℕ)
    (hcount : st.ar stream 0 = N) (hstart : ino 0 = 1)
    (hostart : outo 0 = 1)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hout : ∀ j < N, outo (j+1) = outo j +
      ((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) :
    let final := (Cmd.run (produceHistory (n+1) stream stage history k l h c) st).1
    final.ar history 0 = N ∧ final.sc (l+2) = ino N ∧ final.sc (k+2) = outo N ∧
    final.ar stream = st.ar stream ∧
    (∀ b, final.ar 0 0 < b → final.ar 0 b = 0) ∧
    (∀ i < N, final.ar history (outo i) =
      (encodeParsedMachineOutput (parsedLexLeast n (xs i))).length ∧
      ∀ b (hb : b < (encodeParsedMachineOutput (parsedLexLeast n (xs i))).length),
        decide (final.ar history (outo i+(b+1)) ≠ 0) =
          (encodeParsedMachineOutput (parsedLexLeast n (xs i)))[b]) := by
  let t := (((st.setSc (l+9) 0).setSc (l+8) (st.ar stream 0)).setSc (l+2) 1).setSc (k+2) 1
  have hb : t.sc (l+8) = N := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have hr : t.sc (l+2) = ino 0 := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have hw : t.sc (k+2) = outo 0 := by
    simp only [t, St.setSc_sc, Function.update_apply]
    split_ifs <;> omega
  have hp := historyProducerLoop_output n stream stage history k l h N c xs T hkeep ho
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl (by omega)
    t ino outo hb hr hw htail hin hout hlen hbits
  have hpos : ∀ i < N, 0 < outo i := by
    intro i hi
    by_cases hi0 : i=0
    · simpa only [hi0,hostart] using (show 0<1 by omega)
    · have hh := Nat.record_cell_lt_later_offset outo
        (fun u => (encodeParsedMachineOutput (parsedLexLeast n (xs u))).length) N 0 i 0
        hout (by omega) (by omega) (Nat.zero_le _)
      omega
  rw [produceHistory_run (n+1) stream stage history k l h c hkeep hne (Ne.symm hh0) hs0
    hss hstream0 hstreamh has (by omega) (by omega) hkl hlh st htail]
  simp only [St.setAr_sc, St.setAr_ar, Function.update_self]
  refine ⟨hcount,hp.1,hp.2.1,?_,?_,?_⟩
  · simpa only [t, Function.update_of_ne hstreamh, St.setSc_ar] using hp.2.2.1
  · simpa only [Function.update_of_ne (Ne.symm hh0)] using hp.2.2.2.1
  · intro i hi
    have hrec := hp.2.2.2.2 i hi
    refine ⟨?_,?_⟩
    · simpa only [Function.update_of_ne (show outo i ≠ 0 by have := hpos i hi; omega)] using hrec.1
    · intro b hb
      simpa only [Function.update_of_ne (show outo i+(b+1) ≠ 0 by omega)] using hrec.2 b hb
end TensorBoundaryBounds

