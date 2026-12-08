import MachineHistoryProducerBody
import MachineRecordOffset
import FactoringAux.ExCmd

open scoped BigOperators

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem historyProducerLoop_output (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+8 < h)
    (st : St) (ino outo : ℕ → ℕ)
    (hbound : st.sc (l+8) = N) (hread : st.sc (l+2) = ino 0)
    (hwrite : st.sc (k+2) = outo 0)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hout : ∀ j < N, outo (j+1) = outo j +
      ((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) :
    let final := (Cmd.run (.loop (l+8) (l+7) (stagedRecord (n+1) stream stage history k l h c)) st).1
    final.sc (l+2) = ino N ∧ final.sc (k+2) = outo N ∧
    final.ar stream = st.ar stream ∧
    (∀ b, final.ar 0 0 < b → final.ar 0 b = 0) ∧
    (∀ i < N, final.ar history (outo i) =
      (encodeParsedMachineOutput (parsedLexLeast n (xs i))).length ∧
      ∀ b (hb : b < (encodeParsedMachineOutput (parsedLexLeast n (xs i))).length),
        decide (final.ar history (outo i+(b+1)) ≠ 0) =
          (encodeParsedMachineOutput (parsedLexLeast n (xs i)))[b]) := by
  let code := fun j => encodeParsedMachineOutput (parsedLexLeast n (xs j))
  let P (j : ℕ) (t : St) := t.sc (l+2) = ino j ∧ t.sc (k+2) = outo j ∧
    t.ar stream = st.ar stream ∧ (∀ b, t.ar 0 0 < b → t.ar 0 b = 0) ∧
    (∀ i < j, t.ar history (outo i) = (code i).length ∧
      ∀ b (hb : b < (code i).length), decide (t.ar history (outo i+(b+1)) ≠ 0) = (code i)[b])
  have hloop : P (st.sc (l+8))
      (Cmd.run (.loop (l+8) (l+7) (stagedRecord (n+1) stream stage history k l h c)) st).1 := by
    apply Cmd.loop_inv P
    · exact ⟨hread, hwrite, rfl, htail, by intro i hi; omega⟩
    · intro j t hj hp
      obtain ⟨hr, hw, hs, ht, hold⟩ := hp
      have hjN : j < N := by simpa only [hbound] using hj
      let q := t.setSc (l+7) j
      have qr : q.sc (l+2) = ino j := by
        simpa [q, St.setSc, show l+2 ≠ l+7 by omega] using hr
      have qw : q.sc (k+2) = outo j := by
        change Function.update t.sc (l+7) j (k+2) = outo j
        rw [Function.update_of_ne (show k+2 ≠ l+7 by omega)]
        exact hw
      have qs : q.ar stream = st.ar stream := hs
      have qt : ∀ b, q.ar 0 0 < b → q.ar 0 b = 0 := ht
      have qlen : q.ar stream (q.sc (l+2)) = (encB (xs j)).length := by
        rw [qs, qr]; exact hlen j hjN
      have qb : ∀ b (hb : b < (encB (xs j)).length),
          decide (q.ar stream (q.sc (l+2)+(b+1)) ≠ 0) = (encB (xs j))[b] := by
        intro b hb; rw [qs, qr]; exact hbits j hjN b hb
      have he := staged_driver_append_history n stream stage history k l h c (xs j) (T j)
        hkeep (ho j hjN) hne ha hv hk hs0 hh0 (by omega) hss hhs (by omega) q qt qlen qb
      have hf := staged_driver_frame (n+1) stream stage history k l h (l+8) c
        hne hs0 hss hstream0 hstreamh has (by omega) (by omega) hkl (by omega)
        (by omega) hlh q qt
      have hi := staged_driver_input (n+1) stream stage history k l h c hkeep hne
        (Ne.symm hh0) hs0 hss q (encB (xs j)) qt qlen qb
      change P (j+1) (Cmd.run (.seq (nextRecord stream stage l)
        (.seq (reloadStringArray 0 stage h)
          (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k))))) q).1
      refine ⟨?_, ?_, hf.2.1.trans qs, hi.2, ?_⟩
      · rw [hf.1, qlen, qr]
        exact (hin j hjN).symm
      · rw [he.2.2.1, qw]
        exact (hout j hjN).symm
      · intro i hij
        by_cases hij' : i = j
        · subst i
          exact ⟨by simpa only [qw, code] using he.1, by simpa only [qw, code] using he.2.1⟩
        · have hiold : i < j := by omega
          have hbefore (b : ℕ) (hb : b ≤ (code i).length) : outo i+b < q.sc (k+2) := by
            rw [qw]
            exact Nat.record_cell_lt_later_offset outo (fun u => (code u).length) N i j b
              hout hiold (by omega) hb
          have hhead := he.2.2.2.1 (outo i) (by simpa using hbefore 0 (Nat.zero_le _))
          refine ⟨hhead.trans (hold i hiold).1, ?_⟩
          intro b hb
          rw [he.2.2.2.1 (outo i+(b+1)) (hbefore (b+1) (by omega))]
          exact (hold i hiold).2 b hb
  simpa only [hbound] using hloop
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem historyProducerLoop_cost (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+8 < h)
    (st : St) (ino : ℕ → ℕ)
    (hbound : st.sc (l+8) = N) (hread : st.sc (l+2) = ino 0)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) :
    (Cmd.run (.loop (l+8) (l+7) (stagedRecord (n+1) stream stage history k l h c)) st).2 ≤
      (∑ j ∈ Finset.range N,
        (14*((encB (xs j)).length+1)+
          6*((if j=0 then st.ar 0 0 else (encB (xs (j-1))).length)+1)+
          11*(encB (xs j)).length+62+
          (drvBound (n+1) (encB (xs j)).length (T j)+
            14*((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1)+40)+1))+1 := by
  let prev := fun j => if j=0 then st.ar 0 0 else (encB (xs (j-1))).length
  let K := fun j => 14*((encB (xs j)).length+1)+6*(prev j+1)+11*(encB (xs j)).length+62+
    (drvBound (n+1) (encB (xs j)).length (T j)+
      14*((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1)+40)
  let P (j : ℕ) (t : St) := t.sc (l+2) = ino j ∧ t.ar stream = st.ar stream ∧
    (∀ b, t.ar 0 0 < b → t.ar 0 b = 0) ∧ t.ar 0 0 = prev j
  have h0 : P 0 st := ⟨hread,rfl,htail,by simp [prev]⟩
  have hstep : ∀ j t, j < st.sc (l+8) → P j t →
      P (j+1) (Cmd.run (stagedRecord (n+1) stream stage history k l h c) (t.setSc (l+7) j)).1 := by
    intro j t hj hp
    obtain ⟨hr, hs, ht, hsize⟩ := hp
    have hjN : j < N := by simpa only [hbound] using hj
    let q := t.setSc (l+7) j
    have qr : q.sc (l+2) = ino j := by simpa [q, St.setSc] using hr
    have qs : q.ar stream = st.ar stream := hs
    have qt : ∀ b, q.ar 0 0 < b → q.ar 0 b = 0 := ht
    have qlen : q.ar stream (q.sc (l+2)) = (encB (xs j)).length := by
      rw [qs,qr]; exact hlen j hjN
    have qb : ∀ b (hb : b < (encB (xs j)).length),
        decide (q.ar stream (q.sc (l+2)+(b+1)) ≠ 0) = (encB (xs j))[b] := by
      intro b hb; rw [qs,qr]; exact hbits j hjN b hb
    have hf := staged_driver_frame (n+1) stream stage history k l h (l+8) c
      hne hs0 hss hstream0 hstreamh has (by omega) (by omega) hkl (by omega) (by omega) hlh q qt
    have hi := staged_driver_input (n+1) stream stage history k l h c hkeep hne
      (Ne.symm hh0) hs0 hss q (encB (xs j)) qt qlen qb
    change P (j+1) (Cmd.run (.seq (nextRecord stream stage l)
      (.seq (reloadStringArray 0 stage h)
        (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k))))) q).1
    refine ⟨?_,hf.2.1.trans qs,hi.2,?_⟩
    · rw [hf.1,qlen,qr]; exact (hin j hjN).symm
    · rw [hi.1,startingMemory_zero_eq]
      simp [prev]
  have hcost : ∀ j t, j < st.sc (l+8) → P j t →
      (Cmd.run (stagedRecord (n+1) stream stage history k l h c) (t.setSc (l+7) j)).2 ≤ K j := by
    intro j t hj hp
    obtain ⟨hr, hs, ht, hsize⟩ := hp
    have hjN : j < N := by simpa only [hbound] using hj
    let q := t.setSc (l+7) j
    have qr : q.sc (l+2) = ino j := by simpa [q, St.setSc] using hr
    have qs : q.ar stream = st.ar stream := hs
    have qt : ∀ b, q.ar 0 0 < b → q.ar 0 b = 0 := ht
    have qlen : q.ar stream (q.sc (l+2)) = (encB (xs j)).length := by
      rw [qs,qr]; exact hlen j hjN
    have qb : ∀ b (hb : b < (encB (xs j)).length),
        decide (q.ar stream (q.sc (l+2)+(b+1)) ≠ 0) = (encB (xs j))[b] := by
      intro b hb; rw [qs,qr]; exact hbits j hjN b hb
    have he := staged_driver_append_history n stream stage history k l h c (xs j) (T j)
      hkeep (ho j hjN) hne ha hv hk hs0 hh0 (by omega) hss hhs (by omega) q qt qlen qb
    simpa only [stagedRecord, K, q, St.setSc_ar, hsize] using he.2.2.2.2
  have result := loop_cost_sum (b:=l+8) (c:=l+7)
    (body:=stagedRecord (n+1) stream stage history k l h c) (st:=st) P K h0 hstep hcost
  simpa only [hbound,K,prev] using result
end TensorBoundaryBounds

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem historyProducerLoop_high_frame (m stream stage history k l h z : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history) (hs : stage ≠ 0)
    (hss : stream ≠ stage) (hs0 : stream ≠ 0) (hsh : stream ≠ history)
    (ha : (drvZ m c).narrs ≤ stream) (hv : (drvZ m c).nvars ≤ l+2)
    (hl9 : 9 ≤ l+2) (hkl : k+7 ≤ l) (hlh : l+2 < h)
    (hlz : l+8 ≤ z) (hzh : z < h)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    (Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) st).1.sc z = st.sc z := by
  let P (_ : ℕ) (t : St) := (∀ j, t.ar 0 0 < j → t.ar 0 j = 0) ∧ t.sc z = st.sc z
  have hi : P (st.sc (l+8))
      (Cmd.run (.loop (l+8) (l+7) (stagedRecord m stream stage history k l h c)) st).1 := by
    apply Cmd.loop_inv P
    · exact ⟨htail,rfl⟩
    · intro j t hj hp
      have hf := staged_driver_frame m stream stage history k l h z c hne hs hss hs0 hsh
        ha hv hl9 hkl hlh (by omega) hzh (t.setSc (l+7) j) hp.1
      refine ⟨stagedRecord_zero_tail m stream stage history k l h c hk hne hh hs hss _ hp.1, ?_⟩
      apply hf.2.2.trans
      change Function.update t.sc (l+7) j z = st.sc z
      rw [Function.update_of_ne (show z ≠ l+7 by omega)]
      exact hp.2
  exact hi.2
end ECDLP.L61

