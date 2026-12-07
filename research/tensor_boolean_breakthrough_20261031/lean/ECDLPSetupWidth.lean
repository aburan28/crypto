import ECDLPWidthCost
import ECDLPTopLoaderCost

namespace Factoring.Aux.UCost
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib Ex Uni
/-- Compute and load the scheduled K using the original setup command. -/
theorem scheduled_k_loader_spec (n : Nat) (st : St) (h307 : st.sc 307 = ellOf n) :
    let res := Cmd.run (cset (kbE 307) 43) st
    vw res.1 = Function.update (vw st) 43 (Kb K0u (ellOf n)) ∧
    res.1.ar = st.ar ∧ res.2 ≤ (64*(48+n+1)^3)^100 := by
  have he : vw st 307 = ellOf n := (vw_lt (by norm_num)).trans h307
  have hK : Kb K0u (ellOf n) ≤ 48+n := Kb_ellStep_iter_le n n
  have hb : Bdd (48+n) (vw st) st.ar (kbE 307) :=
    kbE_bdd (by rw [he]; have := ellOf_le n; omega) (by rw [he]; exact hK)
  have hc : cost (vw st) st.ar (kbE 307) ≤ (64*(48+n+1)^3)^100 :=
    (cost_le_of_Bdd st.ar (kbE 307) (vw st) hb).trans
      (Nat.pow_le_pow_right (by positivity) (dp_kbE 307))
  obtain ⟨hv, ha, hk⟩ := vw_cset (vb_kbE 307 (by norm_num)) (show 43 < 1000 by norm_num) st
  rw [eval_kbE, he] at hv
  exact ⟨hv, ha, hk.trans hc⟩
end Factoring.Aux.UCost


namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni ECDLP.L60 ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib
/-- The original compiled width assignment supplies the actual family top width. -/
theorem edge_width_loader_spec (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (st : St) (h5 : st.sc 5 = Kb K0u (ellOf L)) (h6 : st.sc 6 = Gs K0u (ellOf L))
    (h7 : st.sc 7 = (Kb K0u (ellOf L))^3) (h11 : st.sc 11 = sOf L) :
    let J := 3*(48+10*n)^8
    let R := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    let res := Cmd.run (cset (edgeL0v r) 12) st
    vw res.1 = Function.update (vw st) 12
      ((edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) ∧
    res.1.ar = st.ar ∧ res.2 ≤ (64*(3*(R+1)^2+1)^3)^100 := by
  obtain ⟨hv, ha, hk⟩ := vw_cset (edgeL0v_vb r) (show 12 < 1000 by norm_num) st
  have ee := eval_vw (edgeL0v_vb r) st st.ar
  have he : eval (vw st) st.ar (edgeL0v r) =
      (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L := by
    rw [← ee.1, eval_edgeL0v r _ _ h5 h6 h7, h11]
    rfl
  rw [he] at hv
  rw [← ee.2] at hk
  exact ⟨hv, ha, hk.trans (edgeL0v_cost_uniform n r L hr hL st.sc st.ar h5 h6 h7 h11)⟩
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib.Cmd
/-- Compose opaque execution results without reducing either command. -/
theorem run_seq_of_results {a b : Cmd} {st st1 st2 : St} {ca cb : Nat}
    (ha : Cmd.run a st = (st1, ca)) (hb : Cmd.run b st1 = (st2, cb)) :
    Cmd.run (.seq a b) st = (st2, ca+cb+1) := by
  rw [Cmd.run_seq, ha]
  simp only at ⊢
  rw [hb]
end Factoring.Aux.Copied.PLib.Cmd

namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni UCost ECDLP.L60 ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib

/-- Original setup through the actual width assignment, retaining the copy. -/
def setupWidthPrefix (r : Nat) : Cmd :=
  .seq (cset sE 11) <| .seq (cset ellE 307) <| .seq (cset (kbE 307) 43) <|
  .seq (.copy 316 43) <| .seq (topSet 43) (cset (edgeL0v r) 12)

/-- Compute all width inputs from the original input-length register. -/
theorem setup_width_prefix_full_spec (r : Nat) (st : St) (hr : r ≤ st.sc 0) :
    let n := st.sc 0
    let J := 3*(48+10*n)^8
    let R := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    let P := 2*PB (16*n+64+9^40*(48+n)^640)+1
    let Q := (64*(48+n+1)^3)^100
    let T := 5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1
    let W := (64*(3*(R+1)^2+1)^3)^100
    let res := Cmd.run (setupWidthPrefix r) st
    res.1.sc 0 = n ∧
    res.1.sc 12 = (edgeFamily r).Ltop (Kb K0u (ellOf n)) (Gs K0u (ellOf n)) n ∧
    res.1.sc 307 = ellOf n ∧ res.1.ar = st.ar ∧ res.2 ≤ P+Q+T+W+5 ∧
    res.1.sc 5 = Kb K0u (ellOf n) ∧ res.1.sc 6 = Gs K0u (ellOf n) ∧
    res.1.sc 11 = sOf n := by
  let n := st.sc 0
  let K := Kb K0u (ellOf n)
  obtain ⟨s1, c1, hrun1⟩ : ∃ s c, Cmd.run (cset sE 11) st = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  obtain ⟨s2, c2, hrun2⟩ : ∃ s c, Cmd.run (cset ellE 307) s1 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  obtain ⟨s3, c3, hrun3⟩ : ∃ s c, Cmd.run (cset (kbE 307) 43) s2 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  obtain ⟨s4, c4, hrun4⟩ : ∃ s c, Cmd.run (.copy 316 43) s3 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  obtain ⟨s5, c5, hrun5⟩ : ∃ s c, Cmd.run (topSet 43) s4 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  obtain ⟨s6, c6, hrun6⟩ : ∃ s c, Cmd.run (cset (edgeL0v r) 12) s5 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  have hp := setup_search_prefix_spec st
  dsimp only at hp
  rw [Cmd.run_seq, hrun1] at hp
  dsimp only at hp
  rw [hrun2] at hp
  have h20 : s2.sc 0 = n := hp.1
  have h211 : s2.sc 11 = sOf n := hp.2.1
  have h2307 : s2.sc 307 = ellOf n := hp.2.2.1
  have hk := scheduled_k_loader_spec n s2 h2307
  dsimp only at hk
  rw [hrun3] at hk
  have get3 (i : Nat) (hi : i < 1000) (hne : i ≠ 43) : s3.sc i = s2.sc i := by
    rw [← vw_lt hi, hk.1, Function.update_of_ne hne, vw_lt hi]
  have hK3 : s3.sc 43 = K := by
    rw [← vw_lt (by norm_num : 43 < 1000), hk.1, Function.update_self]
  have hc := vw_copy (show 316 < 1000 by norm_num) (show 43 < 1000 by norm_num) s3
  rw [hrun4] at hc
  have get4 (i : Nat) (hi : i < 1000) (hne : i ≠ 316) : s4.sc i = s3.sc i := by
    rw [← vw_lt hi, hc.1, Function.update_of_ne hne, vw_lt hi]
  have hK4 : s4.sc 43 = K := (get4 43 (by norm_num) (by norm_num)).trans hK3
  have ht := topSet_spec s4 hK4 (Or.inr (by norm_num)) (by norm_num)
  rw [hrun5] at ht
  have get5 (i : Nat) (hi : i < 1000) (hout : i < 5 ∨ 10 ≤ i) :
      s5.sc i = s4.sc i := ht.2.2.1 i hi hout
  have h55 : s5.sc 5 = K := ht.2.1 5 K TopV.ok5
  have h56 : s5.sc 6 = Gs K0u (ellOf n) := ht.2.1 6 _ TopV.ok6
  have h57 : s5.sc 7 = K^3 := ht.2.1 7 _ TopV.ok7
  have h511 : s5.sc 11 = sOf n :=
    (get5 11 (by norm_num) (Or.inr (by norm_num))).trans
      ((get4 11 (by norm_num) (by norm_num)).trans
        ((get3 11 (by norm_num) (by norm_num)).trans h211))
  have hw := edge_width_loader_spec n r n hr (by omega) s5 h55 h56 h57 h511
  dsimp only at hw
  rw [hrun6] at hw
  have get6 (i : Nat) (hi : i < 1000) (hne : i ≠ 12) : s6.sc i = s5.sc i := by
    rw [← vw_lt hi, hw.1, Function.update_of_ne hne, vw_lt hi]
  have h60 : s6.sc 0 = n :=
    (get6 0 (by norm_num) (by norm_num)).trans
      ((get5 0 (by norm_num) (Or.inl (by norm_num))).trans
        ((get4 0 (by norm_num) (by norm_num)).trans
          ((get3 0 (by norm_num) (by norm_num)).trans h20)))
  have h6307 : s6.sc 307 = ellOf n :=
    (get6 307 (by norm_num) (by norm_num)).trans
      ((get5 307 (by norm_num) (Or.inr (by norm_num))).trans
        ((get4 307 (by norm_num) (by norm_num)).trans
          ((get3 307 (by norm_num) (by norm_num)).trans h2307)))
  have h612 : s6.sc 12 = (edgeFamily r).Ltop K (Gs K0u (ellOf n)) n := by
    rw [← vw_lt (by norm_num : 12 < 1000), hw.1, Function.update_self]
  have e56 : Cmd.run (.seq (topSet 43) (cset (edgeL0v r) 12)) s4 =
      (s6,c5+c6+1) := Cmd.run_seq_of_results hrun5 hrun6
  have e456 : Cmd.run (.seq (.copy 316 43) (.seq (topSet 43) (cset (edgeL0v r) 12))) s3 =
      (s6,c4+(c5+c6+1)+1) := Cmd.run_seq_of_results hrun4 e56
  have e3456 : Cmd.run (.seq (cset (kbE 307) 43)
      (.seq (.copy 316 43) (.seq (topSet 43) (cset (edgeL0v r) 12)))) s2 =
      (s6,c3+(c4+(c5+c6+1)+1)+1) := Cmd.run_seq_of_results hrun3 e456
  have e23456 : Cmd.run (.seq (cset ellE 307) (.seq (cset (kbE 307) 43)
      (.seq (.copy 316 43) (.seq (topSet 43) (cset (edgeL0v r) 12))))) s1 =
      (s6,c2+(c3+(c4+(c5+c6+1)+1)+1)+1) := Cmd.run_seq_of_results hrun2 e3456
  have e123456 : Cmd.run (setupWidthPrefix r) st =
      (s6,c1+(c2+(c3+(c4+(c5+c6+1)+1)+1)+1)+1) :=
    Cmd.run_seq_of_results hrun1 e23456
  dsimp only
  rw [e123456]
  refine ⟨h60, h612, h6307, ?_, ?_,
    (get6 5 (by norm_num) (by norm_num)).trans h55,
    (get6 6 (by norm_num) (by norm_num)).trans h56,
    (get6 11 (by norm_num) (by norm_num)).trans h511⟩
  · exact hw.2.1.trans (ht.2.2.2.1.trans (hc.2.1.trans (hk.2.1.trans hp.2.2.2.1)))
  · have cp := hp.2.2.2.2
    have ck := hk.2.2
    have cc := hc.2.2
    have ct := ht.2.2.2.2
    have cw := hw.2.2
    change c1+c2+1 ≤ _ at cp
    change c3 ≤ _ at ck
    change c4 = 1 at cc
    change c5 ≤ _ at ct
    change c6 ≤ _ at cw
    dsimp only [n, K] at cp ck ct cw ⊢
    omega
theorem setup_width_prefix_spec (r : Nat) (st : St) (hr : r ≤ st.sc 0) :
    let n := st.sc 0
    let J := 3*(48+10*n)^8
    let R := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    let P := 2*PB (16*n+64+9^40*(48+n)^640)+1
    let Q := (64*(48+n+1)^3)^100
    let T := 5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1
    let W := (64*(3*(R+1)^2+1)^3)^100
    let res := Cmd.run (setupWidthPrefix r) st
    res.1.sc 0 = n ∧
    res.1.sc 12 = (edgeFamily r).Ltop (Kb K0u (ellOf n)) (Gs K0u (ellOf n)) n ∧
    res.1.sc 307 = ellOf n ∧ res.1.ar = st.ar ∧ res.2 ≤ P+Q+T+W+5 := by
  have h := setup_width_prefix_full_spec r st hr
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2.1⟩

end TensorBoundaryBounds
