import MachineRuntimeL76Oracle

namespace ECDLP.L80
open ECDLP ECDLP.L61 ECDLP.L51 ECDLP.L65 ECDLP.L70 ECDLP.L71
  ECDLP.L76 ECDLP.L77 ECDLP.L60 Factoring.Aux Factoring.Aux.Copied
  Factoring.Aux.Copied.PLib Computability

set_option maxHeartbeats 4000000 in
theorem runtime_pre_frame (r S : ℕ) (hS : 1400 ≤ S) (x : Inst)
    (τ : List Bool) (st : St) (hconf : Conf x τ st)
    (hgood : Good (r + 1) x τ) :
    let s2 := Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW S)) st
    FrameIn r (redInp x τ) (unshift S s2.1) ∧
    s2.2 ≤ PB (r + 1) (encB x).length + 2 ∧
    s2.1.ar 0 = st.ar 0 ∧ s2.1.ar 1 = st.ar 1 := by
  intro s2
  obtain ⟨p, a, b, xR, yR, π⟩ := x
  obtain ⟨h0, hA, h2, h1⟩ := hconf
  obtain ⟨hp, hΔ, hns, hl⟩ := hgood
  haveI : Fact p.Prime := ⟨hp⟩
  set N := (encB (p, a, b, xR, yR, π)).length with hN
  let st0 := st.setSc 330 (r + 1)
  have st0A : st0.ar 0 = startingMemory (encB (p, a, b, xR, yR, π)) := by
    simpa [st0] using hA
  have st0N : st0.sc 0 = (encB (p, a, b, xR, yR, π)).length := by
    simpa [st0] using h0
  have st0330 : st0.sc 330 = r + 1 := by simp [st0]
  obtain ⟨hf, c21, c22, c23, c24, c47, c56, c30, c782, c710, cA, cZ, cC⟩ :=
    runtimeCheckC_run (r + 1) (by omega) π p a b xR yR hp st0 st0330
      st0A st0N _ rfl
  generalize hs0 : Cmd.run runtimeCheckC st0 = s1 at hf c21 c22 c23 c24 c47 c56 c30 c782 c710 cA cZ cC
  have hsAt : Cmd.run (runtimeCheckAt (r + 1)) st = (s1.1, s1.2 + 2) := by
    rw [runtimeCheckAt_run_eq, hs0]
  have st0_0 : st0.sc 0 = st.sc 0 := by simp [st0]
  rw [st0_0, h0] at c21 c22 c23 c24 c47 c56 c30 c710 cC
  obtain ⟨W, hW⟩ : ∃ W, W = 8 + (r + 1 + 2) * N := ⟨_, rfl⟩
  rw [← hW] at c21 c22 c23 c24 c47 c56 c30 c710 cC
  have hsc2 : s1.1.sc 2 = τ.length := by
    rw [cZ 2 (by simp [ZChk])]
    simpa [st0] using h2
  have har1 : s1.1.ar 1 = st.ar 1 := by
    rw [cA 1 (by simp [AR])]
    rfl
  have har0 : s1.1.ar 0 = st.ar 0 := by
    rw [cA 0 (by simp [AR])]
    rfl
  have hp2 : 2 ≤ p := hp.two_le
  have hsz2 : 2 ≤ Nat.size p := (Nat.lt_size).2 (by simpa using hp2)
  have hab : a % p ≠ 0 ∨ b % p ≠ 0 := by
    by_contra hc
    push_neg at hc
    apply hΔ
    rw [wc_Δ]
    have ha0 : ((a : ℕ) : ZMod p) = 0 :=
      (ZMod.natCast_eq_zero_iff a p).2 (Nat.dvd_of_mod_eq_zero hc.1)
    have hb0 : ((b : ℕ) : ZMod p) = 0 :=
      (ZMod.natCast_eq_zero_iff b p).2 (Nat.dvd_of_mod_eq_zero hc.2)
    rw [ha0, hb0]
    ring
  have hXp : sInf {B | p ≤ B ^ (r + 1)} ≤ p := ECDLP.L51.Bd_le hp.pos r
  have hfw := frameW_run S hS s1.1 W p (a % p) (b % p) (xR % p)
    (yR % p) (sInf {B | p ≤ B ^ (r + 1)}) τ c710 c30 c21 c22 c23
    c24 c47 c56 c782 hsc2 (by intro j hj; rw [har1]; exact h1 j hj)
    hsz2 hab (Nat.mod_lt _ hp.pos) (Nat.mod_lt _ hp.pos)
    (Nat.mod_lt _ hp.pos) (Nat.mod_lt _ hp.pos) hXp
  obtain ⟨fw1, fw2, fw3, fw4⟩ := hfw
  have e1 : s2.1 = (Cmd.run (frameW S) s1.1).1 := by
    simp only [s2, Cmd.run_seq, hsAt]
  have e2 : s2.2 = s1.2 + 2 + (Cmd.run (frameW S) s1.1).2 + 1 := by
    simp only [s2, Cmd.run_seq, hsAt]
  have hτN : τ.length ≤ (r + 1) * (N + 1) := by
    have h1' := ECDLP.L61.nlen_le (r + 1) p a b xR yR π
    have h2' := ECDLP.L61.len_encB_ge p a b xR yR π
    have ht : τ.length ≤ ECDLP.L61.nlen (r + 1) (p, a, b, xR, yR, π) := hl
    exact le_trans ht (le_trans h1' (Nat.mul_le_mul_left _ (by omega)))
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [e1]
    refine ⟨?_, fw3, fw1⟩
    · rw [fw2]
      simp [redInp, EdgeInp.len]
  · rw [e2]
    unfold PB
    have h3 : (W + τ.length + 2) ^ 2 ≤
        (W + (r + 1) * (N + 1) + 2) ^ 2 :=
      Nat.pow_le_pow_left (by omega) 2
    simp only [← hW]
    omega
  · rw [e1, Cmd.run_ar_frame _ _ 0
      (fun hm => by have := ((frameW_rng S hS).2 0 hm).1; omega), har0]
  · rw [e1, Cmd.run_ar_frame _ _ 1
      (fun hm => by have := ((frameW_rng S hS).2 1 hm).1; omega), har1]


end ECDLP.L80

namespace ECDLP.L92
open ECDLP ECDLP.L61 ECDLP.L51 ECDLP.L65 ECDLP.L70 ECDLP.L71
  ECDLP.L76 ECDLP.L77 ECDLP.L60 ECDLP.L80 Factoring.Aux Factoring.Aux.Copied
  Factoring.Aux.Copied.PLib Computability

set_option maxHeartbeats 4000000 in
theorem runtime_pre_frame' (r S : ℕ) (hS : 1400 ≤ S) (x : Inst)
    (τ : List Bool) (st : St) (hconf : Conf x τ st)
    (hgood : Good (r + 1) x τ) :
    let s2 := Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st
    FrameIn' r (redInp x τ) (unshift S s2.1) ∧
    s2.2 ≤ PB (r + 1) (encB x).length + 4 ∧
    s2.1.ar 0 = st.ar 0 ∧ s2.1.ar 1 = st.ar 1 := by
  intro s2
  obtain ⟨hF, hcost, h0, h1⟩ :=
    runtime_pre_frame r S hS x τ st hconf hgood
  generalize hX : Cmd.run (runtimeCheckAt (r + 1)) st = X
  generalize hY : Cmd.run (frameW S) X.1 = Y
  have hs2 : Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW S)) st =
      (Y.1, X.2 + Y.2 + 1) := by
    simp only [Cmd.run_seq, hX, hY]
  rw [hs2] at hF hcost h0 h1
  simp only at hF hcost h0 h1
  have hs2' : Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st =
      (Y.1.setAr (S + 1) (Y.1.sc (S + 2) + 0) (Y.1.sc (S + 2)),
       X.2 + (Y.2 + 1 + 1) + 1) := by
    have hw := run_frameW'_state S X.1
    simp only [Cmd.run_seq, hX, hw, hY]
  have hz : Y.1.sc (S + 2) = 0 := hF.2.1
  have hun := unshift_frame_wr S Y.1 hz
  change FrameIn' r (redInp x τ)
      (unshift S (Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st).1) ∧
    (Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st).2 ≤
      PB (r + 1) (encB x).length + 4 ∧
    (Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st).1.ar 0 = st.ar 0 ∧
    (Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st).1.ar 1 = st.ar 1
  rw [hs2', hun]
  refine ⟨⟨⟨hF.1, hF.2.1, reads72n_update1 0 hF.2.2⟩, by simp⟩,
    by omega, ?_, ?_⟩
  · rw [← h0]
    simp [St.setAr, St.putAr,
      Function.update_of_ne (show (0 : ℕ) ≠ S + 1 by omega)]
  · rw [← h1]
    simp [St.setAr, St.putAr,
      Function.update_of_ne (show (1 : ℕ) ≠ S + 1 by omega)]


end ECDLP.L92
