import ECDLP.L92_Orc
import ECDLP.L78_Len

/-! Pointwise source-command composition for the existing ECDLP oracle.
These laws retain the input as a parameter instead of requiring a global ESpec. -/

namespace ECDLP.L92
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L71 ECDLP.L80
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Exact setup/engine/copy accounting; no global engine contract is needed. -/
theorem oraC1_run_pointwise (m S : ℕ) (eng : Cmd) (st : St) :
    let pre := Cmd.run (.seq (ECDLP.L76.checkC m) (frameW' S)) st
    let result := Cmd.run eng (unshift S pre.1)
    (Cmd.run (oraC1 m S eng) st).1.sc 3 = result.1.sc 3 ∧
      (Cmd.run (oraC1 m S eng) st).2 = pre.2 + result.2 + 3 := by
  let q := Cmd.run (frameW' S) (Cmd.run (ECDLP.L76.checkC m) st).1
  have hv := (run_shift S eng q.1).1
  have ht := (run_shift S eng q.1).2.1
  constructor
  · change (Cmd.run (eng.shift S) q.1).1.sc (S + 3) =
      (Cmd.run eng (unshift S q.1)).1.sc 3
    exact congrArg (fun s : St => s.sc 3) hv
  · simp only [oraC1, Cmd.run_seq, Cmd.run_copy]
    change (Cmd.run (ECDLP.L76.checkC m) st).2 +
        (q.2 + ((Cmd.run (eng.shift S) q.1).2 + 1 + 1) + 1) + 1 =
      ((Cmd.run (ECDLP.L76.checkC m) st).2 + q.2 + 1) +
        (Cmd.run eng (unshift S q.1)).2 + 3
    rw [ht]
    omega

/-- Apply the setup law before instantiating a concrete engine syntax tree. -/
theorem oraC1_spec_pointwise (r S : ℕ) (hS : 1400 ≤ S) (eng : Cmd)
    (x : Inst) (τ : List Bool) (st : St) (hconf : Conf x τ st)
    (hG : Good (r + 1) x τ) (T : ℕ)
    (he : ∀ q : St, FrameIn' r (redInp x τ) q →
      (Cmd.run eng q).1.sc 3 = (if 0 < Zc (r + 1) x τ then 0 else 1) ∧
      (Cmd.run eng q).2 ≤ T) :
    (Cmd.run (oraC1 (r + 1) S eng) st).1.sc 3 =
      (if 0 < Zc (r + 1) x τ then 0 else 1) ∧
    (Cmd.run (oraC1 (r + 1) S eng) st).2 ≤ PB (r + 1) (encB x).length + T + 5 := by
  let pre := Cmd.run (.seq (ECDLP.L76.checkC (r + 1)) (frameW' S)) st
  obtain ⟨hF, hsetup, -, -⟩ := pre_frame' r S hS x τ st hconf hG
  obtain ⟨hv, ht⟩ := he (unshift S pre.1) hF
  have hrun := oraC1_run_pointwise (r + 1) S eng st
  dsimp only [pre] at hv ht
  exact ⟨hrun.1.trans hv, by rw [hrun.2]; omega⟩

end ECDLP.L92

namespace ECDLP.L70
open ECDLP ECDLP.L61
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- The existing Keep contract transports the existing input-state predicate. -/
theorem conf_of_keep {c : Cmd} (h : Keep c) {x : Inst} {τ : List Bool} {st : St}
    (hc : Conf x τ st) : Conf x τ (Cmd.run c st).1 := by
  obtain ⟨h0, hA, h2, hbits⟩ := hc
  exact ⟨(h.sc st 0 (by omega) (by omega)).trans h0,
    (h.ar st 0 (by omega)).trans hA,
    (h.sc st 2 (by omega) (by omega)).trans h2,
    fun j hj => by rw [h.ar st 1 (by omega)]; exact hbits j hj⟩

/-- Guarded composition preserves the driver's protected registers and arrays. -/
theorem wrapCmd_keep {g c0 : Cmd} (hg : Keep g) (hc : Keep c0) :
    Keep (wrapCmd g c0) := by
  constructor
  · intro st i hi h3
    have e1 := hg.sc st i hi h3
    simp only [wrapCmd, Cmd.run_seq, Cmd.run_ifZero]
    generalize Cmd.run g st = q at e1
    by_cases hz : q.1.sc 3 = 0
    · simp [hz, Cmd.run_skip, e1]
    · simp only [hz, ite_false]
      rw [(flip_run (Cmd.run c0 q.1).1).2.1 i h3, hc.sc q.1 i hi h3, e1]
  · intro st a ha
    have e1 := hg.ar st a ha
    simp only [wrapCmd, Cmd.run_seq, Cmd.run_ifZero]
    generalize Cmd.run g st = q at e1
    by_cases hz : q.1.sc 3 = 0
    · simp [hz, Cmd.run_skip, e1]
    · simp only [hz, ite_false]
      rw [(flip_run (Cmd.run c0 q.1).1).2.2.1, hc.ar q.1 a ha, e1]

open Classical in
/-- Generic pointwise guarded zero test. A rejected prefix never invokes c0. -/
theorem wrapCmd_run_pointwise (m : ℕ) (g c0 : Cmd) (hg : Keep g)
    (x : Inst) (τ : List Bool) (st : St) (hconf : Conf x τ st)
    (Tg Tc : ℕ)
    (hguard : (Cmd.run g st).1.sc 3 = (if Good m x τ then 1 else 0))
    (hgc : (Cmd.run g st).2 ≤ Tg)
    (he : ∀ q : St, Conf x τ q → Good m x τ →
      (Cmd.run c0 q).1.sc 3 = (if 0 < Zc m x τ then 0 else 1) ∧
      (Cmd.run c0 q).2 ≤ Tc) :
    (Cmd.run (wrapCmd g c0) st).1.sc 3 = (if 0 < Zc m x τ then 1 else 0) ∧
    (Cmd.run (wrapCmd g c0) st).2 ≤ Tg + Tc + 6 := by
  classical
  have hc := conf_of_keep hg hconf
  generalize hq : Cmd.run g st = q at hguard hgc hc
  by_cases hG : Good m x τ
  · have hz : q.1.sc 3 ≠ 0 := by rw [hguard, ite_eq_left hG]; omega
    obtain ⟨hv, ht⟩ := he q.1 hc hG
    have hf := flip_run (Cmd.run c0 q.1).1
    simp only [wrapCmd, Cmd.run_seq, hq, Cmd.run_ifZero, hz, ite_false]
    rw [hf.1, hv]
    constructor
    · split_ifs <;> simp_all
    · have := hf.2.2.2
      omega
  · have hz : q.1.sc 3 = 0 := by rw [hguard, ite_eq_right hG]
    have hZ : ¬ 0 < Zc m x τ := fun h => hG (Zc_pos_good m x τ h)
    simp only [wrapCmd, Cmd.run_seq, hq, Cmd.run_ifZero, hz, ite_true,
      Cmd.run_skip, ite_eq_right hZ]
    exact ⟨True.intro, by omega⟩

/-- The concrete length-guard/oraC1 composition, for one valid input. -/
theorem guarded_oraC1_spec_pointwise (r S : ℕ) (hS : 1400 ≤ S) (eng : Cmd)
    (x : Inst) (τ : List Bool) (st : St) (hconf : Conf x τ st)
    (hGx : ECDLP.L77.Gx x) (T : ℕ)
    (he : Good (r + 1) x τ → ∀ q : St, ECDLP.L92.FrameIn' r (redInp x τ) q →
      (Cmd.run eng q).1.sc 3 = (if 0 < Zc (r + 1) x τ then 0 else 1) ∧
      (Cmd.run eng q).2 ≤ T) :
    (Cmd.run (wrapCmd (ECDLP.L78.lenCmd (r + 1)) (ECDLP.L92.oraC1 (r + 1) S eng)) st).1.sc 3 =
      (if 0 < Zc (r + 1) x τ then 1 else 0) ∧
    (Cmd.run (wrapCmd (ECDLP.L78.lenCmd (r + 1)) (ECDLP.L92.oraC1 (r + 1) S eng)) st).2 ≤
      ECDLP.L78.Tl (r + 1) (encB x).length + ECDLP.L80.PB (r + 1) (encB x).length + T + 11 := by
  classical
  have hg := ECDLP.L78.lenCmd_spec (r + 1) (by omega) x st τ hconf hGx.1
  have hflag : (Cmd.run (ECDLP.L78.lenCmd (r + 1)) st).1.sc 3 =
      (if Good (r + 1) x τ then 1 else 0) := by
    rw [hg.1]
    have hgood := ECDLP.L77.good_iff (r + 1) x τ
    by_cases hlen : τ.length ≤ nlen (r + 1) x
    · have hG : Good (r + 1) x τ := hgood.mpr ⟨hGx, hlen⟩
      simp only [hlen, hG, ite_true]
    · have hG : ¬ Good (r + 1) x τ := fun h => hlen (hgood.mp h).2
      simp only [hlen, hG, ite_false]
  have h := wrapCmd_run_pointwise (r + 1) (ECDLP.L78.lenCmd (r + 1))
    (ECDLP.L92.oraC1 (r + 1) S eng) (ECDLP.L78.lenCmd_keep (r + 1)) x τ st hconf
    (ECDLP.L78.Tl (r + 1) (encB x).length) (ECDLP.L80.PB (r + 1) (encB x).length + T + 5)
    hflag hg.2 (fun q hq hG => ECDLP.L92.oraC1_spec_pointwise r S hS eng x τ q hq hG T (he hG))
  exact ⟨h.1, by omega⟩

end ECDLP.L70

namespace ECDLP.L92
/-- The actual frame/guard residual has a uniform polynomial bound in arity
and encoded input length. Includes eleven source sequence/copy steps. -/
theorem oracle_setup_polynomial (m L : ℕ) :
    ECDLP.L78.Tl m L + ECDLP.L80.PB m L + 11 ≤
      50000 * (m + L + 10) ^ 7 := by
  let u := m + L + 10
  have hu : 1 ≤ u := by omega
  have hm : m ≤ u := by omega
  have hW : 8 + (m + 2) * L ≤ u ^ 2 := by
    dsimp only [u]
    nlinarith [Nat.zero_le (m * m), Nat.zero_le (L * L)]
  have hW' : (8 + (m + 2) * L) + m * (L + 1) + 2 ≤ u ^ 2 := by
    dsimp only [u]
    nlinarith [Nat.zero_le (m * m), Nat.zero_le (L * L)]
  have hB : (m + 7) * (L + 1) ≤ u ^ 2 := by
    calc
      _ ≤ u * u := Nat.mul_le_mul (by omega) (by omega)
      _ = _ := by ring
  have ht : ECDLP.L78.Tl m L ≤ 10000 * u ^ 7 := by
    unfold ECDLP.L78.Tl
    calc
      _ ≤ 10000 * u * (u ^ 2) ^ 3 := by gcongr
      _ = _ := by ring
  have hp : ECDLP.L80.PB m L ≤
      400 * u ^ 7 + 13000 * u ^ 5 + 4000 * u ^ 3 + 3000 +
        10000 * u ^ 4 + 1 := by
    unfold ECDLP.L80.PB
    calc
      _ ≤ (400 * u * (u ^ 2) ^ 3 + 13000 * u * (u ^ 2) ^ 2 +
          4000 * u * (u ^ 2) + 3000) + 10000 * (u ^ 2) ^ 2 + 1 := by gcongr
      _ = _ := by ring
  have h5 : u ^ 5 ≤ u ^ 7 := Nat.pow_le_pow_right hu (by omega)
  have h4 : u ^ 4 ≤ u ^ 7 := Nat.pow_le_pow_right hu (by omega)
  have h3 : u ^ 3 ≤ u ^ 7 := Nat.pow_le_pow_right hu (by omega)
  have h1 : 1 ≤ u ^ 7 := Nat.one_le_iff_ne_zero.mpr (pow_ne_zero _ (by omega))
  change _ ≤ 50000 * u ^ 7
  omega


end ECDLP.L92

namespace ECDLP.L61
/-- Empty-prefix inputs with canonical coordinates have linear encoded length.
No scalar witness or precomputed relation is part of this code. -/
theorem canonical_encB_length (p a b x y : ℕ)
    (ha : a ≤ p) (hb : b ≤ p) (hx : x ≤ p) (hy : y ≤ p) :
    (encB (p, a, b, x, y, [])).length ≤ 16 * (Nat.size p + 1) := by
  have hnum : ∀ t : ℕ, t ≤ p → (Computability.encodeNat t).length ≤ Nat.size p := by
    intro t ht
    by_cases hz : t = 0
    · subst t
      simp [Computability.encodeNat, Computability.encodeNum]
    have hpow : p < 2 ^ Nat.size p := Nat.size_le.mp le_rfl
    rw [Factoring.Aux.length_encodeNat_eq t (Nat.size p) (by omega) (ht.trans_lt hpow)]
    exact (Finset.card_le_card (Finset.filter_subset _ _)).trans_eq (Finset.card_range _)
  have hp' := hnum p le_rfl
  have ha' := hnum a ha
  have hb' := hnum b hb
  have hx' := hnum x hx
  have hy' := hnum y hy
  simp only [encB, List.flatMap_cons, List.flatMap_nil, List.append_nil,
    List.length_append, block_length, List.length_nil]
  omega


end ECDLP.L61
