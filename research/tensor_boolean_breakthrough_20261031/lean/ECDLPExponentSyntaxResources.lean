import ECDLPSetupExponentSubexponential
import ECDLPWholeEngineResources
namespace Factoring.Aux
open Ex
 theorem chainMaxE_size_step (K0 d vL vM b : Nat) (logarithm : Ex) :
    sizeOf (chainMaxE K0 (d+1) vL vM b logarithm) ≤
      sizeOf (eLevE (lpOf K0 d 0 vL) vM logarithm) +
      sizeOf (LevelEx.LnE (lpOf K0 d 0 vL)) +
      sizeOf (chainMaxE K0 d (b+1) vM (b+3) logarithm) + 20*b+100 := by
  change sizeOf (Ex.lett b (eLevE (lpOf K0 d 0 vL) vM logarithm)
    (.lett (b+1) (LevelEx.LnE (lpOf K0 d 0 vL))
      (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3) logarithm)
        (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b))))) ≤ _
  simp only [Ex.lett.sizeOf_spec, Ex.ifLt.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
 theorem mlE_size_step (K0 d vL b : Nat) :
    sizeOf (mlE K0 (d+1) vL b) ≤
      sizeOf (LevelEx.LnE (lpOf K0 d 0 vL)) + sizeOf (mlE K0 d (b+1) (b+2)) +
      2*(Gs K0 d)^4+10*vL+10*b+100 := by
  change sizeOf (Ex.add (.mul (.lit (2*Gs K0 d^4)) (tBE vL))
    (.lett (b+1) (LevelEx.LnE (lpOf K0 d 0 vL)) (mlE K0 d (b+1) (b+2)))) ≤ _
  simp only [tBE, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lit.sizeOf_spec,
    Ex.div.sizeOf_spec, Ex.lett.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux
namespace TensorBoundaryBounds
open Factoring.Aux Ex Factoring.Aux.Copied.PLib
 theorem setupExponentCaller_size_le (r n : Nat) :
    let e := edgeExponentSharedE r (ellOf n) n
    let t := max 913 (14+3*ellOf n)
    sizeOf (setupExponentCaller r n) ≤
      sizeOf (setupWidthPrefix r)+1000*sizeOf e*(t+9*sizeOf e+1)+1 := by
  have h := comp_sizeOf_le (edgeExponentSharedE r (ellOf n) n) 0 (max 913 (14+3*ellOf n))
  simp only [Nat.zero_max] at h
  simp only [setupExponentCaller, Cmd.seq.sizeOf_spec]
  omega
end TensorBoundaryBounds
namespace Factoring.Aux
open Ex
 theorem LnE_size_numeric (P : LP) (R : Nat)
    (hk : P.K ≤ R) (hg : P.G ≤ R) (hl : P.vl ≤ R) :
    sizeOf (LevelEx.LnE P) ≤ 1000*(R+1)^4 := by
  have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
  have hk3 : P.K^3 ≤ (R+1)^4 :=
    (Nat.pow_le_pow_left (hk.trans (Nat.le_succ R)) 3).trans
      (Nat.pow_le_pow_right (by omega) (by decide : 3 ≤ 4))
  have hg3 : P.G^3 ≤ (R+1)^4 :=
    (Nat.pow_le_pow_left (hg.trans (Nat.le_succ R)) 3).trans
      (Nat.pow_le_pow_right (by omega) (by decide : 3 ≤ 4))
  have hg4 : P.G^4 ≤ (R+1)^4 := Nat.pow_le_pow_left (hg.trans (Nat.le_succ R)) 4
  have he : P.G*P.G^3 = P.G^4 := by ring
  simp only [LevelEx.LnE, Ex.div.sizeOf_spec, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec,
    Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat, he]
  omega
 theorem eBrE_size_numeric (K vL vM R : Nat) (logarithm : Ex)
    (hk : K ≤ R) (hl : vL ≤ R) (hm : vM ≤ R) (he : sizeOf logarithm ≤ R) :
    sizeOf (eBrE K vL vM logarithm) ≤ 1000*(R+1)^4 := by
  have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
  have hk2 : K*K ≤ (R+1)^4 := by
    rw [← pow_two]
    exact (Nat.pow_le_pow_left (hk.trans (Nat.le_succ R)) 2).trans
      (Nat.pow_le_pow_right (by omega) (by decide : 2 ≤ 4))
  simp only [eBrE, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lett.sizeOf_spec,
    Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
 theorem ePolyLE_size_numeric (P : LP) (vM R : Nat) (logarithm : Ex)
    (hk : P.K ≤ R) (hg : P.G ≤ R) (hl : P.vl ≤ R)
    (hm : vM ≤ R) (he : sizeOf logarithm ≤ R) :
    sizeOf (ePolyLE P vM logarithm) ≤ 1000*(R+1)^4 := by
  have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
  have hg4 : P.G^4 ≤ (R+1)^4 := Nat.pow_le_pow_left (hg.trans (Nat.le_succ R)) 4
  have hpow : P.G*P.G*(P.G*P.G) = P.G^4 := by ring
  simp only [ePolyLE, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.lett.sizeOf_spec,
    Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat, hpow]
  omega
 theorem eLevE_size_numeric (P : LP) (vM R : Nat) (logarithm : Ex)
    (hk : P.K ≤ R) (hg : P.G ≤ R) (hl : P.vl ≤ R)
    (hm : vM ≤ R) (he : sizeOf logarithm ≤ R) :
    sizeOf (eLevE P vM logarithm) ≤ 3000*(R+1)^4 := by
  have hn := LnE_size_numeric P R hk hg hl
  have hp := ePolyLE_size_numeric P vM R logarithm hk hg hl hm he
  have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
  have hg2 : P.G*P.G ≤ (R+1)^4 := by
    rw [← pow_two]
    exact (Nat.pow_le_pow_left (hg.trans (Nat.le_succ R)) 2).trans
      (Nat.pow_le_pow_right (by omega) (by decide : 2 ≤ 4))
  have hg3 : P.G*(P.G*P.G) ≤ (R+1)^4 := by
    have hpow : P.G*(P.G*P.G) = P.G^3 := by ring
    rw [hpow]
    exact (Nat.pow_le_pow_left (hg.trans (Nat.le_succ R)) 3).trans
      (Nat.pow_le_pow_right (by omega) (by decide : 3 ≤ 4))
  simp only [eLevE, tBE, Ex.add.sizeOf_spec, Ex.mul.sizeOf_spec, Ex.div.sizeOf_spec,
    Ex.lit.sizeOf_spec, Ex.var.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux
namespace Factoring.Aux
open Ex
 theorem chainMaxE_size_polynomial (K0 R : Nat) (logarithm : Ex)
    (hlog : sizeOf logarithm ≤ R) :
    ∀ (d vL vM b : Nat), vL ≤ R → vM ≤ R → b+3*d ≤ R →
      (∀ j, j ≤ d → Kb K0 j ≤ R ∧ Gs K0 j ≤ R) →
      sizeOf (chainMaxE K0 d vL vM b logarithm) ≤ (d+1)*5000*(R+1)^4
  | 0, vL, vM, b, hl, hm, hb, hp => by
    have hk : K0 ≤ R := (hp 0 (by omega)).1
    have h := eBrE_size_numeric K0 vL vM R logarithm hk hl hm hlog
    change sizeOf (eBrE K0 vL vM logarithm) ≤ _
    nlinarith
  | d+1, vL, vM, b, hl, hm, hb, hp => by
    have hj := hp d (by omega)
    have he := eLevE_size_numeric (lpOf K0 d 0 vL) vM R logarithm hj.1 hj.2 hl hm hlog
    have hn := LnE_size_numeric (lpOf K0 d 0 vL) R hj.1 hj.2 hl
    have ih := chainMaxE_size_polynomial K0 R logarithm hlog d (b+1) vM (b+3)
      (by omega) hm (by omega) (fun j hj => hp j (by omega))
    have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
    have hover : 20*b+100 ≤ 1000*(R+1)^4 := by omega
    calc
      _ ≤ sizeOf (eLevE (lpOf K0 d 0 vL) vM logarithm) +
          sizeOf (LevelEx.LnE (lpOf K0 d 0 vL)) +
          sizeOf (chainMaxE K0 d (b+1) vM (b+3) logarithm) +20*b+100 :=
        chainMaxE_size_step K0 d vL vM b logarithm
      _ ≤ 3000*(R+1)^4+1000*(R+1)^4+(d+1)*5000*(R+1)^4+1000*(R+1)^4 := by omega
      _ = _ := by ring
 theorem mlE_size_polynomial (K0 R : Nat) :
    ∀ (d vL b : Nat), vL ≤ R → b+2*d ≤ R →
      (∀ j, j ≤ d → Kb K0 j ≤ R ∧ Gs K0 j ≤ R) →
      sizeOf (mlE K0 d vL b) ≤ (d+1)*2000*(R+1)^4
  | 0, vL, b, hl, hb, hp => by
    have hbase : 1 ≤ (R+1)^4 := Nat.one_le_pow _ _ (by omega)
    simp only [mlE, Ex.lit.sizeOf_spec, sizeOf_nat]
    omega
  | d+1, vL, b, hl, hb, hp => by
    have hj := hp d (by omega)
    have hn := LnE_size_numeric (lpOf K0 d 0 vL) R hj.1 hj.2 hl
    have ih := mlE_size_polynomial K0 R d (b+1) (b+2)
      (by omega) (by omega) (fun j hj => hp j (by omega))
    have hbase : R+1 ≤ (R+1)^4 := Nat.le_self_pow (by decide) _
    have hg4 : (Gs K0 d)^4 ≤ (R+1)^4 :=
      Nat.pow_le_pow_left (hj.2.trans (Nat.le_succ R)) 4
    have hover : 2*(Gs K0 d)^4+10*vL+10*b+100 ≤ 1000*(R+1)^4 := by omega
    calc
      _ ≤ sizeOf (LevelEx.LnE (lpOf K0 d 0 vL))+sizeOf (mlE K0 d (b+1) (b+2))+
          2*(Gs K0 d)^4+10*vL+10*b+100 := mlE_size_step K0 d vL b
      _ ≤ 1000*(R+1)^4+(d+1)*2000*(R+1)^4+1000*(R+1)^4 := by omega
      _ = _ := by ring
end Factoring.Aux
namespace Factoring.Aux.Ex
 theorem log2BudgetE_size_le (budget : Nat) : sizeOf (log2BudgetE budget) ≤ 2*budget+50000 := by
  simp only [log2BudgetE, pow2, Ex.iter.sizeOf_spec, Ex.ifLt.sizeOf_spec,
    Ex.var.sizeOf_spec, Ex.lit.sizeOf_spec, Ex.prod.sizeOf_spec, Ex.add.sizeOf_spec, sizeOf_nat]
  omega
end Factoring.Aux.Ex
namespace TensorBoundaryBounds
open Factoring.Aux Ex
 theorem scheduled_syntax_level_parameters (n L : Nat) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    ellOf L ≤ 10*n ∧ ∀ j, j ≤ ellOf L → Kb K0u j ≤ J ∧ Gs K0u j ≤ J := by
  obtain ⟨hd, hg, _, _⟩ := edge_chain_uniform_parameters n 0 L (Nat.zero_le _) hL
  refine ⟨hd, fun j hj => ?_⟩
  have hgj := (Gs_mono K0u (by decide) hj).trans hg
  exact ⟨(K_le_G _).trans hgj, hgj⟩
 theorem edge_chainMaxE_size_uniform (n L : Nat) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    let R := J+30*n+2*(380+66*(n+1))+50014
    sizeOf (chainMaxE K0u (ellOf L) 12 13 14 (log2BudgetE (380+66*(n+1)))) ≤
      (10*n+1)*5000*(R+1)^4 := by
  let J := 3*(48+10*n)^8
  let R := J+30*n+2*(380+66*(n+1))+50014
  obtain ⟨hd, hp⟩ := scheduled_syntax_level_parameters n L hL
  have hj : J ≤ R := by dsimp only [R]; omega
  have hlog : sizeOf (log2BudgetE (380+66*(n+1))) ≤ R :=
    (log2BudgetE_size_le _).trans (by dsimp only [R]; omega)
  have h := chainMaxE_size_polynomial K0u R _ hlog (ellOf L) 12 13 14
    (by dsimp only [R]; omega) (by dsimp only [R]; omega)
    (by dsimp only [R]; omega)
    (fun j hle => ⟨((hp j hle).1).trans hj, ((hp j hle).2).trans hj⟩)
  exact h.trans (by gcongr)
 theorem edge_mlE_size_uniform (n L : Nat) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    let R := J+30*n+2*(380+66*(n+1))+50014
    sizeOf (mlE K0u (ellOf L) 12 13) ≤ (10*n+1)*2000*(R+1)^4 := by
  let J := 3*(48+10*n)^8
  let R := J+30*n+2*(380+66*(n+1))+50014
  obtain ⟨hd, hp⟩ := scheduled_syntax_level_parameters n L hL
  have hj : J ≤ R := by dsimp only [R]; omega
  have h := mlE_size_polynomial K0u R (ellOf L) 12 13
    (by dsimp only [R]; omega) (by dsimp only [R]; omega)
    (fun j hle => ⟨((hp j hle).1).trans hj, ((hp j hle).2).trans hj⟩)
  exact h.trans (by gcongr)
end TensorBoundaryBounds
