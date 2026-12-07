import ECDLPChainInput
import FactoringAux.EngineVBMain
namespace Factoring.Aux
open Ex
namespace LevelEx
theorem LnE_vb_of_vl (P : LP) (t : Nat) (h : P.vl < t) : VB t (LnE P) := by
  simp only [LnE, VB, h, and_self]
end LevelEx
namespace Ex
theorem log2BudgetE_vb (budget t : Nat) (ht : 913 ≤ t) : VB t (log2BudgetE budget) := by
  have h0 : 0 < t := by omega
  have h910 : 910 < t := by omega
  have h911 : 911 < t := by omega
  have h912 : 912 < t := by omega
  simp only [log2BudgetE, pow2, VB, h0, h910, h911, h912, and_self]
end Ex
theorem eBrE_vb (K vL vM t : Nat) (logarithm : Ex)
    (ht : 0 < t) (hL : vL < t) (hM : vM < t) (hl : VB t logarithm) :
    VB t (eBrE K vL vM logarithm) := by
  simp only [eBrE, VB, ht, hL, hM, hl, and_self]
theorem ePolyLE_vb (P : LP) (vM t : Nat) (logarithm : Ex)
    (ht : 0 < t) (hL : P.vl < t) (hM : vM < t) (hl : VB t logarithm) :
    VB t (ePolyLE P vM logarithm) := by
  simp only [ePolyLE, VB, ht, hL, hM, hl, and_self]
theorem eLevE_vb (P : LP) (vM t : Nat) (logarithm : Ex)
    (ht : 0 < t) (hL : P.vl < t) (hM : vM < t) (hl : VB t logarithm) :
    VB t (eLevE P vM logarithm) := by
  have hn := LevelEx.LnE_vb_of_vl P t hL
  have hp := ePolyLE_vb P vM t logarithm ht hL hM hl
  simp only [eLevE, VB, tBE, hn, hp, hL, and_self]
theorem chainMaxE_vb (K0 : Nat) (logarithm : Ex) (t : Nat)
    (ht : 0 < t) (hl : VB t logarithm) :
    ∀ (d vL vM b : Nat), vL < t → vM < t → b+3*d ≤ t →
      VB t (chainMaxE K0 d vL vM b logarithm)
  | 0, vL, vM, b, hL, hM, _ => eBrE_vb K0 vL vM t logarithm ht hL hM hl
  | d+1, vL, vM, b, hL, hM, hb => by
    have he := eLevE_vb (lpOf K0 d 0 vL) vM t logarithm ht hL hM hl
    have hn := LevelEx.LnE_vb_of_vl (lpOf K0 d 0 vL) t hL
    have ih := chainMaxE_vb K0 logarithm t ht hl d (b+1) vM (b+3) (by omega) hM (by omega)
    simp only [chainMaxE, VB, he, hn, ih, true_and]
    omega
theorem mbnE_vb (K0 d vN vL b t : Nat) (hN : vN < t) (hL : vL < t)
    (hb : b+2*d ≤ t) : VB t (mbnE K0 d vN vL b) := by
  have hm := mlE_vb K0 d vL b t hL hb
  simp only [mbnE, VB, hm, hN, and_self]
theorem zCE_vb (K0 d vN vL b budget t : Nat) (hN : vN < t) (hL : vL < t)
    (hb : b+1+3*d ≤ t) (ht : 913 ≤ t) : VB t (zCE K0 d vN vL b budget) := by
  have hm := mbnE_vb K0 d vN vL b t hN hL (by omega)
  have hc := chainMaxE_vb K0 (log2BudgetE budget) t (by omega)
    (log2BudgetE_vb budget t ht) d vL b (b+1) hL (by omega) hb
  simp only [zCE, VB, hm, hc, and_true]
  omega
end Factoring.Aux

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 Factoring.Aux.Copied.PLib
/-- Existing compiler, actual caller, explicit temporary registers, combined command-cost bound. -/
theorem edge_zCE_comp_spec (n r L vN vL b : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (st : St) (hb : vL < b) (hN : st.sc vN = L)
    (hi : st.sc vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let t := max 913 (max (vN+1) (max (vL+1) (b+1+3*ellOf L)))
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let B := 20*n+40*n*J^4*(W+1)+9
    let R := J+W+B
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    Wr (comp (zCE K0u (ellOf L) vN vL b (380+66*(n+1))) 0 t) st 0 t
      ((edgeFamily r).zC (ellOf L) L)
      (U+12*B+100*n+110+(10*n+1)*((64*(8*R+131)^3)^dp log2E+8000*(R+1)^6+53)) := by
  let t := max 913 (max (vN+1) (max (vL+1) (b+1+3*ellOf L)))
  have hv := zCE_vb K0u (ellOf L) vN vL b (380+66*(n+1)) t
    (by dsimp only [t]; omega) (by dsimp only [t]; omega)
    (by dsimp only [t]; omega) (by dsimp only [t]; omega)
  have hw := comp_spec (zCE K0u (ellOf L) vN vL b (380+66*(n+1))) 0 t st hv
    (by dsimp only [t]; omega)
  have he := edge_zCE_eval n r L vN vL b hr hL st.sc st.ar hb hN hi
  have hc := edge_zCE_cost_uniform n r L vN vL b hr hL st.sc st.ar hb hN hi
  exact ⟨hw.1.trans he, hw.2.1, hw.2.2.1, hw.2.2.2.trans hc⟩
end TensorBoundaryBounds
