import ECDLP.L81_Bdd
import FactoringAux.EngineRd
/-! Little-endian decoder cost for arbitrary array contents via existing normalization laws. Not the collector format parser. -/
namespace ECDLP.L76
open Factoring.Aux Factoring.Aux.Ex
theorem RdN_valE (k t x y : Nat) : Ex.RdN false (valE (.var k) t x y) := by
  simp [valE,nbitW,bitRd,Ex.RdN,Ex.isZ]

theorem valE_cost_arbitrary_arrays (k t x y : Nat)
    (hxk : x ≠ k) (hyk : y ≠ k) (hxy : x ≠ y)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (V : Nat)
    (h2 : 2 ≤ V) (hk : σ k ≤ V) (hv : numCells (A t) 1 (σ k) ≤ V) :
    Ex.cost σ A (valE (.var k) t x y) ≤
      (64*(V+1)^3)^(Ex.dp (valE (.var k) t x y)) := by
  have heq := eval_cost_normA (RdN_valE k t x y) σ A
  have hn : numCells (normA A t) 1 (σ k) ≤ V := by
    rw [← eval_valE k t x y hxk hyk hxy, ← heq.1,
      eval_valE k t x y hxk hyk hxy]
    exact hv
  rw [heq.2]
  exact cost_le_of_Bdd (normA A) _ σ
    (ECDLP.L81.bdd_valE k t x y hxk hyk hxy (normA_le A) h2 hk hn)
end ECDLP.L76

namespace ECDLP.L76
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem dp_valE (k t x y : Nat) : Ex.dp (valE (.var k) t x y) = 9 := by
  simp [valE,nbitW,bitRd,Ex.dp]

theorem compiled_valE_spec (k a x y d tmp : Nat)
    (hxk : x ≠ k) (hyk : y ≠ k) (hxy : x ≠ y)
    (hkTmp : k < tmp) (hxTmp : x < tmp) (hyTmp : y < tmp) (hd : d < tmp)
    (st : St) (V : Nat) (h2 : 2 ≤ V) (hk : st.sc k ≤ V)
    (hv : numCells (st.ar a) 1 (st.sc k) ≤ V) :
    Wr (Ex.comp (valE (.var k) a x y) d tmp) st d tmp
      (numCells (st.ar a) 1 (st.sc k)) ((64*(V+1)^3)^9) := by
  have hVB : Ex.VB tmp (valE (.var k) a x y) := by
    simp [valE,nbitW,bitRd,Ex.VB,hkTmp,hxTmp,hyTmp]
  have h := Ex.comp_spec (valE (.var k) a x y) d tmp st hVB hd
  rw [eval_valE k a x y hxk hyk hxy] at h
  have hc := valE_cost_arbitrary_arrays k a x y hxk hyk hxy st.sc st.ar V h2 hk hv
  rw [dp_valE] at hc
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans hc⟩
end ECDLP.L76
