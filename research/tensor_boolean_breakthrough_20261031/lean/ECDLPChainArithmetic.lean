import ECDLPMlogArithmeticCost
import ECDLPBoundedLogarithm
import FactoringAux.UniExpChain

namespace Factoring.Aux
open Ex

/-- Existing brute-force exponent arithmetic, with L and mb in registers. -/
def eBrE (K vL vM : Nat) (logarithm : Ex := log2E) : Ex :=
  .add (.mul (.var vL) (.lit (K*K)))
    (.mul (.lit 2) (.add (.lett 0
      (.add (.add (.var vM) (.lit K)) (.lit 64)) logarithm) (.lit 1)))

theorem eval_eBrE (K vL vM : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (eBrE K vL vM) = eBr K (σ vL) (σ vM) := by
  simp only [eBrE, Ex.eval, eval_log2E, Function.update_self, eBr]

/-- Existing polynomial exponent of a level, using the existing logarithm. -/
def ePolyLE (P : LP) (vM : Nat) (logarithm : Ex := log2E) : Ex :=
  .mul (.lit (P.G*P.G*(P.G*P.G)+9))
    (.add (.lett 0
      (.add (.add (.add (.add (.var P.vl) (.var vM)) (.lit P.K)) (.lit P.G)) (.lit 64))
      logarithm) (.lit 1))

theorem eval_ePolyLE (P : LP) (vM : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (ePolyLE P vM) = ePolyL P.K P.G (σ P.vl) (σ vM) := by
  simp only [ePolyLE, Ex.eval, eval_log2E, Function.update_self, ePolyL]

/-- Exact original level exponent; its named components are unchanged. -/
def eLevE (P : LP) (vM : Nat) (logarithm : Ex := log2E) : Ex :=
  .add (.add (.add (.add (.add
    (.mul (.mul (.var P.vl) (.lit (P.G*(P.G*P.G))))
      (.div (.lit (2*P.G)) (.lit P.K)))
    (.mul (.var P.vl) (.lit (P.G*(P.G*P.G)))))
    (.mul (.lit 3) (.mul (.var P.vl) (.lit (P.G*P.G)))))
    (.mul (.lit 7) (tBE P.vl)))
    (.mul (LevelEx.LnE P) (.lit P.K)))
    (ePolyLE P vM logarithm)

theorem eval_eLevE (P : LP) (vM : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (eLevE P vM) = eLev P.K P.G (σ P.vl) (σ vM) := by
  have hn := LevelEx.eval_LnE (P := P) (A := A) (lam := σ P.vl) (σ := σ) rfl
  have ht := eval_tBE (vl := P.vl) (A := A) (lam := σ P.vl) (σ' := σ) rfl
  simp only [eLevE, Ex.eval, eval_ePolyLE, hn, ht, eLev]

/-- Evaluate each recursive result once and compare stored exponents. -/
def chainMaxE (K0 d vL vM b : Nat) (logarithm : Ex := log2E) : Ex :=
  match d with
  | 0 => eBrE K0 vL vM logarithm
  | d+1 =>
      .lett b (eLevE (lpOf K0 d 0 vL) vM logarithm)
        (.lett (b+1) (LevelEx.LnE (lpOf K0 d 0 vL))
          (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3) logarithm)
            (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b))))

theorem eval_chainMaxE (K0 : Nat) (A : Nat → Nat → Nat) :
    ∀ (d vL vM b : Nat) (σ : Nat → Nat), vL < b → vM < b →
      eval σ A (chainMaxE K0 d vL vM b) = chainMax (σ vM) K0 d (σ vL)
  | 0, vL, vM, b, σ, _, _ => by
      simpa only [chainMaxE, chainMax, Kb] using eval_eBrE K0 vL vM σ A
  | d+1, vL, vM, b, σ, hL, hM => by
      let K := Kb K0 d
      let G := Gs K0 d
      let current := eLev K G (σ vL) (σ vM)
      let next := Lnext K G (σ vL)
      let σ1 := Function.update σ b current
      let σ2 := Function.update σ1 (b+1) next
      have h1L : σ1 vL = σ vL := by
        exact Function.update_of_ne (by omega : vL ≠ b) _ _
      have h2M : σ2 vM = σ vM := by
        dsimp only [σ2, σ1]
        rw [Function.update_of_ne (by omega : vM ≠ b+1),
          Function.update_of_ne (by omega : vM ≠ b)]
      have h2L : σ2 (b+1) = next := Function.update_self _ _ _
      have h2b : σ2 b = current := by
        dsimp only [σ2, σ1]
        rw [Function.update_of_ne (by omega : b ≠ b+1), Function.update_self]
      have hn : eval σ1 A (LevelEx.LnE (lpOf K0 d 0 vL)) = next :=
        LevelEx.eval_LnE (P := lpOf K0 d 0 vL) (A := A) (lam := σ vL) h1L
      have ih := eval_chainMaxE K0 A d (b+1) vM (b+3) σ2 (by omega) (by omega)
      have hv : eval σ2 A (chainMaxE K0 d (b+1) vM (b+3)) =
          chainMax (σ vM) K0 d next := by simpa only [h2M, h2L] using ih
      rw [chainMaxE, eval_lett, eval_eLevE]
      change eval σ1 A (.lett (b+1) (LevelEx.LnE (lpOf K0 d 0 vL))
        (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3))
          (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b)))) =
        max current (chainMax (σ vM) K0 d next)
      rw [eval_lett, hn]
      change eval σ2 A (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3))
        (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b))) = _
      rw [eval_lett, hv]
      simp only [Ex.eval, Function.update_self,
        Function.update_of_ne (by omega : b ≠ b+2), h2b]
      split_ifs with h
      · exact (max_eq_right h.le).symm
      · exact (max_eq_left (Nat.le_of_not_gt h)).symm

/-- Three lexical bindings and one stored-value maximum add 45 source units. -/
theorem chainMaxE_step_cost (K0 d vL vM b : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (logarithm : Ex := log2E) :
    let current := eLevE (lpOf K0 d 0 vL) vM logarithm
    let next := LevelEx.LnE (lpOf K0 d 0 vL)
    let σ1 := Function.update σ b (eval σ A current)
    let σ2 := Function.update σ1 (b+1) (eval σ1 A next)
    cost σ A (chainMaxE K0 (d+1) vL vM b logarithm) =
      cost σ A current + cost σ1 A next +
      cost σ2 A (chainMaxE K0 d (b+1) vM (b+3) logarithm) + 45 := by
  simp only [chainMaxE, cost, ite_self]
  omega

end Factoring.Aux



namespace Factoring.Aux
open Ex
/-- A chosen logarithm block is consumed only at the original brute-force input. -/
theorem eval_eBrE_of_log (K vL vM : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (logarithm : Ex)
    (hlog : eval (Function.update σ 0 (σ vM+K+64)) A logarithm =
      Nat.log 2 (σ vM+K+64)) :
    eval σ A (eBrE K vL vM logarithm) = eBr K (σ vL) (σ vM) := by
  simp only [eBrE, Ex.eval, hlog, eBr]

theorem eval_ePolyLE_of_log (P : LP) (vM : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (logarithm : Ex)
    (hlog : eval (Function.update σ 0 (σ P.vl+σ vM+P.K+P.G+64)) A logarithm =
      Nat.log 2 (σ P.vl+σ vM+P.K+P.G+64)) :
    eval σ A (ePolyLE P vM logarithm) = ePolyL P.K P.G (σ P.vl) (σ vM) := by
  simp only [ePolyLE, Ex.eval, hlog, ePolyL]

theorem eval_eLevE_of_log (P : LP) (vM : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (logarithm : Ex)
    (hlog : eval (Function.update σ 0 (σ P.vl+σ vM+P.K+P.G+64)) A logarithm =
      Nat.log 2 (σ P.vl+σ vM+P.K+P.G+64)) :
    eval σ A (eLevE P vM logarithm) = eLev P.K P.G (σ P.vl) (σ vM) := by
  have hn := LevelEx.eval_LnE (P := P) (A := A) (lam := σ P.vl) (σ := σ) rfl
  have ht := eval_tBE (vl := P.vl) (A := A) (lam := σ P.vl) (σ' := σ) rfl
  have hp := eval_ePolyLE_of_log P vM σ A logarithm hlog
  simp only [eLevE, Ex.eval, hp, hn, ht, eLev]
end Factoring.Aux

namespace Factoring.Aux
open Ex
/-- A sufficient fixed budget preserves the entire executing chain maximum. -/
theorem eval_chainMaxE_budget (K0 W Gm mb budget : Nat) (hK : 48 ≤ K0)
    (A : Nat → Nat → Nat) (hbudget : Nat.log 2 (W+mb+2*Gm+64) ≤ budget) :
    ∀ (d vL vM b : Nat) (σ : Nat → Nat),
      Kb K0 d ≤ Gm →
      Kb K0 d^2*σ vL+2*d*(Gm*Gm*(Gm*Gm)) ≤ W →
      σ vM = mb → vL < b → vM < b →
      eval σ A (chainMaxE K0 d vL vM b (log2BudgetE budget)) =
        chainMax (σ vM) K0 d (σ vL)
  | 0, vL, vM, b, σ, hGm, _, hm, _, _ => by
      have hk : K0 ≤ Gm := hGm
      have harg : σ vM+K0+64 ≤ W+mb+2*Gm+64 := by omega
      have hlog := eval_log2BudgetE budget (Function.update σ 0 (σ vM+K0+64)) A
        (by simpa only [Function.update_self] using (Nat.log_mono_right harg).trans hbudget)
      simpa only [chainMaxE, chainMax, Kb] using
        eval_eBrE_of_log K0 vL vM σ A (log2BudgetE budget)
          (by simpa only [Function.update_self] using hlog)
  | d+1, vL, vM, b, σ, hGm, hW, hm, hL, hM => by
      obtain ⟨hKGm, hchild, hLW, hGGm, _⟩ :=
        weighted_chain_step K0 W Gm d (σ vL) hK hGm hW
      let K := Kb K0 d
      let G := Gs K0 d
      let current := eLev K G (σ vL) (σ vM)
      let next := Lnext K G (σ vL)
      let σ1 := Function.update σ b current
      let σ2 := Function.update σ1 (b+1) next
      have h1L : σ1 vL = σ vL := by
        exact Function.update_of_ne (by omega : vL ≠ b) _ _
      have h2M : σ2 vM = σ vM := by
        dsimp only [σ2, σ1]
        rw [Function.update_of_ne (by omega : vM ≠ b+1),
          Function.update_of_ne (by omega : vM ≠ b)]
      have h2L : σ2 (b+1) = next := Function.update_self _ _ _
      have h2b : σ2 b = current := by
        dsimp only [σ2, σ1]
        rw [Function.update_of_ne (by omega : b ≠ b+1), Function.update_self]
      have hn : eval σ1 A (LevelEx.LnE (lpOf K0 d 0 vL)) = next :=
        LevelEx.eval_LnE (P := lpOf K0 d 0 vL) (A := A) (lam := σ vL) h1L
      have ih := eval_chainMaxE_budget K0 W Gm mb budget hK A hbudget
        d (b+1) vM (b+3) σ2 hKGm
        (by simpa only [h2L, next, K, G] using hchild)
        (h2M.trans hm) (by omega) (by omega)
      have hv : eval σ2 A (chainMaxE K0 d (b+1) vM (b+3) (log2BudgetE budget)) =
          chainMax (σ vM) K0 d next := by simpa only [h2M, h2L] using ih
      have harg : σ vL+σ vM+K+G+64 ≤ W+mb+2*Gm+64 := by
        change Kb K0 d ≤ Gm at hKGm
        change Gs K0 d ≤ Gm at hGGm
        dsimp only [K, G]
        omega
      have hlog := eval_log2BudgetE budget
        (Function.update σ 0 (σ vL+σ vM+K+G+64)) A
        (by simpa only [Function.update_self] using
          (Nat.log_mono_right harg).trans hbudget)
      have hev := eval_eLevE_of_log (lpOf K0 d 0 vL) vM σ A (log2BudgetE budget)
        (by simpa only [Function.update_self, lpOf, K, G] using hlog)
      rw [chainMaxE, eval_lett, hev]
      change eval σ1 A (.lett (b+1) (LevelEx.LnE (lpOf K0 d 0 vL))
        (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3) (log2BudgetE budget))
          (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b)))) =
        max current (chainMax (σ vM) K0 d next)
      rw [eval_lett, hn]
      change eval σ2 A (.lett (b+2) (chainMaxE K0 d (b+1) vM (b+3) (log2BudgetE budget))
        (.ifLt (.var b) (.var (b+2)) (.var (b+2)) (.var b))) = _
      rw [eval_lett, hv]
      simp only [Ex.eval, Function.update_self,
        Function.update_of_ne (by omega : b ≠ b+2), h2b]
      split_ifs with h
      · exact (max_eq_right h.le).symm
      · exact (max_eq_left (Nat.le_of_not_gt h)).symm

end Factoring.Aux

namespace TensorBoundaryBounds
/-- Numeric envelope of the existing scheduled-chain logarithm arguments. -/
theorem chain_log_argument_polynomial (n Jc : Nat) (hJc : 3*48^8 ≤ Jc) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let Wc := 400000000*(1+Jc)+20*Jc^4
    let Bc := 29+40*Jc^4*(Wc+1)
    W+(20*n+40*n*J^4*(W+1)+9)+2*J+64 ≤
      (Wc+Bc+2*Jc+64)*(n+1)^66 := by
  let t := n+1
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let Wc := 400000000*(1+Jc)+20*Jc^4
  let Bc := 29+40*Jc^4*(Wc+1)
  change W+(20*n+40*n*J^4*(W+1)+9)+2*J+64 ≤ (Wc+Bc+2*Jc+64)*t^66
  have ht : 1 ≤ t := by dsimp [t]; omega
  have hnt : n ≤ t := by dsimp [t]; omega
  have hj : J ≤ Jc*t^8 := calc
    J ≤ 3*(48*t)^8 := by dsimp [J]; gcongr; dsimp [t]; omega
    _ = (3*48^8)*t^8 := by ring
    _ ≤ Jc*t^8 := Nat.mul_le_mul_right _ hJc
  have ht8 : 1 ≤ t^8 := Nat.one_le_pow 8 t ht
  have hplus : 1+J ≤ (1+Jc)*t^8 := calc
    1+J ≤ t^8+Jc*t^8 := Nat.add_le_add ht8 hj
    _ = (1+Jc)*t^8 := by ring
  have hw : W ≤ Wc*t^33 := calc
    W ≤ 10000000*t*(40*t)*((1+Jc)*t^8)+20*t*(Jc*t^8)^4 := by
      dsimp only [W]
      gcongr
      · dsimp [t]; omega
    _ = 400000000*(1+Jc)*t^10+20*Jc^4*t^33 := by ring
    _ ≤ 400000000*(1+Jc)*t^33+20*Jc^4*t^33 := by
      exact Nat.add_le_add
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right ht (by decide : 10 ≤ 33))) le_rfl
    _ = Wc*t^33 := by dsimp [Wc]; ring
  have ht33 : 1 ≤ t^33 := Nat.one_le_pow 33 t ht
  have hwplus : W+1 ≤ (Wc+1)*t^33 := calc
    W+1 ≤ Wc*t^33+t^33 := Nat.add_le_add hw ht33
    _ = (Wc+1)*t^33 := by ring
  have hb : 20*n+40*n*J^4*(W+1)+9 ≤ Bc*t^66 := calc
    _ ≤ 20*t+40*t*(Jc*t^8)^4*((Wc+1)*t^33)+9 := by gcongr
    _ = 20*t+40*Jc^4*(Wc+1)*t^66+9 := by ring
    _ ≤ 20*t^66+40*Jc^4*(Wc+1)*t^66+9*t^66 := by
      have h1 : t ≤ t^66 := Nat.le_self_pow (by decide : 66 ≠ 0) t
      have h9 : 9 ≤ 9*t^66 := by
        simpa only [Nat.mul_one] using Nat.mul_le_mul_left 9 (Nat.one_le_pow 66 t ht)
      exact Nat.add_le_add (Nat.add_le_add (Nat.mul_le_mul_left 20 h1) le_rfl) h9
    _ = Bc*t^66 := by dsimp [Bc]; ring
  calc
    _ ≤ Wc*t^33+Bc*t^66+2*(Jc*t^8)+64 := by gcongr
    _ ≤ Wc*t^66+Bc*t^66+2*(Jc*t^66)+64*t^66 := by
      have h64 : 64 ≤ 64*t^66 := by
        simpa only [Nat.mul_one] using Nat.mul_le_mul_left 64 (Nat.one_le_pow 66 t ht)
      exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
        (Nat.mul_le_mul_left Wc (Nat.pow_le_pow_right ht (by decide : 33 ≤ 66))) le_rfl)
        (Nat.mul_le_mul_left 2 (Nat.mul_le_mul_left Jc
          (Nat.pow_le_pow_right ht (by decide : 8 ≤ 66))))) h64
    _ = (Wc+Bc+2*Jc+64)*t^66 := by ring
end TensorBoundaryBounds

namespace TensorBoundaryBounds
/-- The concrete linear budget, once the caller's numeric envelope is supplied. -/
theorem chain_log_budget380 (n x : Nat)
    (hx : let J := 3*(48+10*n)^8
      let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
      x ≤ W+(20*n+40*n*J^4*(W+1)+9)+2*J+64) :
    Nat.log 2 x ≤ 380+66*(n+1) := by
  let Jc := 3*48^8
  let Wc := 400000000*(1+Jc)+20*Jc^4
  let Bc := 29+40*Jc^4*(Wc+1)
  let C := Wc+Bc+2*Jc+64
  have hp : x ≤ C*(n+1)^66 :=
    hx.trans (chain_log_argument_polynomial n Jc le_rfl)
  have hc : Nat.log 2 C+1 = 380 := by decide
  have h := Factoring.Aux.log_two_le_polynomial_budget x C n 66 hp
  rw [hc] at h
  exact h
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- Uniform bound for the actual family modulus-bit parameter. -/
theorem edge_chain_mbn_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    (edgeFamily r).mbn K0u (ellOf L) L ≤ 20*n+40*n*J^4*(W+1)+9 := by
  let d := ellOf L
  let init := (edgeFamily r).Ltop (Kb K0u d) (Gs K0u d) L
  let mb := (edgeFamily r).mbn K0u d L
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  obtain ⟨hell, hG, _, hi⟩ := edge_chain_uniform_parameters n r L hr hL
  have hkg : Kb K0u d ≤ J := (K_le_G (Kb K0u d)).trans hG
  have hm := mlogN_le K0u W J (by decide) d init hkg hi
  have e4 : J*J*(J*J) = J^4 := by ring
  rw [e4] at hm
  have hm' : mlogN K0u d init ≤ 2*(10*n)*J^4*(W+1) := hm.trans (by gcongr)
  have hmb : mb ≤ 20*n+40*n*J^4*(W+1)+9 := calc
    mb = 2*L+2*mlogN K0u d init+9 := by
      dsimp only [mb, NetFamily.mbn, NetFamily.Mof, init]
      ring
    _ ≤ 2*(10*n)+2*(2*(10*n)*J^4*(W+1))+9 :=
      Nat.add_le_add_right (Nat.add_le_add (Nat.mul_le_mul_left 2 hL)
        (Nat.mul_le_mul_left 2 hm')) 9
    _ = _ := by ring
  exact hmb

/-- The linear budget covers every logarithm argument in the actual family size recurrence. -/
theorem edge_chain_log_budget (n r L j : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (hj : j ≤ ellOf L) :
    let d := ellOf L
    let init := (edgeFamily r).Ltop (Kb K0u d) (Gs K0u d) L
    let mb := (edgeFamily r).mbn K0u d L
    Nat.log 2 (iterF (fun k y => Lnext (Kb K0u (d-k-1)) (Gs K0u (d-k-1)) y) init j +
      mb+Kb K0u (d-j-1)+Gs K0u (d-j-1)+64) ≤ 380+66*(n+1) := by
  let d := ellOf L
  let init := (edgeFamily r).Ltop (Kb K0u d) (Gs K0u d) L
  let mb := (edgeFamily r).mbn K0u d L
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  obtain ⟨hell, hG, _, hi⟩ := edge_chain_uniform_parameters n r L hr hL
  have harg := weighted_chain_log_argument K0u W J d init mb j (by decide) hG hi hj
  have hmb := edge_chain_mbn_uniform n r L hr hL
  change mb ≤ 20*n+40*n*J^4*(W+1)+9 at hmb
  apply chain_log_budget380
  change _ ≤ W+(20*n+40*n*J^4*(W+1)+9)+2*J+64
  exact harg.trans (by omega)

end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- The bounded-log executing chain equals the original arithmetic on loaded family inputs. -/
theorem edge_chainMaxE_budget_eval (n r L vL vM b : Nat)
    (hr : r ≤ n) (hL : L ≤ 10*n) (hvl : vL < b) (hvm : vM < b)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hinput : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L)
    (hmbinput : σ vM = (edgeFamily r).mbn K0u (ellOf L) L) :
    eval σ A (chainMaxE K0u (ellOf L) vL vM b (log2BudgetE (380+66*(n+1)))) =
      chainMax ((edgeFamily r).mbn K0u (ellOf L) L) K0u (ellOf L)
        ((edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let mb := (edgeFamily r).mbn K0u (ellOf L) L
  obtain ⟨_, hG, _, hi⟩ := edge_chain_uniform_parameters n r L hr hL
  have hmb := edge_chain_mbn_uniform n r L hr hL
  have hb : Nat.log 2 (W+mb+2*J+64) ≤ 380+66*(n+1) := by
    apply chain_log_budget380
    change W+mb+2*J+64 ≤ W+(20*n+40*n*J^4*(W+1)+9)+2*J+64
    change mb ≤ 20*n+40*n*J^4*(W+1)+9 at hmb
    omega
  have h := eval_chainMaxE_budget K0u W J mb (380+66*(n+1)) (by decide) A hb
    (ellOf L) vL vM b σ ((K_le_G _).trans hG)
    (by simpa only [hinput] using hi) hmbinput hvl hvm
  simpa only [hinput, hmbinput] using h
end TensorBoundaryBounds
