import ECDLPLogarithmCost

namespace Factoring.Aux.Ex

theorem eval_log2E_lett (σ : Nat → Nat) (A : Nat → Nat → Nat) (e : Ex) :
    eval σ A (.lett 0 e log2E) = Nat.log 2 (eval σ A e) := by
  rw [eval_lett, eval_log2E, Function.update_self]

theorem log2E_lett_bdd (σ : Nat → Nat) (A : Nat → Nat → Nat) (e : Ex)
    {V : Nat} (he : Bdd V σ A e) (hV : 2*(eval σ A e+1) ≤ V) :
    Bdd V σ A (.lett 0 e log2E) :=
  SB.B_lett he (log2E_bdd _ A (by simpa only [Function.update_self] using hV))
end Factoring.Aux.Ex

namespace ECDLP.L60.NetFamily
open Factoring.Aux Ex

/-- Exact ePoly arithmetic; registers 0..4 hold n,K,g,mb,nodes(n). -/
def ePolyE : Ex :=
  .mul (.add (.var 2) (.lit 4))
    (.add (.lett 0
      (.add (.add (.add (.add (.add (.var 3) (.mul (.lit 16) (.var 0)))
        (.var 1)) (.var 2)) (.var 4)) (.lit 64)) log2E) (.lit 1))

theorem eval_ePolyE (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A ePolyE = (σ 2+4)*(Nat.log 2 (σ 3+16*σ 0+σ 1+σ 2+σ 4+64)+1) := by
  simp only [ePolyE, Ex.eval, eval_log2E, Function.update_self]

theorem ePolyE_bdd (σ : Nat → Nat) (A : Nat → Nat → Nat) (R : Nat)
    (h : ∀ i < 5, σ i ≤ R) : Bdd (512*(R+1)^2) σ A ePolyE := by
  have h0 := h 0 (by decide)
  have h1 := h 1 (by decide)
  have h2 := h 2 (by decide)
  have h3 := h 3 (by decide)
  have h4 := h 4 (by decide)
  have hR : R ≤ 512*(R+1)^2 := by nlinarith
  have harg : σ 3+16*σ 0+σ 1+σ 2+σ 4+64 ≤ 20*R+64 := by omega
  have hlog := Nat.log_le_self 2 (σ 3+16*σ 0+σ 1+σ 2+σ 4+64)
  unfold ePolyE
  apply SB.B_mul
  · simp only [Ex.Bdd, Ex.eval]
    exact ⟨by omega, by nlinarith, by nlinarith⟩
  · apply SB.B_add
    · apply log2E_lett_bdd
      · simp only [Ex.Bdd, Ex.eval]
        repeat' apply And.intro
        all_goals nlinarith
      · simp only [Ex.eval]
        nlinarith
    · exact SB.B_lit (by nlinarith)
    · rw [eval_log2E_lett]
      simp only [Ex.eval]
      nlinarith
  · simp only [Ex.eval, eval_log2E, Function.update_self]
    calc
      _ ≤ (R+4)*(20*R+65) := Nat.mul_le_mul (by omega) (by omega)
      _ ≤ 512*(R+1)^2 := by nlinarith

theorem ePolyE_cost_polynomial (σ : Nat → Nat) (A : Nat → Nat → Nat) (R : Nat)
    (h : ∀ i < 5, σ i ≤ R) :
    cost σ A ePolyE ≤ (64*(512*(R+1)^2+1)^3)^dp ePolyE :=
  cost_le_of_Bdd A ePolyE σ (ePolyE_bdd σ A R h)

theorem eval_ePolyE_family (F : NetFamily) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h : σ 4 = F.nodes (σ 0)) :
    eval σ A ePolyE = F.ePoly (σ 1) (σ 2) (σ 0) (σ 3) := by
  rw [eval_ePolyE, h]
  rfl
end ECDLP.L60.NetFamily
