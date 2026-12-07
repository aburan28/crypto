import ECDLP.L60_Exp3
import ECDLPExponentPolynomialCost

namespace Factoring.Aux.Ex
/-- The five original zP terms, using already computed family components. -/
def zPFromComponentsE (ell g4 w mb n k g : Ex) : Ex :=
  .add (.add (.add (.add
    (.mul (.mul ell g4) (.add (.lett 0 (.add w (.lit 1)) log2E) (.lit 1)))
    (.add (.lett 0 mb log2E) (.lit 1)))
    (.add (.lett 0 (.add (.add n ell) (.lit 64)) log2E) (.lit 1)))
    (.mul (.lit 40) (.add (.lett 0 k log2E) (.lit 1))))
    (.mul (.add g (.lit 50)) (.add (.lett 0 (.add k (.lit 2)) log2E) (.lit 1)))

theorem eval_zPFromComponentsE (ell g4 w mb n k g : Ex)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (zPFromComponentsE ell g4 w mb n k g) =
      eval σ A ell * eval σ A g4 * (Nat.log 2 (eval σ A w+1)+1) +
      (Nat.log 2 (eval σ A mb)+1) +
      (Nat.log 2 (eval σ A n+eval σ A ell+64)+1) +
      40*(Nat.log 2 (eval σ A k)+1) +
      (eval σ A g+50)*(Nat.log 2 (eval σ A k+2)+1) := by
  simp only [zPFromComponentsE, eval, eval_log2E, Function.update_self]
end Factoring.Aux.Ex

namespace ECDLP.L60.NetFamily
open Factoring.Aux Ex
theorem eval_zPFromComponentsE_family (F : NetFamily) (l N : Nat)
    (ell g4 w mb n k g : Ex) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (he : eval σ A ell = l) (h4 : eval σ A g4 = Gm4 K0u l)
    (hw : eval σ A w = F.Wn K0u l N) (hm : eval σ A mb = F.mbn K0u l N)
    (hn : eval σ A n = N) (hk : eval σ A k = Kb K0u l)
    (hg : eval σ A g = Gs K0u l) :
    eval σ A (zPFromComponentsE ell g4 w mb n k g) = F.zP l N := by
  rw [eval_zPFromComponentsE, he, h4, hw, hm, hn, hk, hg]
  rfl
end ECDLP.L60.NetFamily


namespace Factoring.Aux.Ex
open SB
/-- Numeric budget for the five polynomial terms, independent of expression syntax. -/
theorem zP_component_budget (R : Nat) :
    (R^2+R+92)*(2*R+65) ≤ 8192*(R+1)^3 := by
  have hsq : R^2 ≤ (R+1)^2 := Nat.pow_le_pow_left (by omega) 2
  have hlin : R ≤ (R+1)^2 :=
    (Nat.le_succ R).trans (Nat.le_self_pow (by decide) _)
  have hone : 1 ≤ (R+1)^2 := Nat.one_le_pow _ _ (by omega)
  have ha : R^2+R+92 ≤ 94*(R+1)^2 := by omega
  have hb : 2*R+65 ≤ 65*(R+1) := by omega
  calc
    _ ≤ (94*(R+1)^2)*(65*(R+1)) := Nat.mul_le_mul ha hb
    _ = 6110*(R+1)^3 := by ring
    _ ≤ 8192*(R+1)^3 := Nat.mul_le_mul_right _ (by decide)

theorem zPFromComponentsE_bdd (ell g4 w mb n k g : Ex) (R : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (be : Bdd R σ A ell) (b4 : Bdd R σ A g4) (bw : Bdd R σ A w)
    (bm : Bdd R σ A mb) (bn : Bdd R σ A n) (bk : Bdd R σ A k)
    (bg : Bdd R σ A g) :
    Bdd (8192*(R+1)^3) σ A (zPFromComponentsE ell g4 w mb n k g) := by
  let H := 2*R+65
  let V := 8192*(R+1)^3
  have hH : 65 ≤ H := by dsimp only [H]; omega
  have hsum : (R^2+R+92)*H ≤ V := zP_component_budget R
  have hbudget : R^2*H+H+H+40*H+(R+50)*H ≤ V := by
    calc
      _ = (R^2+R+92)*H := by ring
      _ ≤ V := hsum
  have hHV : H ≤ V :=
    (Nat.le_mul_of_pos_left H (by omega : 0 < R^2+R+92)).trans hsum
  have h2HV : 2*H ≤ V :=
    (Nat.mul_le_mul_right H (by omega : 2 ≤ R^2+R+92)).trans hsum
  have hRV : R ≤ V := by dsimp only [H] at hHV; omega
  have h1V : 1 ≤ V := by omega
  have e := eval_le_of_Bdd A ell σ be
  have e4 := eval_le_of_Bdd A g4 σ b4
  have ew := eval_le_of_Bdd A w σ bw
  have em := eval_le_of_Bdd A mb σ bm
  have en := eval_le_of_Bdd A n σ bn
  have ek := eval_le_of_Bdd A k σ bk
  have eg := eval_le_of_Bdd A g σ bg
  have lift : ∀ x, Bdd R σ A x → Bdd V σ A x :=
    fun x h => UCost.Bdd_mono hRV A x σ h
  have blog : ∀ x, Bdd V σ A x → eval σ A x+1 ≤ H →
      Bdd V σ A (.add (.lett 0 x log2E) (.lit 1)) ∧
        eval σ A (.add (.lett 0 x log2E) (.lit 1)) ≤ H := by
    intro x bx hx
    have hv := Nat.log_le_self 2 (eval σ A x)
    have ev : eval σ A (.add (.lett 0 x log2E) (.lit 1)) =
        Nat.log 2 (eval σ A x)+1 := by
      simp only [eval, eval_log2E, Function.update_self]
    refine ⟨B_add (log2E_lett_bdd σ A x bx (by omega)) (B_lit h1V) ?_, ?_⟩
    · rw [eval_log2E_lett]
      change Nat.log 2 (eval σ A x)+1 ≤ V
      omega
    · rw [ev]; omega
  let l1 := Ex.add (.lett 0 (.add w (.lit 1)) log2E) (.lit 1)
  let l2 := Ex.add (.lett 0 mb log2E) (.lit 1)
  let l3 := Ex.add (.lett 0 (.add (.add n ell) (.lit 64)) log2E) (.lit 1)
  let l4 := Ex.add (.lett 0 k log2E) (.lit 1)
  let l5 := Ex.add (.lett 0 (.add k (.lit 2)) log2E) (.lit 1)
  have hl1 : Bdd V σ A l1 ∧ eval σ A l1 ≤ H := by
    apply blog
    · exact B_add (lift w bw) (B_lit h1V) (by change eval σ A w+1 ≤ V; dsimp only [H] at hHV; omega)
    · change eval σ A w+1+1 ≤ H; dsimp only [H]; omega
  have hl2 : Bdd V σ A l2 ∧ eval σ A l2 ≤ H :=
    blog mb (lift mb bm) (by dsimp only [H]; omega)
  have hl3 : Bdd V σ A l3 ∧ eval σ A l3 ≤ H := by
    apply blog
    · apply B_add
      · exact B_add (lift n bn) (lift ell be) (by dsimp only [H] at hHV; omega)
      · exact B_lit (by omega)
      · change eval σ A n+eval σ A ell+64 ≤ V
        dsimp only [H] at hHV; omega
    · change eval σ A n+eval σ A ell+64+1 ≤ H
      dsimp only [H]; omega
  have hl4 : Bdd V σ A l4 ∧ eval σ A l4 ≤ H :=
    blog k (lift k bk) (by dsimp only [H]; omega)
  have hl5 : Bdd V σ A l5 ∧ eval σ A l5 ≤ H := by
    apply blog
    · exact B_add (lift k bk) (B_lit (by omega)) (by change eval σ A k+2 ≤ V; dsimp only [H] at hHV; omega)
    · change eval σ A k+2+1 ≤ H; dsimp only [H]; omega
  have he4 : eval σ A ell*eval σ A g4 ≤ R^2 := by
    simpa only [pow_two] using Nat.mul_le_mul e e4
  have hR2 : R^2 ≤ R^2*H := Nat.le_mul_of_pos_right _ (by omega)
  have ht1 : eval σ A (.mul (.mul ell g4) l1) ≤ R^2*H := by
    exact Nat.mul_le_mul he4 hl1.2
  have bt1 : Bdd V σ A (.mul (.mul ell g4) l1) :=
    B_mul (B_mul (lift ell be) (lift g4 b4) (he4.trans (by omega))) hl1.1 (by
      change eval σ A (.mul (.mul ell g4) l1) ≤ V; omega)
  have ht4 : eval σ A (.mul (.lit 40) l4) ≤ 40*H :=
    Nat.mul_le_mul_left 40 hl4.2
  have bt4 : Bdd V σ A (.mul (.lit 40) l4) :=
    B_mul (B_lit (by omega)) hl4.1 (by
      change eval σ A (.mul (.lit 40) l4) ≤ V; omega)
  have hg50 : eval σ A g+50 ≤ R+50 := by omega
  have hR50 : R+50 ≤ (R+50)*H := Nat.le_mul_of_pos_right _ (by omega)
  have ht5 : eval σ A (.mul (.add g (.lit 50)) l5) ≤ (R+50)*H :=
    Nat.mul_le_mul hg50 hl5.2
  have bt5 : Bdd V σ A (.mul (.add g (.lit 50)) l5) :=
    B_mul (B_add (lift g bg) (B_lit (by omega)) (by
      change eval σ A g+50 ≤ V; omega)) hl5.1 (by
      change eval σ A (.mul (.add g (.lit 50)) l5) ≤ V; omega)
  have h2 := hl2.2
  have h3 := hl3.2
  have b12 := B_add bt1 hl2.1 (show
    eval σ A (.mul (.mul ell g4) l1)+eval σ A l2 ≤ V by omega)
  have b123 := B_add b12 hl3.1 (by
    change eval σ A (.mul (.mul ell g4) l1)+eval σ A l2+eval σ A l3 ≤ V
    omega)
  have b1234 := B_add b123 bt4 (by
    change eval σ A (.mul (.mul ell g4) l1)+eval σ A l2+eval σ A l3+
      eval σ A (.mul (.lit 40) l4) ≤ V
    omega)
  exact B_add b1234 bt5 (by
    change eval σ A (.mul (.mul ell g4) l1)+eval σ A l2+eval σ A l3+
      eval σ A (.mul (.lit 40) l4)+eval σ A (.mul (.add g (.lit 50)) l5) ≤ V
    omega)
end Factoring.Aux.Ex
