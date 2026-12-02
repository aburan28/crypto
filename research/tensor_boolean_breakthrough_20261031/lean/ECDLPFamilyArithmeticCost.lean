import ECDLPSetupChainCaller
import ECDLP.L65_Arith

namespace Factoring.Aux.Ex
open SB
/-- Source eOf arithmetic with an already computed top-width component. -/
def eFamFromWidthE (u w s k g l : Ex) : Ex :=
  .add (.add (.add s (.add (.div u g) w))
    (.mul (.add (.div u g) w) (.div (.mul (.lit 2) g) k))) (.mul l k)

theorem eval_eFamFromWidthE (u w s k g l : Ex) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (eFamFromWidthE u w s k g l) =
      eval σ A s+(eval σ A u/eval σ A g+eval σ A w)+
      (eval σ A u/eval σ A g+eval σ A w)*(2*eval σ A g/eval σ A k)+
      eval σ A l*eval σ A k := by
  simp only [eFamFromWidthE, eval]

/-- Intermediate-value bound over arbitrary source components, including zero divisors. -/
theorem eFamFromWidthE_bdd (u w s k g l : Ex) (R : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hu : Bdd R σ A u) (hw : Bdd R σ A w) (hs : Bdd R σ A s)
    (hk : Bdd R σ A k) (hg : Bdd R σ A g) (hl : Bdd R σ A l) :
    Bdd (8*(R+1)^2) σ A (eFamFromWidthE u w s k g l) := by
  let V := 8*(R+1)^2
  have hRV : R ≤ V := by dsimp only [V]; nlinarith
  have h2V : 2 ≤ V := by dsimp only [V]; nlinarith
  have h2RV : 2*R ≤ V := by dsimp only [V]; nlinarith
  have h3RV : 3*R ≤ V := by dsimp only [V]; nlinarith
  have h4RV : 4*R^2 ≤ V := by dsimp only [V]; nlinarith
  have h5RV : 3*R+5*R^2 ≤ V := by dsimp only [V]; nlinarith
  have eu := eval_le_of_Bdd A u σ hu
  have ew := eval_le_of_Bdd A w σ hw
  have es := eval_le_of_Bdd A s σ hs
  have ek := eval_le_of_Bdd A k σ hk
  have eg := eval_le_of_Bdd A g σ hg
  have el := eval_le_of_Bdd A l σ hl
  let P := eval σ A u/eval σ A g+eval σ A w
  let D := 2*eval σ A g/eval σ A k
  have hp : P ≤ 2*R := by
    have hd := (Nat.div_le_self (eval σ A u) (eval σ A g)).trans eu
    dsimp only [P]; omega
  have hd : D ≤ 2*R :=
    (Nat.div_le_self _ _).trans (Nat.mul_le_mul_left 2 eg)
  have hpd : P*D ≤ 4*R^2 := calc
    _ ≤ (2*R)*(2*R) := Nat.mul_le_mul hp hd
    _ = _ := by ring
  have hlk : eval σ A l*eval σ A k ≤ R^2 := by
    simpa only [pow_two] using Nat.mul_le_mul el ek
  have lift : ∀ e, Bdd R σ A e → Bdd V σ A e :=
    fun e h => UCost.Bdd_mono hRV A e σ h
  have bp : Bdd V σ A (.add (.div u g) w) :=
    B_add (B_div (lift u hu) (lift g hg)) (lift w hw) (by
      change P ≤ V; exact hp.trans h2RV)
  have bd : Bdd V σ A (.div (.mul (.lit 2) g) k) :=
    B_div (B_mul (B_lit h2V) (lift g hg) (by
      change 2*eval σ A g ≤ V; exact (Nat.mul_le_mul_left 2 eg).trans h2RV)) (lift k hk)
  have bpd : Bdd V σ A (.mul (.add (.div u g) w) (.div (.mul (.lit 2) g) k)) :=
    B_mul bp bd (by change P*D ≤ V; exact hpd.trans h4RV)
  have bsp : Bdd V σ A (.add s (.add (.div u g) w)) :=
    B_add (lift s hs) bp (by change eval σ A s+P ≤ V; omega)
  have bspD : Bdd V σ A
      (.add (.add s (.add (.div u g) w))
        (.mul (.add (.div u g) w) (.div (.mul (.lit 2) g) k))) :=
    B_add bsp bpd (by change eval σ A s+P+P*D ≤ V; omega)
  have blk : Bdd V σ A (.mul l k) :=
    B_mul (lift l hl) (lift k hk) (hlk.trans (by omega))
  exact B_add bspD blk (by
    change eval σ A s+P+P*D+eval σ A l*eval σ A k ≤ V
    omega)
end Factoring.Aux.Ex

namespace ECDLP.L65
open Factoring.Aux Ex
/-- Instantiate the generic expression at the original source top width. -/
theorem eval_eFamFromWidthE_eOf (u w s k g l : Ex)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hl : eval σ A l = ltopOf (eval σ A u) (eval σ A w) (eval σ A k) (eval σ A g)) :
    eval σ A (eFamFromWidthE u w s k g l) =
      eOf (eval σ A u) (eval σ A w) (eval σ A s) (eval σ A k) (eval σ A g) := by
  rw [eval_eFamFromWidthE, hl]
  rfl
end ECDLP.L65

namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L65

/-- Original family exponent arithmetic, reusing the already loaded top width. -/
def edgeEFamFromWidth (r : Nat) : Ex :=
  eFamFromWidthE (edgeU r) (edgeW r) (.mul (.lit Scn) (XpE 3))
    (.var 5) (.var 6) (.var 12)

theorem eval_edgeEFamFromWidth (r K g n : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h5 : σ 5 = K) (h6 : σ 6 = g) (h11 : σ 11 = sOf n)
    (h12 : σ 12 = LtopE r K g n) :
    eval σ A (edgeEFamFromWidth r) = (edgeFamily r).eFam K g n := by
  change eval σ A (eFamFromWidthE _ _ _ _ _ _) = _
  rw [eval_eFamFromWidthE]
  simp only [eval_edgeU, eval_edgeW, Ex.eval, eval_XpE, h5, h6, h11, h12]
  rfl

end ECDLP.L72
