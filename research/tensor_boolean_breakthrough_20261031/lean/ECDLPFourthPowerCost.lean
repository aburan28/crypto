import FactoringAux.EngineBddBase

namespace Factoring.Aux.Ex
open SB
def fourthPowerE (g : Ex) : Ex := .mul (.mul g g) (.mul g g)

theorem eval_fourthPowerE (g : Ex) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (fourthPowerE g) = (eval σ A g)^4 := by
  simp only [fourthPowerE, eval]
  ring

theorem fourthPowerE_bdd (g : Ex) (R : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hg : Bdd R σ A g) (h4 : (eval σ A g)^4 ≤ R) :
    Bdd R σ A (fourthPowerE g) := by
  have h2 : (eval σ A g)^2 ≤ R := calc
    _ ≤ ((eval σ A g)^2)^2 := Nat.le_self_pow (by decide) _
    _ = (eval σ A g)^4 := by ring
    _ ≤ R := h4
  have hs : Bdd R σ A (.mul g g) :=
    B_mul hg hg (by simpa only [pow_two] using h2)
  exact B_mul hs hs (by
    change eval σ A g * eval σ A g * (eval σ A g * eval σ A g) ≤ R
    calc
      _ = (eval σ A g)^4 := by ring
      _ ≤ R := h4)
end Factoring.Aux.Ex
