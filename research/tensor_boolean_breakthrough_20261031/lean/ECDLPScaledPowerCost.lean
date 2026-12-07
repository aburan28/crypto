import FactoringAux.EngineMulBdd
import FactoringAux.EngineBddBase

namespace Factoring.Aux.Ex
open SB
/-- Bound all intermediates of an existing scaled power expression by its output bound. -/
theorem scaled_pow2_bdd (a c i t R : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hc : 1 ≤ c) (hca : c ≤ a) (hR : 2 ≤ R)
    (hv : a*(2^σ i)^c ≤ R) :
    Bdd R σ A (.mul (.lit a) (pow2 t (.mul (.lit c) (.var i)))) := by
  have ha : a ≤ R := (Nat.le_mul_of_pos_right _ (by positivity)).trans hv
  have hp : (2^σ i)^c ≤ R :=
    (Nat.le_mul_of_pos_left _ (by omega)).trans hv
  have hi : σ i ≤ (2^σ i)^c :=
    (Nat.lt_two_pow_self.le).trans (Nat.le_self_pow (by omega) _)
  have hci : c*σ i ≤ R := (Nat.mul_le_mul hca hi).trans hv
  apply B_mul (B_lit ha)
  · apply B_pow2
    · exact B_mul (B_lit (by omega)) (B_var (hi.trans hp)) (by
        simpa only [eval] using hci)
    · exact hR
    · simpa only [eval, ← pow_mul, Nat.mul_comm] using hp
  · simpa only [eval, eval_pow2, ← pow_mul, Nat.mul_comm] using hv
end Factoring.Aux.Ex
