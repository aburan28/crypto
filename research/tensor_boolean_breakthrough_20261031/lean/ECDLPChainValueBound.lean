import ECDLPChainArithmeticCost
namespace Factoring.Aux
 theorem chainMax_value_polynomial (K0 W G mb d L : Nat) (hK : 48 ≤ K0)
    (hG : Kb K0 d ≤ G)
    (hW : Kb K0 d^2*L+2*d*(G*G*(G*G)) ≤ W) :
    chainMax mb K0 d L ≤
      14*W+7+(G^4+9)*(W+mb+2*G+65)+W+2*(mb+K0+65) := by
  have hg4 : G*G*(G*G) = G^4 := by ring
  apply chainMax_le K0 _ mb W W G hK
  · intro j N hN _
    have hn : 14*(N+2*(G*G*(G*G)))/Kb K0 j ≤ 14*W :=
      (Nat.div_le_self _ _).trans (Nat.mul_le_mul_left 14 hN)
    have hl : Nat.log 2 (W+mb+G+G+64)+1 ≤ W+mb+2*G+65 := by
      have := Nat.log_le_self 2 (W+mb+G+G+64)
      omega
    rw [hg4] at hn ⊢
    have hm := Nat.mul_le_mul_left (G^4+9) hl
    omega
  · have hl := Nat.log_le_self 2 (mb+K0+64)
    omega
  · exact hG
  · exact hW
  · calc
      _ ≤ 24^d*(Kb K0 d^2*L)+24^d*(2*d*(G*G*(G*G))) := by
        exact Nat.add_le_add_right
          (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left (by decide : 23 ≤ 24) d)) _
      _ = 24^d*(Kb K0 d^2*L+2*d*(G*G*(G*G))) := by ring
      _ ≤ 24^d*W := Nat.mul_le_mul_left _ hW
end Factoring.Aux
