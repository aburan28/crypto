import ECDLPPointwiseDriver
import MachineOracleBridge

/-! Encoded-answer length inherited from string membership; append and initialization overhead fit within twice the existing driver bound. -/

namespace ECDLP.L61
open ECDLP
open TensorBoundaryBounds
theorem encOut_lexLeast_length_le (m : ℕ) (x : Inst) :
    (encOut (lexLeast m x)).length ≤ m*((encB x).length+1)+1 := by
  have hn : nlen m x ≤ m*((encB x).length+1) := by
    obtain ⟨p, a, b, xx, yy, π⟩ := x
    exact (nlen_le m p a b xx yy π).trans
      (Nat.mul_le_mul_left m (Nat.add_le_add_right (len_encB_ge p a b xx yy π) 1))
  cases he : lexLeast m x with
  | none => simp [encOut]
  | some s =>
    have hs := strings_len' m x (lexLeast_some_mem_strings m x s he)
    simp only [encOut, List.length_cons]
    omega

theorem driver_append_bound_le_twice (m L T ell : ℕ)
    (hell : ell ≤ m*(L+1)+1) :
    drvBound m L T + 14*(ell+1)+40 ≤ 2*drvBound m L T := by
  have hsmall : 14*(ell+1)+40 ≤ drvBound m L T := by
    unfold drvBound
    nlinarith [Nat.zero_le ((m*(L+1)+2)*T), Nat.zero_le ((m+2)*(40*L+40))]
  omega
end ECDLP.L61
