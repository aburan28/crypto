import MachineWitnessParserCost
namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
/-- Specialize the existing source cost to the canonical-label block width. -/
theorem guardedLabelArray_factorBase_cost (B input output : ℕ) (hne : input ≠ output)
    (st : St) (hk : st.sc 0 = Nat.size B+1) :
    let k := Nat.size B+1
    let n := st.sc 3
    (Cmd.run (guardedLabelArray input output) st).2 ≤
      40*n*k*B+2*n*k^2+83*n*k+4*n^2*k+137*n+12*k+65 := by
  let k := Nat.size B+1
  let n := st.sc 3
  have hp : 2^k ≤ 4*B+2 := by
    have h := ECDLP.L102.pow_size_le B
    dsimp [k]
    rw [pow_succ]
    omega
  have h := guardedLabelArray_cost input output hne st
  change (Cmd.run (guardedLabelArray input output) st).2 ≤
    40*n*k*B+2*n*k^2+83*n*k+4*n^2*k+137*n+12*k+65
  calc
    _ ≤ n*(105+k*(10*2^k+2*k+59+4*n)+1)+65+31*n+2*k*(2*n+6) := by
      simpa only [hk] using h
    _ ≤ n*(105+k*(10*(4*B+2)+2*k+59+4*n)+1)+65+31*n+2*k*(2*n+6) := by
      gcongr
    _ = _ := by ring
end Factoring.Aux.Ex
