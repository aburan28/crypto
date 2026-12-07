import MachineMatrixInverseCost
import MachinePrimeHowellFermatInverse

/-! Constructed matrix inverse using existing counted Fermat powering.
Counts modular operations and the inherited matrix unit-work ledger;
index/control/allocation and scalar bit pricing remain excluded.
Generic composition laws are upstream candidates in the indicated owners. -/

namespace BirdDet
open TensorBoundaryBounds.PrimeHowellFermatInverse
variable {N n : Nat} [NeZero N] [Fact N.Prime]

def countedFermatMaterializedInverse (A : Vector (ZMod N) (n*n)) :
    Option (Vector (ZMod N) (n*n)) × Nat :=
  let d := countedMaterializedDet A
  if d.1 = 0 then (none,d.2+1) else
    let inv := countedFermatInv d.1
    let adj := countedMaterializedAdjugate A
    (some (Vector.ofFn fun k =>
      (inv.value • Matrix.ofArray adj.1.toArray adj.1.size_toArray) k.divNat k.modNat),
      d.2+adj.2+inv.ops+3*(n*n)+1)

theorem countedFermatMaterializedInverse_value (A : Vector (ZMod N) (n*n)) :
    (countedFermatMaterializedInverse A).1 = materializedInverse A := by
  have hview := congrArg
    (fun v : Vector (ZMod N) (n*n) => Matrix.ofArray v.toArray v.size_toArray)
    (countedMaterializedAdjugate_value A)
  dsimp only [countedFermatMaterializedInverse, materializedInverse]
  rw [countedMaterializedDet_value]
  split_ifs with hd
  · rfl
  · dsimp only
    rw [hview, countedFermatInv_value hd]

theorem countedFermatMaterializedInverse_cost (A : Vector (ZMod N) (n*n)) :
    (countedFermatMaterializedInverse A).2 ≤
      (n^3*(6*n+8)+n+3)+n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4)+3*(n*n)+2+
        2*Nat.size (N-2) := by
  have hd := countedMaterializedDet_cost A
  have ha := countedMaterializedAdjugate_cost A
  have hi := countedFermatInv_ops_le (countedMaterializedDet A).1
  dsimp only [countedFermatMaterializedInverse]
  split_ifs <;> dsimp only <;> omega
end BirdDet

namespace TensorBoundaryBounds.MatrixCertificate
variable {N n : Nat} [NeZero N] [Fact N.Prime]

theorem countedFermatMaterializedInverse_certificate (A I : Vector (ZMod N) (n*n))
    (h : (BirdDet.countedFermatMaterializedInverse A).1 = some I) :
    inverseCheck (Matrix.ofArray A.toArray A.size_toArray)
      (Matrix.ofArray I.toArray I.size_toArray) = true ∧
    (BirdDet.countedFermatMaterializedInverse A).2 ≤
      (n^3*(6*n+8)+n+3)+n*n*(n^3*(6*n+8)+n+3+2*(n*n)+4)+3*(n*n)+2+
        2*Nat.size (N-2) := by
  refine ⟨?_, BirdDet.countedFermatMaterializedInverse_cost A⟩
  change decide (Matrix.ofArray A.toArray A.size_toArray *
    Matrix.ofArray I.toArray I.size_toArray = 1) = true
  exact decide_eq_true_eq.mpr (BirdDet.materializedInverse_sound A I
    ((BirdDet.countedFermatMaterializedInverse_value A).symm.trans h))
end TensorBoundaryBounds.MatrixCertificate
