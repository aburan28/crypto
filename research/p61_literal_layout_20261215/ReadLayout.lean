import Reads

namespace LiteralLayout
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib Factoring.Aux.Sim

/-- Each unrolled push contributes one flat instruction. -/
theorem pushes (k n : ℕ) : (pushN k n).size = n := by
  unfold pushN
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.replicate_succ, SProg.seqs, SProg.size, SProg.size, ih, Nat.add_comm]

/-- A load includes the complete unary representation of its base address. -/
theorem loadBase (d b i : ℕ) : b ≤ (simLoad d b i).size := by
  simp only [simLoad, SProg.seqs, SProg.size, pushes]
  omega

/-- The stride is the number of array slots in the layout.
The compiler for output array two reserves three beyond the source count. -/
theorem readSize (s : Cmd) (L : Lay) (k : ℕ) (space : s.narrs + 3 ≤ L.na) :
    weight s ≤ (sim (compile L s) k).size := by
  induction s generalizing k with
  | rd x a i o =>
    rw [Cmd.narrs] at space
    rw [weight, compile, sim, SProg.size, sim]
    refine le_trans ?_ (Nat.le_add_left _ _)
    refine le_trans ?_ (loadBase _ _ _)
    exact (Nat.mul_le_mul_right o (by omega : a + 4 ≤ L.na)).trans
      (Nat.le_add_left _ _)
  | seq p q hp hq =>
    rw [Cmd.narrs] at space
    rw [weight, compile, sim, SProg.size]
    exact Nat.add_le_add (hp _ (by omega)) (hq _ (by omega))
  | ifZero x t e ht he =>
    rw [Cmd.narrs] at space
    have left := ht k (by omega)
    have right := he (k + 2 * nl (compile L t)) (by omega)
    simp only [weight, compile, sim, SProg.seqs, SProg.size]
    omega
  | ifLt x y t e ht he =>
    rw [Cmd.narrs] at space
    have left := ht k (by omega)
    have right := he (k + 2 * nl (compile L t)) (by omega)
    simp only [weight, compile, sim, SProg.seqs, SProg.size]
    omega
  | _ => exact Nat.zero_le _

/-- The recoder, simulation and output wrapper retain the body. -/
theorem compiled (s : Cmd) : weight s ≤ SProg.size (CostBridge.whole (wrapFn s 2)) := by
  let L := layOf s 2
  have h := readSize s L (16 + 2 * nl (pro L)) (by unfold L layOf; simp)
  simp only [CostBridge.whole, fullP, SProg.seqs, SProg.size, wrapFn, sim]
  exact h.trans (by unfold L; omega)

end LiteralLayout

#print axioms LiteralLayout.pushes
#print axioms LiteralLayout.loadBase
#print axioms LiteralLayout.readSize
#print axioms LiteralLayout.compiled
