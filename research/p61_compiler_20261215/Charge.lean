import FactoringAux.Copied.MachineLemmas

namespace CostBridge
open Factoring.Aux.Copied

/-- Only charge increments outside loops. For the second program, use the
memory actually returned by the first, even when its charge was zero. -/
def fee : Program → Memory → ℕ
  | .incr d, σ => 2 * σ d + 4
  | .seq p q, σ => fee p σ + fee q (Program.run p σ).1
  | .ifLt a b t e, σ => if σ a < σ b then fee t σ else fee e σ
  | .ifZero a t e, σ => if σ a = 0 then fee t σ else fee e σ
  | _, _ => 0

theorem increments (d n : ℕ) (σ : Memory) :
    fee (Aux.seqs (List.replicate n (.incr d))) σ = n*(2*σ d+n+3) := by
  induction n generalizing σ with
  | zero => simp [Aux.seqs, fee]
  | succ n ih =>
    rw [List.replicate_succ, Aux.seqs, fee, fee, ih]
    have h : (Program.run (.incr d) σ).1 d = σ d + 1 := by simp [Program.run, Memory.set]
    rw [h]
    ring

theorem literal (d n : ℕ) (σ : Memory) : fee (Aux.setK d n) σ = n*(n+3) := by
  rw [Aux.setK, Aux.seqs, fee, increments]
  simp [fee, Program.run, Memory.set]

end CostBridge
#print axioms CostBridge.increments
#print axioms CostBridge.literal
