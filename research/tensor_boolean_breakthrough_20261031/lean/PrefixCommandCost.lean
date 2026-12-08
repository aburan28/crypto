import ECDLPCommandResources
import PrefixDriverCost

/-! Executable construction of the existing decomposition command family.
The inherited source bound counts execution after construction, not the
constructor, outer schedule search or bit simulation. -/
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Construct the actual driver for the supplied base arity. -/
def decompositionDriverCode (r : Nat) : Cmd :=
  drvZ (r + 1) (wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
    (ECDLP.L84.engCmd r (Ereal2Code r) (gEreal2Code r) (btReal2Code r))))

theorem decompositionDriverCode_eq (r : Nat) :
    decompositionDriverCode r =
      drvZ (r + 1) (wrapCmd (lenCmd (r + 1)) (oraC1 (r + 1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))) := by
  simp only [decompositionDriverCode, Ereal2Code_eq, gEreal2Code_eq, btReal2Code_eq]

/-- The executable constructor produces the already verified command exactly.
Its source execution inherits the scheduled correctness and cost theorem. -/
theorem prefix_driver_code_canonical :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst),
      N ≤ Nat.size x.1 → Gx x → pre x = [] →
      x.2.1 < x.1 → x.2.2.1 < x.1 → x.2.2.2.1 < x.1 → x.2.2.2.2.1 < x.1 →
        let r := PrefixGrowingSchedule (Nat.size x.1)
        outOf ((srcOut (decompositionDriverCode r) (encB x)).ar 2) =
          encOut (lexLeast (r + 1) x) ∧
        srcCost (decompositionDriverCode r) (encB x) ≤ C * 2 ^ (Nat.size x.1 / k) := by
  intro k hk
  obtain ⟨N, C, hC⟩ := prefix_driver_canonical k hk
  refine ⟨N, C, fun x hn hG hpre ha hb hx hy => ?_⟩
  simpa only [decompositionDriverCode_eq] using hC x hn hG hpre ha hb hx hy

end TensorBoundaryBounds
