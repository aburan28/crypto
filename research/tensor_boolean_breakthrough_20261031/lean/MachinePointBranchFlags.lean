import MachineBooleanNetlist

/-! Actual point-addition circuit contracts. Generic upstream candidates.
Execution costs concern the existing list evaluator, not a bit-runtime refinement. -/

namespace TensorBoundaryBounds.BooleanNetlist

def compilePointBranchFlags (t a b sameX sumZero : ℕ) : CompiledWord :=
  ⟨[⟨.and, a, b⟩,
    ⟨.xor, sameX+1, t+1⟩,
    ⟨.and, 1, 0⟩,
    ⟨.and, 2, sameX+3⟩,
    ⟨.xor, sumZero+4, t+4⟩,
    ⟨.and, 1, 0⟩,
    ⟨.and, 2, sumZero+6⟩,
    ⟨.xor, 0, t+7⟩,
    ⟨.or, a+8, b+8⟩,
    ⟨.and, 0, 1⟩], [7,4,0]⟩

theorem compilePointBranchFlags_value (t a b sameX sumZero : ℕ) (wires : List Bool)
    (ht : wires.getD t false = true) :
    (runCompiled (compilePointBranchFlags t a b sameX sumZero) wires).value =
      [wires.getD a false && wires.getD b false && !(wires.getD sameX false),
       wires.getD a false && wires.getD b false && wires.getD sameX false && !(wires.getD sumZero false),
       (wires.getD a false || wires.getD b false) &&
         !(wires.getD a false && wires.getD b false && wires.getD sameX false && wires.getD sumZero false)] := by
  simp only [List.getD] at ht
  simp [runCompiled_value, compilePointBranchFlags, eval, evalGate, Op.apply,
    readOutputs, List.getD, ht]

theorem compilePointBranchFlags_lengths (t a b sameX sumZero : ℕ) :
    (compilePointBranchFlags t a b sameX sumZero).gates.length = 10 ∧
      (compilePointBranchFlags t a b sameX sumZero).outputs.length = 3 := by
  constructor <;> rfl

theorem compilePointBranchFlags_valid (t a b sameX sumZero n : ℕ)
    (ht : t < n) (ha : a < n) (hb : b < n) (hx : sameX < n) (hy : sumZero < n) :
    WellFormed n (compilePointBranchFlags t a b sameX sumZero).gates ∧
      ∀ i ∈ (compilePointBranchFlags t a b sameX sumZero).outputs,
        i < n+(compilePointBranchFlags t a b sameX sumZero).gates.length := by
  simp [compilePointBranchFlags, WellFormed]
  omega

theorem compilePointBranchFlags_steps_le (t a b sameX sumZero : ℕ) (wires : List Bool) :
    (runCompiled (compilePointBranchFlags t a b sameX sumZero) wires).steps ≤
      23*wires.length+291 := by
  have h := runCompiled_steps_le (compilePointBranchFlags t a b sameX sumZero) wires
  have hl := compilePointBranchFlags_lengths t a b sameX sumZero
  rw [hl.1,hl.2] at h
  omega

end TensorBoundaryBounds.BooleanNetlist
