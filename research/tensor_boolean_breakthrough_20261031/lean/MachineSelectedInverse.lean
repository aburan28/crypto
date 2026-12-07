import MachineBooleanNetlist

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist

def compileSelectedInverse (f t select N : ℕ) (xs ones mi : List ℕ) : CompiledWord :=
  let factor := powerFactor select xs ones
  let inverse := compileInverse (f+factor.gates.length) (t+factor.gates.length) N
    factor.outputs (shiftRefs ones factor.gates.length) (shiftRefs mi factor.gates.length)
  ⟨factor.gates ++ inverse.gates, inverse.outputs⟩

theorem compileSelectedInverse_lengths (f t select N : ℕ) (xs ones mi : List ℕ)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    (compileSelectedInverse f t select N xs ones mi).gates.length =
      3*xs.length+(58*xs.length*xs.length+3*xs.length)*Nat.size (N-2) ∧
    (compileSelectedInverse f t select N xs ones mi).outputs.length = xs.length := by
  have hf := powerFactor_lengths select xs ones ho
  have hi := compileInverse_lengths (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length) N (powerFactor select xs ones).outputs
    (shiftRefs ones (powerFactor select xs ones).gates.length)
    (shiftRefs mi (powerFactor select xs ones).gates.length)
    (by simp [hf.2,ho]) (by simp [hf.2,hm])
  simp only [compileSelectedInverse, List.length_append]
  rw [hi.1, hi.2, hf.1, hf.2]
  exact ⟨rfl,rfl⟩

theorem compileSelectedInverse_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t select : ℕ) (xs ones mi : List ℕ) (wires : List Bool)
    (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : PrimeModularGates.wordNat x < N)
    (hNonzero : wires.getD select false = true → PrimeModularGates.wordValueMod N x ≠ 0) :
    (PrimeModularGates.decode (runCompiled (compileSelectedInverse f t select N xs ones mi) wires).value : ZMod N) =
      if wires.getD select false then (PrimeModularGates.wordValueMod N x)⁻¹ else 1 := by
  have hN : 1 < N := (Fact.out : N.Prime).one_lt
  have hxl : xs.length = width := by
    simpa only [readOutputs,List.length_map,x.property] using congrArg List.length hx
  have hol : ones.length = xs.length := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property,hxl] using congrArg List.length ho
  let y : PrimeModularGates.Word width := if wires.getD select false then x else PrimeModularGates.ofNatWord width 1
  have hfactor : readOutputs (eval (powerFactor select xs ones).gates wires)
      (powerFactor select xs ones).outputs = y.val := by
    rw [powerFactor, compileWordMux_zip_value _ _ _ _ hol.symm, hx, ho]
    simp only [y]; split <;> rfl
  have hyr : PrimeModularGates.wordNat y < N := by
    dsimp only [y]; split
    · exact hReduced
    · simpa only [PrimeModularGates.oneWord_nat hN hCapacity] using hN
  have hyn : PrimeModularGates.wordValueMod N y ≠ 0 := by
    dsimp only [y]; split
    · exact hNonzero (by assumption)
    · simp [PrimeModularGates.wordValueMod, PrimeModularGates.oneWord_nat hN hCapacity]
  have hv := compileInverse_value (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length)
    (powerFactor select xs ones).outputs
    (shiftRefs ones (powerFactor select xs ones).gates.length)
    (shiftRefs mi (powerFactor select xs ones).gates.length)
    (eval (powerFactor select xs ones).gates wires) y
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    hfactor (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm)
    hCapacity hyr hyn
  rw [runCompiled_value] at hv ⊢
  simp only [compileSelectedInverse,eval_append]
  rw [hv]
  dsimp only [y]; split
  · rfl
  · simp [PrimeModularGates.wordValueMod,PrimeModularGates.oneWord_nat hN hCapacity]

theorem compileSelectedInverse_steps_le (f t select N : ℕ) (xs ones mi : List ℕ)
    (wires : List Bool) (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    let g := 3*xs.length+(58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)
    (runCompiled (compileSelectedInverse f t select N xs ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+xs.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileSelectedInverse f t select N xs ones mi) wires
  rw [(compileSelectedInverse_lengths f t select N xs ones mi ho hm).1,
    (compileSelectedInverse_lengths f t select N xs ones mi ho hm).2] at h
  exact h

theorem compileSelectedInverse_valid (f t select N n : ℕ) (xs ones mi : List ℕ)
    (hol : ones.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hs : select < n)
    (hx : ∀ i ∈ xs, i < n) (ho : ∀ i ∈ ones, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileSelectedInverse f t select N xs ones mi).gates ∧
      ∀ i ∈ (compileSelectedInverse f t select N xs ones mi).outputs,
        i < n+(compileSelectedInverse f t select N xs ones mi).gates.length := by
  have hfactor := compileWordMux_wellFormed select n (xs.zip ones) hs
    (zip_reference_bounds xs ones n hol.symm hx ho)
  have hout := compileWordMux_outputs_in_range select n (xs.zip ones)
  have hi := compileInverse_valid (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length) N (n+(powerFactor select xs ones).gates.length)
    (powerFactor select xs ones).outputs
    (shiftRefs ones (powerFactor select xs ones).gates.length)
    (shiftRefs mi (powerFactor select xs ones).gates.length)
    (by simp [(powerFactor_lengths select xs ones hol).2,hol])
    (by simp [(powerFactor_lengths select xs ones hol).2,hml])
    (by omega) (by omega) hout (shiftRefs_valid ones n _ ho) (shiftRefs_valid mi n _ hm)
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hfactor,hi.1⟩
  · intro i h
    simpa only [compileSelectedInverse,List.length_append,Nat.add_assoc] using hi.2 i h

end TensorBoundaryBounds.BooleanNetlist
