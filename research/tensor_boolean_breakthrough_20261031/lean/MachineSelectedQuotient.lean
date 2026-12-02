import MachineSelectedInverse

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist

def compileSelectedQuotient (f t select N : ℕ) (xs ys ones mi : List ℕ) : CompiledWord :=
  let inverse := compileSelectedInverse f t select N ys ones mi
  let product := compileMul (f+inverse.gates.length) (t+inverse.gates.length)
    (shiftRefs xs inverse.gates.length) (shiftRefs mi inverse.gates.length) inverse.outputs
  ⟨inverse.gates ++ product.gates, product.outputs⟩

theorem compileSelectedQuotient_nat {width : ℕ} (f t select N : ℕ)
    (xs ys ones mi : List ℕ) (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hPositive : 0 < N) (hCapacity : 2*N ≤ 2^width)
    (hReduced : PrimeModularGates.wordNat x < N) :
    PrimeModularGates.decode (runCompiled (compileSelectedQuotient f t select N xs ys ones mi) wires).value =
      (PrimeModularGates.wordNat x * PrimeModularGates.decode
        (runCompiled (compileSelectedInverse f t select N ys ones mi) wires).value) % N := by
  let inv := compileSelectedInverse f t select N ys ones mi
  have hp := compileMul_nat (f+inv.gates.length) (t+inv.gates.length) N
    (shiftRefs xs inv.gates.length) (shiftRefs mi inv.gates.length) inv.outputs
    (eval inv.gates wires) x
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hx) (by rw [read_shiftRefs]; exact hm)
    hPositive hCapacity hReduced
  rw [runCompiled_value] at hp
  simp only [runCompiled_value,compileSelectedQuotient,eval_append]
  exact hp

theorem compileSelectedQuotient_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t select : ℕ) (xs ys ones mi : List ℕ) (wires : List Bool)
    (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width)
    (hxr : PrimeModularGates.wordNat x < N) (hyr : PrimeModularGates.wordNat y < N)
    (hyn : wires.getD select false = true → PrimeModularGates.wordValueMod N y ≠ 0) :
    (PrimeModularGates.decode (runCompiled (compileSelectedQuotient f t select N xs ys ones mi) wires).value : ZMod N) =
      PrimeModularGates.wordValueMod N x /
        (if wires.getD select false then PrimeModularGates.wordValueMod N y else 1) := by
  have hi := compileSelectedInverse_value f t select ys ones mi wires y hf ht hy ho hm hCapacity hyr hyn
  rw [compileSelectedQuotient_nat f t select N xs ys ones mi wires x hf ht hx hm
    (NeZero.pos N) hCapacity hxr, ZMod.natCast_mod, Nat.cast_mul, hi]
  simp only [div_eq_mul_inv, PrimeModularGates.wordValueMod]
  split <;> simp_all

theorem compileSelectedQuotient_reduced {width : ℕ} (f t select N : ℕ)
    (xs ys ones mi : List ℕ) (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hPositive : 0 < N) (hCapacity : 2*N ≤ 2^width)
    (hReduced : PrimeModularGates.wordNat x < N) :
    PrimeModularGates.decode (runCompiled (compileSelectedQuotient f t select N xs ys ones mi) wires).value < N := by
  rw [compileSelectedQuotient_nat f t select N xs ys ones mi wires x hf ht hx hm hPositive hCapacity hReduced]
  exact Nat.mod_lt _ hPositive

theorem compileSelectedQuotient_lengths (f t select N : ℕ) (xs ys ones mi : List ℕ)
    (hyl : ys.length = xs.length) (hol : ones.length = xs.length) (hml : mi.length = xs.length) :
    (compileSelectedQuotient f t select N xs ys ones mi).gates.length =
      3*xs.length+(58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+29*xs.length*xs.length ∧
    (compileSelectedQuotient f t select N xs ys ones mi).outputs.length = xs.length := by
  let inv := compileSelectedInverse f t select N ys ones mi
  have hi := compileSelectedInverse_lengths f t select N ys ones mi (by omega) (by omega)
  have hp := compileMul_lengths (f+inv.gates.length) (t+inv.gates.length)
    (shiftRefs xs inv.gates.length) (shiftRefs mi inv.gates.length) inv.outputs (by simp [hml])
  simp only [compileSelectedQuotient,List.length_append]
  change inv.gates.length+_ = _ ∧ _ = _
  rw [hp.1,hp.2]
  simp only [shiftRefs_length]
  rw [hi.1,hi.2,hyl]
  simp

theorem compileSelectedQuotient_valid (f t select N n : ℕ) (xs ys ones mi : List ℕ)
    (hyl : ys.length = xs.length) (hol : ones.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hs : select < n)
    (hx : ∀ i ∈ xs, i < n) (hy : ∀ i ∈ ys, i < n)
    (ho : ∀ i ∈ ones, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileSelectedQuotient f t select N xs ys ones mi).gates ∧
      ∀ i ∈ (compileSelectedQuotient f t select N xs ys ones mi).outputs,
        i < n+(compileSelectedQuotient f t select N xs ys ones mi).gates.length := by
  let inv := compileSelectedInverse f t select N ys ones mi
  have hi := compileSelectedInverse_valid f t select N n ys ones mi (by omega) (by omega)
    hf ht hs hy ho hm
  have hp := compileMul_valid (f+inv.gates.length) (t+inv.gates.length) (n+inv.gates.length)
    (shiftRefs xs inv.gates.length) (shiftRefs mi inv.gates.length) inv.outputs
    (by simp [hml]) (by omega) (by omega) (shiftRefs_valid xs n _ hx)
    (shiftRefs_valid mi n _ hm) hi.2
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hi.1,hp.1⟩
  · intro i h
    simpa only [compileSelectedQuotient,List.length_append,Nat.add_assoc] using hp.2 i h

theorem compileSelectedQuotient_steps_le (f t select N : ℕ) (xs ys ones mi : List ℕ)
    (wires : List Bool) (hyl : ys.length = xs.length)
    (hol : ones.length = xs.length) (hml : mi.length = xs.length) :
    let g := 3*xs.length+(58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+29*xs.length*xs.length
    (runCompiled (compileSelectedQuotient f t select N xs ys ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+xs.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileSelectedQuotient f t select N xs ys ones mi) wires
  rw [(compileSelectedQuotient_lengths f t select N xs ys ones mi hyl hol hml).1,
    (compileSelectedQuotient_lengths f t select N xs ys ones mi hyl hol hml).2] at h
  exact h

end TensorBoundaryBounds.BooleanNetlist
