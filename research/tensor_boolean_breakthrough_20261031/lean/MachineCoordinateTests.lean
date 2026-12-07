import MachineModularSubtractionValue
import MachineTangentNumerator

/-! Actual point-addition circuit contracts. Generic upstream candidates.
Execution costs concern the existing list evaluator, not a bit-runtime refinement. -/

namespace TensorBoundaryBounds.BooleanNetlist

theorem compileZero_field_iff {N : ℕ} (f t : ℕ) (inputs : List ℕ)
    (wires : List Bool)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hr : PrimeModularGates.decode (readOutputs wires inputs) < N) :
    (eval (compileZero f t inputs).gates wires).getD 0 false = true ↔
      (PrimeModularGates.decode (readOutputs wires inputs) : ZMod N) = 0 := by
  rw [compileZero_scalar f t inputs wires hf ht, PrimeModularGates.zeroBits_correct]
  simpa only [ZMod.val_natCast_of_lt hr] using
    (ZMod.val_eq_zero (PrimeModularGates.decode (readOutputs wires inputs) : ZMod N))


def compileCoordinateEquality (f t : ℕ) (xs ys mi : List ℕ) : CompiledWord :=
  let d := compileModSub f t xs ys mi
  let z := compileZero (f+d.gates.length) (t+d.gates.length) d.outputs
  ⟨d.gates ++ z.gates, z.outputs⟩

theorem compileCoordinateEquality_iff {width N : ℕ} [NeZero N]
    (f t : ℕ) (xs ys mi : List ℕ) (wires : List Bool)
    (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) :
    (eval (compileCoordinateEquality f t xs ys mi).gates wires).getD 0 false = true ↔
      PrimeModularGates.wordValueMod N x = PrimeModularGates.wordValueMod N y := by
  let d := compileModSub f t xs ys mi
  have hd := compileModSub_matches_modSubWord f t N xs ys mi wires x y hf ht hx hy hm
  rw [runCompiled_value] at hd
  have hr : PrimeModularGates.decode (readOutputs (eval d.gates wires) d.outputs) < N := by
    rw [hd]
    exact PrimeModularGates.modSubWord_reduced x y (NeZero.pos N) hc hxr hyr
  have hz := compileZero_field_iff (N := N) (f+d.gates.length) (t+d.gates.length)
    d.outputs (eval d.gates wires)
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hr
  rw [hd] at hz
  change _ ↔ PrimeModularGates.wordValueMod N (PrimeModularGates.modSubWord N x y).value = 0 at hz
  rw [PrimeModularGates.modSubWord_value x y hc hxr hyr, sub_eq_zero] at hz
  simpa only [compileCoordinateEquality, d, eval_append] using hz

theorem compileCoordinateEquality_lengths (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileCoordinateEquality f t xs ys mi).gates.length = 25*xs.length+2 ∧
      (compileCoordinateEquality f t xs ys mi).outputs = [0] := by
  have hd := compileModSub_length f t xs ys mi hy hm
  have ho := compileModSub_outputs_length f t xs ys mi hy hm
  constructor
  · simp only [compileCoordinateEquality, List.length_append, compileZero_length, hd, ho]
    omega
  · rfl

theorem compileCoordinateEquality_steps_le (f t : ℕ) (xs ys mi : List ℕ)
    (wires : List Bool) (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    let g := 25*xs.length+2
    (runCompiled (compileCoordinateEquality f t xs ys mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileCoordinateEquality f t xs ys mi) wires
  have hl := compileCoordinateEquality_lengths f t xs ys mi hy hm
  simpa only [hl.1, hl.2, List.length_cons, List.length_nil, Nat.zero_add, Nat.one_mul] using h


theorem compileCoordinateEquality_valid (f t n : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length)
    (hf : f < n) (ht : t < n)
    (hx : ∀ i ∈ xs, i < n) (hyb : ∀ i ∈ ys, i < n) (hmb : ∀ i ∈ mi, i < n) :
    WellFormed n (compileCoordinateEquality f t xs ys mi).gates ∧
      ∀ i ∈ (compileCoordinateEquality f t xs ys mi).outputs,
        i < n+(compileCoordinateEquality f t xs ys mi).gates.length := by
  generalize hdEq : compileModSub f t xs ys mi = d
  have hd := compileModSub_valid f t n xs ys mi hy hm hf ht hx hyb hmb
  rw [hdEq] at hd
  have hz := compileZero_valid (f+d.gates.length) (t+d.gates.length)
    (n+d.gates.length) d.outputs (by omega) (by omega) hd.2
  constructor
  · simpa only [compileCoordinateEquality, hdEq] using
      (wellFormed_append d.gates (compileZero (f+d.gates.length) (t+d.gates.length) d.outputs).gates n).mpr ⟨hd.1,hz.1⟩
  · intro i hi
    have h := hz.2 i hi
    simpa only [compileCoordinateEquality, hdEq, List.length_append, Nat.add_assoc] using h

def compileCoordinateSumZero (f t : ℕ) (xs ys mi : List ℕ) : CompiledWord :=
  let d := compileModAdd f t (xs.zip ys) mi
  let z := compileZero (f+d.gates.length) (t+d.gates.length) d.outputs
  ⟨d.gates ++ z.gates, z.outputs⟩

theorem compileCoordinateSumZero_iff {width N : ℕ} [NeZero N]
    (f t : ℕ) (xs ys mi : List ℕ) (wires : List Bool)
    (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) :
    (eval (compileCoordinateSumZero f t xs ys mi).gates wires).getD 0 false = true ↔
      PrimeModularGates.wordValueMod N x + PrimeModularGates.wordValueMod N y = 0 := by
  let d := compileModAdd f t (xs.zip ys) mi
  have hd := compileModAdd_zip_value f t N xs ys mi wires x y hf ht hx hy hm
  rw [runCompiled_value] at hd
  have hr : PrimeModularGates.decode (readOutputs (eval d.gates wires) d.outputs) < N := by
    rw [hd]
    exact PrimeModularGates.modAddWord_nat_lt x y (NeZero.pos N) hc hxr hyr
  have hz := compileZero_field_iff (N := N) (f+d.gates.length) (t+d.gates.length)
    d.outputs (eval d.gates wires)
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hr
  rw [hd] at hz
  change _ ↔ PrimeModularGates.wordValueMod N (PrimeModularGates.modAddWord N x y).value = 0 at hz
  rw [PrimeModularGates.modAddWord_field x y hc hxr hyr] at hz
  simpa only [compileCoordinateSumZero, d, eval_append] using hz

theorem compileCoordinateSumZero_lengths (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileCoordinateSumZero f t xs ys mi).gates.length = 15*xs.length+1 ∧
      (compileCoordinateSumZero f t xs ys mi).outputs = [0] := by
  have hp : (xs.zip ys).length = xs.length := by simp [hy]
  have hd := compileModAdd_length f t (xs.zip ys) mi (by omega)
  have ho := compileModAdd_outputs_length f t (xs.zip ys) mi (by omega)
  constructor
  · simp only [compileCoordinateSumZero, List.length_append, compileZero_length, hd, ho, hp]
    omega
  · rfl

theorem compileCoordinateSumZero_steps_le (f t : ℕ) (xs ys mi : List ℕ)
    (wires : List Bool) (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    let g := 15*xs.length+1
    (runCompiled (compileCoordinateSumZero f t xs ys mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileCoordinateSumZero f t xs ys mi) wires
  have hl := compileCoordinateSumZero_lengths f t xs ys mi hy hm
  simpa only [hl.1, hl.2, List.length_cons, List.length_nil, Nat.zero_add, Nat.one_mul] using h


theorem compileCoordinateSumZero_valid (f t n : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length)
    (hf : f < n) (ht : t < n)
    (hx : ∀ i ∈ xs, i < n) (hyb : ∀ i ∈ ys, i < n) (hmb : ∀ i ∈ mi, i < n) :
    WellFormed n (compileCoordinateSumZero f t xs ys mi).gates ∧
      ∀ i ∈ (compileCoordinateSumZero f t xs ys mi).outputs,
        i < n+(compileCoordinateSumZero f t xs ys mi).gates.length := by
  generalize hdEq : compileModAdd f t (xs.zip ys) mi = d
  have hd := compileModAdd_valid f t n (xs.zip ys) mi (by simp [hy,hm]) hf ht
    (zip_reference_bounds xs ys n hy.symm hx hyb) hmb
  rw [hdEq] at hd
  have hz := compileZero_valid (f+d.gates.length) (t+d.gates.length)
    (n+d.gates.length) d.outputs (by omega) (by omega) hd.2
  constructor
  · simpa only [compileCoordinateSumZero, hdEq] using
      (wellFormed_append d.gates (compileZero (f+d.gates.length) (t+d.gates.length) d.outputs).gates n).mpr ⟨hd.1,hz.1⟩
  · intro i hi
    have h := hz.2 i hi
    simpa only [compileCoordinateSumZero, hdEq, List.length_append, Nat.add_assoc] using h

end TensorBoundaryBounds.BooleanNetlist
