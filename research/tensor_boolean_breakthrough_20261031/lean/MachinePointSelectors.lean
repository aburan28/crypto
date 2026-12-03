import MachineCoordinateTests
import MachinePointBranchFlags

/-! Actual point-addition circuit contracts. Generic upstream candidates.
Execution costs concern the existing list evaluator, not a bit-runtime refinement. -/

namespace TensorBoundaryBounds.BooleanNetlist

def compilePointSelectors (f t a b : ℕ) (xa xb ya yb mi : List ℕ) : CompiledWord :=
  let e := compileCoordinateEquality f t xa xb mi
  let z := compileCoordinateSumZero (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
  let flags := compilePointBranchFlags (t+e.gates.length+z.gates.length)
    (a+e.gates.length+z.gates.length) (b+e.gates.length+z.gates.length) z.gates.length 0
  ⟨e.gates ++ z.gates ++ flags.gates, flags.outputs⟩

theorem compilePointSelectors_value {width N : ℕ} [NeZero N]
    (f t a b : ℕ) (xa xb ya yb mi : List ℕ) (wires : List Bool)
    (XA XB YA YB : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hxa : readOutputs wires xa = XA.val) (hxb : readOutputs wires xb = XB.val)
    (hya : readOutputs wires ya = YA.val) (hyb : readOutputs wires yb = YB.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hxar : PrimeModularGates.wordNat XA < N) (hxbr : PrimeModularGates.wordNat XB < N)
    (hyar : PrimeModularGates.wordNat YA < N) (hybr : PrimeModularGates.wordNat YB < N) :
    let ex := decide (PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB)
    let sy := decide (PrimeModularGates.wordValueMod N YA + PrimeModularGates.wordValueMod N YB = 0)
    (runCompiled (compilePointSelectors f t a b xa xb ya yb mi) wires).value =
      [wires.getD a false && wires.getD b false && !ex,
       wires.getD a false && wires.getD b false && ex && !sy,
       (wires.getD a false || wires.getD b false) && !(wires.getD a false && wires.getD b false && ex && sy)] := by
  let e := compileCoordinateEquality f t xa xb mi
  let z := compileCoordinateSumZero (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
  have he := compileCoordinateEquality_iff f t xa xb mi wires XA XB hf ht hxa hxb hm hc hxar hxbr
  have heValue : (eval e.gates wires).getD 0 false =
      decide (PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB) := by
    apply Bool.eq_iff_iff.mpr
    simpa only [decide_eq_true_eq] using he
  have hz := compileCoordinateSumZero_iff (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
    (eval e.gates wires) YA YB
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hya) (by rw [read_shiftRefs]; exact hyb)
    (by rw [read_shiftRefs]; exact hm) hc hyar hybr
  have hzValue : (eval z.gates (eval e.gates wires)).getD 0 false =
      decide (PrimeModularGates.wordValueMod N YA + PrimeModularGates.wordValueMod N YB = 0) := by
    apply Bool.eq_iff_iff.mpr
    simpa only [decide_eq_true_eq] using hz
  have hflags := compilePointBranchFlags_value (t+e.gates.length+z.gates.length)
    (a+e.gates.length+z.gates.length) (b+e.gates.length+z.gates.length) z.gates.length 0
    (eval z.gates (eval e.gates wires)) (by rw [eval_getD_old,eval_getD_old]; exact ht)
  have heOld : (eval z.gates (eval e.gates wires)).getD z.gates.length false =
      (eval e.gates wires).getD 0 false := by
    simpa only [Nat.zero_add] using eval_getD_old z.gates (eval e.gates wires) 0
  simp only [eval_getD_old,heOld,heValue,hzValue] at hflags
  simpa only [runCompiled_value,compilePointSelectors,e,z,eval_append] using hflags


theorem compilePointSelectors_lengths (f t a b : ℕ) (xa xb ya yb mi : List ℕ)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length)
    (hyb : yb.length = xa.length) (hm : mi.length = xa.length) :
    (compilePointSelectors f t a b xa xb ya yb mi).gates.length = 40*xa.length+13 ∧
      (compilePointSelectors f t a b xa xb ya yb mi).outputs.length = 3 := by
  let e := compileCoordinateEquality f t xa xb mi
  let z := compileCoordinateSumZero (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
  have he := compileCoordinateEquality_lengths f t xa xb mi hxb hm
  have hz := compileCoordinateSumZero_lengths (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
    (by simp only [shiftRefs_length,hyb,hya]) (by simp only [shiftRefs_length,hm,hya])
  have hf := compilePointBranchFlags_lengths (t+e.gates.length+z.gates.length)
    (a+e.gates.length+z.gates.length) (b+e.gates.length+z.gates.length) z.gates.length 0
  constructor
  · dsimp only [compilePointSelectors]
    rw [List.length_append,List.length_append]
    change e.gates.length+z.gates.length+_ = _
    rw [hf.1,he.1,hz.1,shiftRefs_length,hya]
    omega
  · exact hf.2

theorem compilePointSelectors_steps_le (f t a b : ℕ) (xa xb ya yb mi : List ℕ)
    (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length)
    (hyb : yb.length = xa.length) (hm : mi.length = xa.length) :
    let g := 40*xa.length+13
    (runCompiled (compilePointSelectors f t a b xa xb ya yb mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+3*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compilePointSelectors f t a b xa xb ya yb mi) wires
  have hl := compilePointSelectors_lengths f t a b xa xb ya yb mi hxb hya hyb hm
  rw [hl.1,hl.2] at h
  exact h

theorem compilePointSelectors_valid (f t a b n : ℕ) (xa xb ya yb mi : List ℕ)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length)
    (hyb : yb.length = xa.length) (hm : mi.length = xa.length)
    (hf : f < n) (ht : t < n) (ha : a < n) (hb : b < n)
    (hxa : ∀ i ∈ xa, i < n) (hxbs : ∀ i ∈ xb, i < n)
    (hyas : ∀ i ∈ ya, i < n) (hybs : ∀ i ∈ yb, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compilePointSelectors f t a b xa xb ya yb mi).gates ∧
      ∀ i ∈ (compilePointSelectors f t a b xa xb ya yb mi).outputs,
        i < n+(compilePointSelectors f t a b xa xb ya yb mi).gates.length := by
  generalize heEq : compileCoordinateEquality f t xa xb mi = e
  generalize hzEq : compileCoordinateSumZero (f+e.gates.length) (t+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length) = z
  generalize hvEq : compilePointBranchFlags (t+e.gates.length+z.gates.length)
    (a+e.gates.length+z.gates.length) (b+e.gates.length+z.gates.length) z.gates.length 0 = flags
  have he := compileCoordinateEquality_valid f t n xa xb mi hxb hm hf ht hxa hxbs hmi
  rw [heEq] at he
  have hz := compileCoordinateSumZero_valid (f+e.gates.length) (t+e.gates.length) (n+e.gates.length)
    (shiftRefs ya e.gates.length) (shiftRefs yb e.gates.length) (shiftRefs mi e.gates.length)
    (by simp only [shiftRefs_length,hyb,hya]) (by simp only [shiftRefs_length,hm,hya])
    (by omega) (by omega) (shiftRefs_valid _ n _ hyas) (shiftRefs_valid _ n _ hybs)
    (shiftRefs_valid _ n _ hmi)
  rw [hzEq] at hz
  have hv := compilePointBranchFlags_valid (t+e.gates.length+z.gates.length)
    (a+e.gates.length+z.gates.length) (b+e.gates.length+z.gates.length) z.gates.length 0
    (n+e.gates.length+z.gates.length) (by omega) (by omega) (by omega) (by omega) (by omega)
  rw [hvEq] at hv
  have hez := (wellFormed_append e.gates z.gates n).mpr ⟨he.1,hz.1⟩
  have hall := (wellFormed_append (e.gates++z.gates) flags.gates n).mpr
    ⟨hez,by simpa only [List.length_append,Nat.add_assoc] using hv.1⟩
  have hout : ∀ i ∈ flags.outputs, i < n+(e.gates++z.gates++flags.gates).length := by
    simpa only [List.length_append,Nat.add_assoc] using hv.2
  simpa only [compilePointSelectors,heEq,hzEq,hvEq] using And.intro hall hout

end TensorBoundaryBounds.BooleanNetlist
