import MachineAffineCoordinates

/-! Actual point-addition circuit contracts. Generic upstream candidates.
Execution costs concern the existing list evaluator, not a bit-runtime refinement. -/

namespace TensorBoundaryBounds.BooleanNetlist

def compileCoordinateChoice (s : ℕ) (xa xb ya yb : List ℕ) : CompiledRows 2 :=
  let x := compileWordMux s (xa.zip xb)
  let y := compileWordMux (s+x.gates.length)
    ((shiftRefs ya x.gates.length).zip (shiftRefs yb x.gates.length))
  ⟨x.gates++y.gates, ![shiftRefs x.outputs y.gates.length,y.outputs]⟩

theorem compileCoordinateChoice_value (s : ℕ) (xa xb ya yb : List ℕ) (wires : List Bool)
    (hxlen : xa.length = xb.length) (hylen : ya.length = yb.length) (r : Fin 2) :
    readOutputs (eval (compileCoordinateChoice s xa xb ya yb).gates wires)
      ((compileCoordinateChoice s xa xb ya yb).outputs r) =
      (![if wires.getD s false then readOutputs wires xa else readOutputs wires xb,
         if wires.getD s false then readOutputs wires ya else readOutputs wires yb] : Fin 2 → List Bool) r := by
  let x := compileWordMux s (xa.zip xb)
  let y := compileWordMux (s+x.gates.length)
    ((shiftRefs ya x.gates.length).zip (shiftRefs yb x.gates.length))
  have hx := compileWordMux_zip_value s xa xb wires hxlen
  have hy := compileWordMux_zip_value (s+x.gates.length)
    (shiftRefs ya x.gates.length) (shiftRefs yb x.gates.length) (eval x.gates wires)
    (by simp only [shiftRefs_length,hylen])
  rw [eval_getD_old,read_shiftRefs,read_shiftRefs] at hy
  have hx' : readOutputs (eval y.gates (eval x.gates wires)) (shiftRefs x.outputs y.gates.length) =
      if wires.getD s false then readOutputs wires xa else readOutputs wires xb := by
    rw [read_shiftRefs]
    exact hx
  have h := readOutputs_pair (eval y.gates (eval x.gates wires))
    (shiftRefs x.outputs y.gates.length) y.outputs _ _ hx' hy r
  simpa only [compileCoordinateChoice,x,y,eval_append] using h

theorem compileCoordinateChoice_lengths (s : ℕ) (xa xb ya yb : List ℕ)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length) :
    (compileCoordinateChoice s xa xb ya yb).gates.length = 6*xa.length ∧
      ∀ r, ((compileCoordinateChoice s xa xb ya yb).outputs r).length = xa.length := by
  constructor
  · simp only [compileCoordinateChoice,List.length_append,compileWordMux_length,shiftRefs_length,
      List.length_zip,hxb,hya,hyb,Nat.min_self]
    omega
  · simp only [Fin.forall_fin_two,compileCoordinateChoice,Matrix.cons_val_zero,Matrix.cons_val_one,
      shiftRefs_length,compileWordMux_outputs_length,List.length_zip,hxb,hya,hyb,Nat.min_self,and_self]

theorem compileCoordinateChoice_steps_le (s : ℕ) (xa xb ya yb : List ℕ) (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length) :
    let g := 6*xa.length
    (runCompiled (flattenRows (compileCoordinateChoice s xa xb ya yb)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+2*xa.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileCoordinateChoice s xa xb ya yb)) wires
  have hl := compileCoordinateChoice_lengths s xa xb ya yb hxb hya hyb
  rw [flattenRows_outputs_length _ _ hl.2] at h
  simpa only [flattenRows,hl.1] using h


theorem compileCoordinateChoice_valid (s n : ℕ) (xa xb ya yb : List ℕ)
    (hxlen : xa.length = xb.length) (hylen : ya.length = yb.length)
    (hs : s < n) (hxa : ∀ i ∈ xa, i < n) (hxb : ∀ i ∈ xb, i < n)
    (hya : ∀ i ∈ ya, i < n) (hyb : ∀ i ∈ yb, i < n) :
    WellFormed n (compileCoordinateChoice s xa xb ya yb).gates ∧
      ∀ r, ∀ i ∈ (compileCoordinateChoice s xa xb ya yb).outputs r,
        i < n+(compileCoordinateChoice s xa xb ya yb).gates.length := by
  generalize hxEq : compileWordMux s (xa.zip xb) = x
  generalize hyEq : compileWordMux (s+x.gates.length)
    ((shiftRefs ya x.gates.length).zip (shiftRefs yb x.gates.length)) = y
  have hx := compileWordMux_wellFormed s n (xa.zip xb) hs
    (zip_reference_bounds xa xb n hxlen hxa hxb)
  have hxr := compileWordMux_outputs_in_range s n (xa.zip xb)
  rw [hxEq] at hx hxr
  have hy := compileWordMux_wellFormed (s+x.gates.length) (n+x.gates.length)
    ((shiftRefs ya x.gates.length).zip (shiftRefs yb x.gates.length)) (by omega)
    (zip_reference_bounds _ _ _ (by simp only [shiftRefs_length,hylen])
      (shiftRefs_valid _ n _ hya) (shiftRefs_valid _ n _ hyb))
  have hyr := compileWordMux_outputs_in_range (s+x.gates.length) (n+x.gates.length)
    ((shiftRefs ya x.gates.length).zip (shiftRefs yb x.gates.length))
  rw [hyEq] at hy hyr
  have hv := (wellFormed_append x.gates y.gates n).mpr ⟨hx,hy⟩
  have hxshift := shiftRefs_valid x.outputs (n+x.gates.length) y.gates.length hxr
  have hout : ∀ r : Fin 2, ∀ i ∈ (![shiftRefs x.outputs y.gates.length,y.outputs] : Fin 2 → List ℕ) r,
      i < n+(x.gates++y.gates).length := by
    simp only [Fin.forall_fin_two,Matrix.cons_val_zero,Matrix.cons_val_one]
    constructor
    · simpa only [List.length_append,Nat.add_assoc] using hxshift
    · simpa only [List.length_append,Nat.add_assoc] using hyr
  simpa only [compileCoordinateChoice,hxEq,hyEq] using And.intro hv hout

theorem compileCoordinateChoice_reduced (s N : ℕ) (xa xb ya yb : List ℕ) (wires : List Bool)
    (hxlen : xa.length = xb.length) (hylen : ya.length = yb.length)
    (hxa : PrimeModularGates.decode (readOutputs wires xa) < N)
    (hxb : PrimeModularGates.decode (readOutputs wires xb) < N)
    (hya : PrimeModularGates.decode (readOutputs wires ya) < N)
    (hyb : PrimeModularGates.decode (readOutputs wires yb) < N) :
    ∀ r, PrimeModularGates.decode (readOutputs
      (eval (compileCoordinateChoice s xa xb ya yb).gates wires)
      ((compileCoordinateChoice s xa xb ya yb).outputs r)) < N := by
  simp_rw [compileCoordinateChoice_value s xa xb ya yb wires hxlen hylen]
  simp only [Fin.forall_fin_two,Matrix.cons_val_zero,Matrix.cons_val_one]
  cases hs : wires.getD s false
  · simpa only [hs,Bool.false_eq_true,ite_false] using And.intro hxb hyb
  · simpa only [hs,ite_true] using And.intro hxa hya

end TensorBoundaryBounds.BooleanNetlist
