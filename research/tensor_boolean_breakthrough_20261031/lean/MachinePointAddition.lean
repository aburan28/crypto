import MachinePointSelectors
import MachineCoordinateChoice
import MachineDoublePoint
import MachineChordPoint

/-! Actual point-addition circuit contracts. Generic upstream candidates.
Execution costs concern the existing list evaluator, not a bit-runtime refinement. -/

namespace TensorBoundaryBounds.BooleanNetlist

def compilePointAddition (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ) : CompiledRows 3 :=
  let selectors := compilePointSelectors f t a b xa xb ya yb mi
  let chord := compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
  let sc := selectors.gates.length+chord.gates.length
  let doubled := compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
  let scd := sc+doubled.gates.length
  let arithmetic := compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
  let scdm := scd+arithmetic.gates.length
  let withA := compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
  let scdma := scdm+withA.gates.length
  let withB := compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma)
  ⟨selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates,
    ![[chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
      withB.outputs 0,withB.outputs 1]⟩

theorem compilePointAddition_lengths (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length) :
    (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates.length =
      2*(58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+203*xa.length*xa.length+360*xa.length+23 ∧
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 0).length = 1 ∧
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 1).length = xa.length ∧
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 2).length = xa.length := by
  let selectors := compilePointSelectors f t a b xa xb ya yb mi
  let chord := compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
  let sc := selectors.gates.length+chord.gates.length
  let doubled := compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
  let scd := sc+doubled.gates.length
  let arithmetic := compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
  let scdm := scd+arithmetic.gates.length
  let withA := compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
  let scdma := scdm+withA.gates.length
  let withB := compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma)
  have hs := compilePointSelectors_lengths f t a b xa xb ya yb mi hxb hya hyb hmi
  have hc := compileChordPoint_lengths (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
    (by simp only [shiftRefs_length,hxb]) (by simp only [shiftRefs_length,hya])
    (by simp only [shiftRefs_length,hyb]) (by simp only [shiftRefs_length,ho])
    (by simp only [shiftRefs_length,hmi])
  have hcl : ∀ r, (chord.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hc.2
  have hd := compileDoublePoint_lengths (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
    (by simp only [shiftRefs_length,hya]) (by simp only [shiftRefs_length,ha4])
    (by simp only [shiftRefs_length,ho]) (by simp only [shiftRefs_length,hmi])
  have hdl : ∀ r, (doubled.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hd.2
  have hm := compileCoordinateChoice_lengths (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
    (by simp only [shiftRefs_length,hcl,hdl]) (by simp only [hdl])
    (by simp only [shiftRefs_length,hcl,hdl])
  have hml : ∀ r, (arithmetic.outputs r).length = xa.length := by
    simpa only [hdl] using hm.2
  have hA := compileCoordinateChoice_lengths (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
    (by simp only [shiftRefs_length,hml]) (by simp only [hml])
    (by simp only [shiftRefs_length,hml,hya])
  have hAl : ∀ r, (withA.outputs r).length = xa.length := by
    simpa only [hml] using hA.2
  have hB := compileCoordinateChoice_lengths (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma)
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [hAl])
    (by simp only [shiftRefs_length,hAl,hyb])
  have hBl : ∀ r, (withB.outputs r).length = xa.length := by
    simpa only [hAl] using hB.2
  have hsg : selectors.gates.length = 40*xa.length+13 := hs.1
  have hcg : chord.gates.length = (58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+87*xa.length*xa.length+147*xa.length+6 := by
    simpa only [shiftRefs_length] using hc.1
  have hdg : doubled.gates.length = (58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+116*xa.length*xa.length+155*xa.length+4 := by
    simpa only [shiftRefs_length] using hd.1
  have hmg : arithmetic.gates.length = 6*xa.length := by simpa only [hdl] using hm.1
  have hAg : withA.gates.length = 6*xa.length := by simpa only [hml] using hA.1
  have hBg : withB.gates.length = 6*xa.length := by simpa only [hAl] using hB.1
  have hg : (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates).length =
      2*(58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+203*xa.length*xa.length+360*xa.length+23 := by
    simp only [List.length_append,hsg,hcg,hdg,hmg,hAg,hBg]
    ring
  have hout : ((![ [chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
      withB.outputs 0,withB.outputs 1] : Fin 3 → List ℕ) 0).length = 1 ∧
      ((![ [chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
      withB.outputs 0,withB.outputs 1] : Fin 3 → List ℕ) 1).length = xa.length ∧
      ((![ [chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
      withB.outputs 0,withB.outputs 1] : Fin 3 → List ℕ) 2).length = xa.length := by
    change 1 = 1 ∧ (withB.outputs 0).length = xa.length ∧ (withB.outputs 1).length = xa.length
    exact ⟨rfl,hBl 0,hBl 1⟩
  simpa only [compilePointAddition,selectors,chord,sc,doubled,scd,arithmetic,scdm,withA,scdma,withB] using And.intro hg hout


theorem compilePointAddition_steps_le (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ)
    (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length) :
    let g := 2*(58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+203*xa.length*xa.length+360*xa.length+23
    (runCompiled (flattenRows (compilePointAddition f t a b N xa xb ya yb a4 ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(1+2*xa.length)*(wires.length+g+3) := by
  let program := compilePointAddition f t a b N xa xb ya yb a4 ones mi
  have hl := compilePointAddition_lengths f t a b N xa xb ya yb a4 ones mi hxb hya hyb ha4 ho hmi
  have hflat : (flattenRows program).outputs.length = 1+2*xa.length := by
    simp only [flattenRows,program,List.length_flatten,List.map_ofFn,Function.comp_def,List.sum_ofFn,
      Fin.sum_univ_three,hl.2.1,hl.2.2.1,hl.2.2.2]
    omega
  have h := runCompiled_steps_le (flattenRows program) wires
  rw [hflat] at h
  simpa only [flattenRows,program,hl.1] using h


theorem compilePointAddition_valid (f t a b N n : ℕ) (xa xb ya yb a4 ones mi : List ℕ)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length)
    (hf : f < n) (ht : t < n) (ha : a < n) (hb : b < n)
    (hxa : ∀ i ∈ xa, i < n) (hxbs : ∀ i ∈ xb, i < n)
    (hyas : ∀ i ∈ ya, i < n) (hybs : ∀ i ∈ yb, i < n)
    (ha4s : ∀ i ∈ a4, i < n) (hones : ∀ i ∈ ones, i < n) (hmis : ∀ i ∈ mi, i < n) :
    WellFormed n (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates ∧
      ∀ r, ∀ i ∈ (compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs r,
        i < n+(compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates.length := by
  generalize hSelectorsEq : compilePointSelectors f t a b xa xb ya yb mi = selectors
  generalize hChordEq : compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length) = chord
  let sc := selectors.gates.length+chord.gates.length
  generalize hDoubledEq : compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc) = doubled
  let scd := sc+doubled.gates.length
  generalize hArithmeticEq : compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) = arithmetic
  let scdm := scd+arithmetic.gates.length
  generalize hWithAEq : compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm) = withA
  let scdma := scdm+withA.gates.length
  generalize hWithBEq : compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma) = withB
  have hs := compilePointSelectors_lengths f t a b xa xb ya yb mi hxb hya hyb hmi
  rw [hSelectorsEq] at hs
  have hc := compileChordPoint_lengths (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
    (by simp only [shiftRefs_length,hxb]) (by simp only [shiftRefs_length,hya])
    (by simp only [shiftRefs_length,hyb]) (by simp only [shiftRefs_length,ho])
    (by simp only [shiftRefs_length,hmi])
  rw [hChordEq] at hc
  have hcl : ∀ r, (chord.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hc.2
  have hd := compileDoublePoint_lengths (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
    (by simp only [shiftRefs_length,hya]) (by simp only [shiftRefs_length,ha4])
    (by simp only [shiftRefs_length,ho]) (by simp only [shiftRefs_length,hmi])
  rw [hDoubledEq] at hd
  have hdl : ∀ r, (doubled.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hd.2
  have hm := compileCoordinateChoice_lengths (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
    (by simp only [shiftRefs_length,hcl,hdl]) (by simp only [hdl])
    (by simp only [shiftRefs_length,hcl,hdl])
  rw [hArithmeticEq] at hm
  have hml : ∀ r, (arithmetic.outputs r).length = xa.length := by
    simpa only [hdl] using hm.2
  have hA := compileCoordinateChoice_lengths (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
    (by simp only [shiftRefs_length,hml]) (by simp only [hml])
    (by simp only [shiftRefs_length,hml,hya])
  rw [hWithAEq] at hA
  have hAl : ∀ r, (withA.outputs r).length = xa.length := by
    simpa only [hml] using hA.2
  have hB := compileCoordinateChoice_lengths (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma)
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [hAl])
    (by simp only [shiftRefs_length,hAl,hyb])
  rw [hWithBEq] at hB
  have hBl : ∀ r, (withB.outputs r).length = xa.length := by
    simpa only [hAl] using hB.2
  have vS := compilePointSelectors_valid f t a b n xa xb ya yb mi hxb hya hyb hmi
    hf ht ha hb hxa hxbs hyas hybs hmis
  rw [hSelectorsEq] at vS
  have sOut : selectors.outputs = [7,4,0] := by rw [← hSelectorsEq]; rfl
  have h7 := vS.2 7 (by rw [sOut]; simp)
  have h4 := vS.2 4 (by rw [sOut]; simp)
  have h0 := vS.2 0 (by rw [sOut]; simp)
  have vC := compileChordPoint_valid (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (n+selectors.gates.length)
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
    (by simp only [shiftRefs_length,hxb]) (by simp only [shiftRefs_length,hya])
    (by simp only [shiftRefs_length,hyb]) (by simp only [shiftRefs_length,ho])
    (by simp only [shiftRefs_length,hmi]) (by omega) (by omega) h7
    (shiftRefs_valid _ n _ hxa) (shiftRefs_valid _ n _ hxbs)
    (shiftRefs_valid _ n _ hyas) (shiftRefs_valid _ n _ hybs)
    (shiftRefs_valid _ n _ hones) (shiftRefs_valid _ n _ hmis)
  rw [hChordEq] at vC
  have vD := compileDoublePoint_valid (f+sc) (t+sc) (4+chord.gates.length) N (n+sc)
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
    (by simp only [shiftRefs_length,hya]) (by simp only [shiftRefs_length,ha4])
    (by simp only [shiftRefs_length,ho]) (by simp only [shiftRefs_length,hmi])
    (by omega) (by omega) (by dsimp [sc]; omega)
    (shiftRefs_valid _ n _ hxa) (shiftRefs_valid _ n _ hyas)
    (shiftRefs_valid _ n _ ha4s) (shiftRefs_valid _ n _ hones) (shiftRefs_valid _ n _ hmis)
  rw [hDoubledEq] at vD
  have cShift (r : Fin 2) : ∀ i ∈ shiftRefs (chord.outputs r) doubled.gates.length, i < n+scd := by
    simpa only [scd,sc,Nat.add_assoc] using
      shiftRefs_valid (chord.outputs r) (n+selectors.gates.length+chord.gates.length) doubled.gates.length (vC.2 r)
  have dBounds (r : Fin 2) : ∀ i ∈ doubled.outputs r, i < n+scd := by
    simpa only [scd,Nat.add_assoc] using vD.2 r
  have vM := compileCoordinateChoice_valid (4+chord.gates.length+doubled.gates.length) (n+scd)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
    (by simp only [shiftRefs_length,hdl,hcl]) (by simp only [shiftRefs_length,hdl,hcl])
    (by dsimp [scd,sc]; omega) (dBounds 0) (cShift 0) (dBounds 1) (cShift 1)
  rw [hArithmeticEq] at vM
  have mBounds (r : Fin 2) : ∀ i ∈ arithmetic.outputs r, i < n+scdm := by
    simpa only [scdm,Nat.add_assoc] using vM.2 r
  have vA := compileCoordinateChoice_valid (b+scdm) (n+scdm)
    (arithmetic.outputs 0) (shiftRefs xa scdm) (arithmetic.outputs 1) (shiftRefs ya scdm)
    (by simp only [shiftRefs_length,hml]) (by simp only [shiftRefs_length,hml,hya])
    (by omega) (mBounds 0) (shiftRefs_valid _ n _ hxa) (mBounds 1) (shiftRefs_valid _ n _ hyas)
  rw [hWithAEq] at vA
  have aBounds (r : Fin 2) : ∀ i ∈ withA.outputs r, i < n+scdma := by
    simpa only [scdma,Nat.add_assoc] using vA.2 r
  have vB := compileCoordinateChoice_valid (a+scdma) (n+scdma)
    (withA.outputs 0) (shiftRefs xb scdma) (withA.outputs 1) (shiftRefs yb scdma)
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [shiftRefs_length,hAl,hyb])
    (by omega) (aBounds 0) (shiftRefs_valid _ n _ hxbs) (aBounds 1) (shiftRefs_valid _ n _ hybs)
  rw [hWithBEq] at vB
  have vSC := (wellFormed_append selectors.gates chord.gates n).mpr ⟨vS.1,vC.1⟩
  have vSCD := (wellFormed_append (selectors.gates++chord.gates) doubled.gates n).mpr
    ⟨vSC,by simpa only [List.length_append,sc,Nat.add_assoc] using vD.1⟩
  have vSCDM := (wellFormed_append (selectors.gates++chord.gates++doubled.gates) arithmetic.gates n).mpr
    ⟨vSCD,by simpa only [List.length_append,scd,sc,Nat.add_assoc] using vM.1⟩
  have vSCDMA := (wellFormed_append (selectors.gates++chord.gates++doubled.gates++arithmetic.gates) withA.gates n).mpr
    ⟨vSCDM,by simpa only [List.length_append,scdm,scd,sc,Nat.add_assoc] using vA.1⟩
  have vAll := (wellFormed_append (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates) withB.gates n).mpr
    ⟨vSCDMA,by simpa only [List.length_append,scdma,scdm,scd,sc,Nat.add_assoc] using vB.1⟩
  have hout : ∀ r : Fin 3, ∀ i ∈
      (![[chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
          withB.outputs 0,withB.outputs 1] : Fin 3 → List ℕ) r,
      i < n+(selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates).length := by
    intro r
    fin_cases r
    · change ∀ i ∈ [chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length], _
      intro i hi
      simp only [List.mem_singleton] at hi
      subst i
      simp only [List.length_append]
      omega
    · change ∀ i ∈ withB.outputs 0, _
      simpa only [List.length_append,scdma,scdm,scd,sc,Nat.add_assoc] using vB.2 0
    · change ∀ i ∈ withB.outputs 1, _
      simpa only [List.length_append,scdma,scdm,scd,sc,Nat.add_assoc] using vB.2 1
  simpa only [compilePointAddition,hSelectorsEq,hChordEq,hDoubledEq,hArithmeticEq,hWithAEq,hWithBEq,
    sc,scd,scdm,scdma] using And.intro vAll hout


theorem compilePointAddition_reduced {width N : ℕ} (f t a b : ℕ)
    (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB A4 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hxaVal : readOutputs wires xa = XA.val) (hxbVal : readOutputs wires xb = XB.val)
    (hyaVal : readOutputs wires ya = YA.val) (hybVal : readOutputs wires yb = YB.val)
    (ha4Val : readOutputs wires a4 = A4.val)
    (hoVal : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hmVal : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hcap : 2*N ≤ 2^width)
    (hxar : PrimeModularGates.wordNat XA < N) (hxbr : PrimeModularGates.wordNat XB < N)
    (hyar : PrimeModularGates.wordNat YA < N) (hybr : PrimeModularGates.wordNat YB < N)
    (har : PrimeModularGates.wordNat A4 < N) :
    PrimeModularGates.decode (readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 1)) < N ∧
    PrimeModularGates.decode (readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 2)) < N := by
  have hlen (xs : List ℕ) (v : PrimeModularGates.Word width) (hv : readOutputs wires xs = v.val) : xs.length = width := by
    simpa only [readOutputs,List.length_map,v.property] using congrArg List.length hv
  have hxb : xb.length = xa.length := (hlen xb XB hxbVal).trans (hlen xa XA hxaVal).symm
  have hya : ya.length = xa.length := (hlen ya YA hyaVal).trans (hlen xa XA hxaVal).symm
  have hyb : yb.length = xa.length := (hlen yb YB hybVal).trans (hlen xa XA hxaVal).symm
  have ha4 : a4.length = xa.length := (hlen a4 A4 ha4Val).trans (hlen xa XA hxaVal).symm
  have ho : ones.length = xa.length := (hlen ones (PrimeModularGates.ofNatWord width 1) hoVal).trans (hlen xa XA hxaVal).symm
  have hmi : mi.length = xa.length := (hlen mi (PrimeModularGates.ofNatWord width N) hmVal).trans (hlen xa XA hxaVal).symm
  generalize hSelectorsEq : compilePointSelectors f t a b xa xb ya yb mi = selectors
  generalize hChordEq : compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length) = chord
  let sc := selectors.gates.length+chord.gates.length
  generalize hDoubledEq : compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc) = doubled
  let scd := sc+doubled.gates.length
  generalize hArithmeticEq : compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) = arithmetic
  let scdm := scd+arithmetic.gates.length
  generalize hWithAEq : compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm) = withA
  let scdma := scdm+withA.gates.length
  generalize hWithBEq : compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma) = withB
  have hs := compilePointSelectors_lengths f t a b xa xb ya yb mi hxb hya hyb hmi
  rw [hSelectorsEq] at hs
  have hc := compileChordPoint_lengths (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
    (by simp only [shiftRefs_length,hxb]) (by simp only [shiftRefs_length,hya])
    (by simp only [shiftRefs_length,hyb]) (by simp only [shiftRefs_length,ho])
    (by simp only [shiftRefs_length,hmi])
  rw [hChordEq] at hc
  have hcl : ∀ r, (chord.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hc.2
  have hd := compileDoublePoint_lengths (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
    (by simp only [shiftRefs_length,hya]) (by simp only [shiftRefs_length,ha4])
    (by simp only [shiftRefs_length,ho]) (by simp only [shiftRefs_length,hmi])
  rw [hDoubledEq] at hd
  have hdl : ∀ r, (doubled.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hd.2
  have hm := compileCoordinateChoice_lengths (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
    (by simp only [shiftRefs_length,hcl,hdl]) (by simp only [hdl])
    (by simp only [shiftRefs_length,hcl,hdl])
  rw [hArithmeticEq] at hm
  have hml : ∀ r, (arithmetic.outputs r).length = xa.length := by
    simpa only [hdl] using hm.2
  have hA := compileCoordinateChoice_lengths (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
    (by simp only [shiftRefs_length,hml]) (by simp only [hml])
    (by simp only [shiftRefs_length,hml,hya])
  rw [hWithAEq] at hA
  have hAl : ∀ r, (withA.outputs r).length = xa.length := by
    simpa only [hml] using hA.2
  let wS := eval selectors.gates wires
  let wC := eval chord.gates wS
  let wD := eval doubled.gates wC
  let wM := eval arithmetic.gates wD
  let wA := eval withA.gates wM
  let wB := eval withB.gates wA
  have hC (r : Fin 2) : PrimeModularGates.decode (readOutputs wC (chord.outputs r)) < N := by
    have h := compileChordPoint_reduced (f+selectors.gates.length) (t+selectors.gates.length) 7
      (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
      (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
      (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length) wS XA XB YA YB
      (by dsimp only [wS]; rw [eval_getD_old]; exact hf)
      (by dsimp only [wS]; rw [eval_getD_old]; exact ht)
      (by rw [read_shiftRefs]; exact hxaVal) (by rw [read_shiftRefs]; exact hxbVal)
      (by rw [read_shiftRefs]; exact hyaVal) (by rw [read_shiftRefs]; exact hybVal)
      (by rw [read_shiftRefs]; exact hoVal) (by rw [read_shiftRefs]; exact hmVal)
      hN hcap hxar hxbr hyar hybr r
    rw [hChordEq] at h
    exact h
  have readSC (xs : List ℕ) : readOutputs wC (shiftRefs xs sc) = readOutputs wires xs := by
    simpa only [wC,wS,sc,List.length_append,eval_append] using
      read_shiftRefs (selectors.gates++chord.gates) wires xs
  have getSC (i : ℕ) : wC.getD (i+sc) false = wires.getD i false := by
    simpa only [wC,wS,sc,List.length_append,eval_append] using
      eval_getD_old (selectors.gates++chord.gates) wires i
  have hD (r : Fin 2) : PrimeModularGates.decode (readOutputs wD (doubled.outputs r)) < N := by
    have h := compileDoublePoint_reduced (f+sc) (t+sc) (4+chord.gates.length)
      (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
      wC XA YA A4 (by rw [getSC]; exact hf) (by rw [getSC]; exact ht)
      (by rw [readSC]; exact hxaVal) (by rw [readSC]; exact hyaVal)
      (by rw [readSC]; exact ha4Val) (by rw [readSC]; exact hoVal) (by rw [readSC]; exact hmVal)
      hN hcap hxar hyar har r
    rw [hDoubledEq] at h
    exact h
  have hCs (r : Fin 2) : PrimeModularGates.decode
      (readOutputs wD (shiftRefs (chord.outputs r) doubled.gates.length)) < N := by
    rw [read_shiftRefs]
    exact hC r
  have hM := compileCoordinateChoice_reduced (4+chord.gates.length+doubled.gates.length) N
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) wD
    (by simp only [shiftRefs_length,hdl,hcl]) (by simp only [shiftRefs_length,hdl,hcl])
    (hD 0) (hCs 0) (hD 1) (hCs 1)
  rw [hArithmeticEq] at hM
  have readSCDM (xs : List ℕ) : readOutputs wM (shiftRefs xs scdm) = readOutputs wires xs := by
    simpa only [wM,wD,wC,wS,scdm,scd,sc,List.length_append,eval_append] using
      read_shiftRefs (selectors.gates++chord.gates++doubled.gates++arithmetic.gates) wires xs
  have hAr := compileCoordinateChoice_reduced (b+scdm) N
    (arithmetic.outputs 0) (shiftRefs xa scdm) (arithmetic.outputs 1) (shiftRefs ya scdm) wM
    (by simp only [shiftRefs_length,hml]) (by simp only [shiftRefs_length,hml,hya])
    (hM 0) (by rw [readSCDM,hxaVal]; exact hxar)
    (hM 1) (by rw [readSCDM,hyaVal]; exact hyar)
  rw [hWithAEq] at hAr
  have readSCDMA (xs : List ℕ) : readOutputs wA (shiftRefs xs scdma) = readOutputs wires xs := by
    simpa only [wA,wM,wD,wC,wS,scdma,scdm,scd,sc,List.length_append,eval_append] using
      read_shiftRefs (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates) wires xs
  have hBr := compileCoordinateChoice_reduced (a+scdma) N
    (withA.outputs 0) (shiftRefs xb scdma) (withA.outputs 1) (shiftRefs yb scdma) wA
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [shiftRefs_length,hAl,hyb])
    (hAr 0) (by rw [readSCDMA,hxbVal]; exact hxbr)
    (hAr 1) (by rw [readSCDMA,hybVal]; exact hybr)
  rw [hWithBEq] at hBr
  have hout : PrimeModularGates.decode (readOutputs wB (withB.outputs 0)) < N ∧
      PrimeModularGates.decode (readOutputs wB (withB.outputs 1)) < N := ⟨hBr 0,hBr 1⟩
  dsimp only [sc,scd,scdm,scdma] at hDoubledEq hArithmeticEq hWithAEq hWithBEq
  have hp : compilePointAddition f t a b N xa xb ya yb a4 ones mi =
      (⟨selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates,
        ![[chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
          withB.outputs 0,withB.outputs 1]⟩ : CompiledRows 3) := by
    simp only [compilePointAddition,hSelectorsEq,hChordEq,hDoubledEq,hArithmeticEq,hWithAEq,hWithBEq]
  rw [hp]
  change PrimeModularGates.decode (readOutputs
      (eval (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates) wires)
      (withB.outputs 0)) < N ∧
    PrimeModularGates.decode (readOutputs
      (eval (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates) wires)
      (withB.outputs 1)) < N
  simpa only [wB,wA,wM,wD,wC,wS,eval_append] using hout


theorem compilePointAddition_flag (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool) :
    readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 0) =
      [(eval (compilePointSelectors f t a b xa xb ya yb mi).gates wires).getD 0 false] := by
  generalize hSelectorsEq : compilePointSelectors f t a b xa xb ya yb mi = selectors
  generalize hChordEq : compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length) = chord
  let sc := selectors.gates.length+chord.gates.length
  generalize hDoubledEq : compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc) = doubled
  let scd := sc+doubled.gates.length
  generalize hArithmeticEq : compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) = arithmetic
  let scdm := scd+arithmetic.gates.length
  generalize hWithAEq : compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm) = withA
  let scdma := scdm+withA.gates.length
  generalize hWithBEq : compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma) = withB
  dsimp only [sc,scd,scdm,scdma] at hDoubledEq hArithmeticEq hWithAEq hWithBEq
  have hp : compilePointAddition f t a b N xa xb ya yb a4 ones mi =
      (⟨selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates,
        ![[chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
          withB.outputs 0,withB.outputs 1]⟩ : CompiledRows 3) := by
    simp only [compilePointAddition,hSelectorsEq,hChordEq,hDoubledEq,hArithmeticEq,hWithAEq,hWithBEq]
  rw [hp]
  change [(eval (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates) wires).getD
      (chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length) false] =
    [(eval selectors.gates wires).getD 0 false]
  have h := eval_getD_old (chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates)
    (eval selectors.gates wires) 0
  simpa only [List.length_append,eval_append,Nat.zero_add,Nat.add_assoc] using congrArg (fun v => [v]) h

theorem compilePointAddition_finite_value {width N : ℕ} [NeZero N]
    (f t a b : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hxa : readOutputs wires xa = XA.val) (hxb : readOutputs wires xb = XB.val)
    (hya : readOutputs wires ya = YA.val) (hyb : readOutputs wires yb = YB.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hxar : PrimeModularGates.wordNat XA < N) (hxbr : PrimeModularGates.wordNat XB < N)
    (hyar : PrimeModularGates.wordNat YA < N) (hybr : PrimeModularGates.wordNat YB < N) :
    readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 0) =
      [(wires.getD a false || wires.getD b false) &&
        !(wires.getD a false && wires.getD b false &&
          decide (PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB) &&
          decide (PrimeModularGates.wordValueMod N YA + PrimeModularGates.wordValueMod N YB = 0))] := by
  rw [compilePointAddition_flag]
  have hs := compilePointSelectors_value f t a b xa xb ya yb mi wires XA XB YA YB
    hf ht hxa hxb hya hyb hm hc hxar hxbr hyar hybr
  have hout : (compilePointSelectors f t a b xa xb ya yb mi).outputs = [7,4,0] := rfl
  rw [runCompiled_value,hout] at hs
  have h := congrArg (fun bits : List Bool => bits.getD 2 false) hs
  simp only [readOutputs,List.map_cons,List.map_nil,List.getD_cons_succ,List.getD_cons_zero] at h
  exact congrArg (fun v => [v]) h


open WeierstrassCurve WeierstrassCurve.Affine

theorem compilePointAddition_finite_iff_sum_ne_zero {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t a b : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hxa : readOutputs wires xa = XA.val) (hxb : readOutputs wires xb = XB.val)
    (hya : readOutputs wires ya = YA.val) (hyb : readOutputs wires yb = YB.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hxar : PrimeModularGates.wordNat XA < N) (hxbr : PrimeModularGates.wordNat XB < N)
    (hyar : PrimeModularGates.wordNat YA < N) (hybr : PrimeModularGates.wordNat YB < N)
    (hA : wires.getD a false = true → W.Nonsingular
      (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N YA))
    (hB : wires.getD b false = true → W.Nonsingular
      (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N YB)) :
    let P : W.Point := if h : wires.getD a false = true then Point.some _ _ (hA h) else 0
    let Q : W.Point := if h : wires.getD b false = true then Point.some _ _ (hB h) else 0
    readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 0) = [true] ↔ P+Q ≠ 0 := by
  dsimp only
  rw [compilePointAddition_finite_value f t a b xa xb ya yb a4 ones mi wires XA XB YA YB
    hf ht hxa hxb hya hyb hm hc hxar hxbr hyar hybr]
  by_cases ha : wires.getD a false = true
  · by_cases hb : wires.getD b false = true
    · simp only [List.getD] at ha hb
      have hz : Point.some _ _ (hA ha) + Point.some _ _ (hB hb) = 0 ↔
          PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB ∧
          PrimeModularGates.wordValueMod N YA + PrimeModularGates.wordValueMod N YB = 0 := by
        rw [add_eq_zero_iff_eq_neg,Point.neg_some,Point.some.injEq]
        simp only [negY,hW.1,hW.2.2,zero_mul,sub_zero,eq_neg_iff_add_eq_zero]
      simp [ha,hb,hz,imp_iff_not_or]
    · simp only [List.getD] at ha hb
      simp [ha,hb,Point.some_ne_zero]
  · by_cases hb : wires.getD b false = true
    · simp only [List.getD] at ha hb
      simp [ha,hb,Point.some_ne_zero]
    · simp only [List.getD] at ha hb
      simp [ha,hb]

theorem compilePointAddition_coordinates (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ)
    (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length) :
  let selectors := compilePointSelectors f t a b xa xb ya yb mi
  let chord := compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
  let sc := selectors.gates.length+chord.gates.length
  let doubled := compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
  readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 1) =
    (if wires.getD a false then
      if wires.getD b false then
        if (eval selectors.gates wires).getD 4 false then
          readOutputs (eval doubled.gates (eval chord.gates (eval selectors.gates wires))) (doubled.outputs 0)
        else readOutputs (eval chord.gates (eval selectors.gates wires)) (chord.outputs 0)
      else readOutputs wires xa
    else readOutputs wires xb) ∧
  readOutputs (eval (compilePointAddition f t a b N xa xb ya yb a4 ones mi).gates wires)
      ((compilePointAddition f t a b N xa xb ya yb a4 ones mi).outputs 2) =
    (if wires.getD a false then
      if wires.getD b false then
        if (eval selectors.gates wires).getD 4 false then
          readOutputs (eval doubled.gates (eval chord.gates (eval selectors.gates wires))) (doubled.outputs 1)
        else readOutputs (eval chord.gates (eval selectors.gates wires)) (chord.outputs 1)
      else readOutputs wires ya
    else readOutputs wires yb) := by
  dsimp only
  generalize hSelectorsEq : compilePointSelectors f t a b xa xb ya yb mi = selectors
  generalize hChordEq : compileChordPoint (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length) = chord
  let sc := selectors.gates.length+chord.gates.length
  generalize hDoubledEq : compileDoublePoint (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc) = doubled
  let scd := sc+doubled.gates.length
  generalize hArithmeticEq : compileCoordinateChoice (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) = arithmetic
  let scdm := scd+arithmetic.gates.length
  generalize hWithAEq : compileCoordinateChoice (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm) = withA
  let scdma := scdm+withA.gates.length
  generalize hWithBEq : compileCoordinateChoice (a+scdma) (withA.outputs 0) (shiftRefs xb scdma)
    (withA.outputs 1) (shiftRefs yb scdma) = withB
  have hs := compilePointSelectors_lengths f t a b xa xb ya yb mi hxb hya hyb hmi
  rw [hSelectorsEq] at hs
  have hc := compileChordPoint_lengths (f+selectors.gates.length) (t+selectors.gates.length) 7 N
    (shiftRefs xa selectors.gates.length) (shiftRefs xb selectors.gates.length)
    (shiftRefs ya selectors.gates.length) (shiftRefs yb selectors.gates.length)
    (shiftRefs ones selectors.gates.length) (shiftRefs mi selectors.gates.length)
    (by simp only [shiftRefs_length,hxb]) (by simp only [shiftRefs_length,hya])
    (by simp only [shiftRefs_length,hyb]) (by simp only [shiftRefs_length,ho])
    (by simp only [shiftRefs_length,hmi])
  rw [hChordEq] at hc
  have hcl : ∀ r, (chord.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hc.2
  have hd := compileDoublePoint_lengths (f+sc) (t+sc) (4+chord.gates.length) N
    (shiftRefs xa sc) (shiftRefs ya sc) (shiftRefs a4 sc) (shiftRefs ones sc) (shiftRefs mi sc)
    (by simp only [shiftRefs_length,hya]) (by simp only [shiftRefs_length,ha4])
    (by simp only [shiftRefs_length,ho]) (by simp only [shiftRefs_length,hmi])
  rw [hDoubledEq] at hd
  have hdl : ∀ r, (doubled.outputs r).length = xa.length := by
    simpa only [shiftRefs_length] using hd.2
  have hm := compileCoordinateChoice_lengths (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length)
    (by simp only [shiftRefs_length,hcl,hdl]) (by simp only [hdl])
    (by simp only [shiftRefs_length,hcl,hdl])
  rw [hArithmeticEq] at hm
  have hml : ∀ r, (arithmetic.outputs r).length = xa.length := by
    simpa only [hdl] using hm.2
  have hA := compileCoordinateChoice_lengths (b+scdm) (arithmetic.outputs 0) (shiftRefs xa scdm)
    (arithmetic.outputs 1) (shiftRefs ya scdm)
    (by simp only [shiftRefs_length,hml]) (by simp only [hml])
    (by simp only [shiftRefs_length,hml,hya])
  rw [hWithAEq] at hA
  have hAl : ∀ r, (withA.outputs r).length = xa.length := by
    simpa only [hml] using hA.2
  let wS := eval selectors.gates wires
  let wC := eval chord.gates wS
  let wD := eval doubled.gates wC
  let wM := eval arithmetic.gates wD
  let wA := eval withA.gates wM
  let wB := eval withB.gates wA
  have readM (xs : List ℕ) : readOutputs wM (shiftRefs xs scdm) = readOutputs wires xs := by
    simpa only [wM,wD,wC,wS,scdm,scd,sc,List.length_append,eval_append] using read_shiftRefs (selectors.gates++chord.gates++doubled.gates++arithmetic.gates) wires xs
  have getM (i : ℕ) : wM.getD (i+scdm) false = wires.getD i false := by
    simpa only [wM,wD,wC,wS,scdm,scd,sc,List.length_append,eval_append] using eval_getD_old (selectors.gates++chord.gates++doubled.gates++arithmetic.gates) wires i
  have readA (xs : List ℕ) : readOutputs wA (shiftRefs xs scdma) = readOutputs wires xs := by
    simpa only [wA,wM,wD,wC,wS,scdma,scdm,scd,sc,List.length_append,eval_append] using read_shiftRefs (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates) wires xs
  have getA (i : ℕ) : wA.getD (i+scdma) false = wires.getD i false := by
    simpa only [wA,wM,wD,wC,wS,scdma,scdm,scd,sc,List.length_append,eval_append] using eval_getD_old (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates) wires i
  have hM0 := compileCoordinateChoice_value (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) wD
    (by simp only [shiftRefs_length,hdl,hcl]) (by simp only [shiftRefs_length,hdl,hcl]) 0
  rw [hArithmeticEq] at hM0
  simp only [Matrix.cons_val_zero] at hM0
  change readOutputs wM (arithmetic.outputs 0) = _ at hM0
  simp only [wD,wC,eval_getD_old,read_shiftRefs] at hM0
  have hA0 := compileCoordinateChoice_value (b+scdm)
    (arithmetic.outputs 0) (shiftRefs xa scdm) (arithmetic.outputs 1) (shiftRefs ya scdm) wM
    (by simp only [shiftRefs_length,hml]) (by simp only [shiftRefs_length,hml,hya]) 0
  rw [hWithAEq] at hA0
  simp only [Matrix.cons_val_zero,getM,readM] at hA0
  change readOutputs wA (withA.outputs 0) = _ at hA0
  have hB0 := compileCoordinateChoice_value (a+scdma)
    (withA.outputs 0) (shiftRefs xb scdma) (withA.outputs 1) (shiftRefs yb scdma) wA
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [shiftRefs_length,hAl,hyb]) 0
  rw [hWithBEq] at hB0
  simp only [Matrix.cons_val_zero,getA,readA] at hB0
  change readOutputs wB (withB.outputs 0) = _ at hB0
  rw [hA0,hM0] at hB0
  have hM1 := compileCoordinateChoice_value (4+chord.gates.length+doubled.gates.length)
    (doubled.outputs 0) (shiftRefs (chord.outputs 0) doubled.gates.length)
    (doubled.outputs 1) (shiftRefs (chord.outputs 1) doubled.gates.length) wD
    (by simp only [shiftRefs_length,hdl,hcl]) (by simp only [shiftRefs_length,hdl,hcl]) 1
  rw [hArithmeticEq] at hM1
  simp only [Matrix.cons_val_one,Matrix.cons_val_zero] at hM1
  change readOutputs wM (arithmetic.outputs 1) = _ at hM1
  simp only [wD,wC,eval_getD_old,read_shiftRefs] at hM1
  have hA1 := compileCoordinateChoice_value (b+scdm)
    (arithmetic.outputs 0) (shiftRefs xa scdm) (arithmetic.outputs 1) (shiftRefs ya scdm) wM
    (by simp only [shiftRefs_length,hml]) (by simp only [shiftRefs_length,hml,hya]) 1
  rw [hWithAEq] at hA1
  simp only [Matrix.cons_val_one,Matrix.cons_val_zero,getM,readM] at hA1
  change readOutputs wA (withA.outputs 1) = _ at hA1
  have hB1 := compileCoordinateChoice_value (a+scdma)
    (withA.outputs 0) (shiftRefs xb scdma) (withA.outputs 1) (shiftRefs yb scdma) wA
    (by simp only [shiftRefs_length,hAl,hxb]) (by simp only [shiftRefs_length,hAl,hyb]) 1
  rw [hWithBEq] at hB1
  simp only [Matrix.cons_val_one,Matrix.cons_val_zero,getA,readA] at hB1
  change readOutputs wB (withB.outputs 1) = _ at hB1
  rw [hA1,hM1] at hB1
  dsimp only [sc,scd,scdm,scdma] at hDoubledEq hArithmeticEq hWithAEq hWithBEq
  have hp : compilePointAddition f t a b N xa xb ya yb a4 ones mi =
      (⟨selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates,
        ![[chord.gates.length+doubled.gates.length+arithmetic.gates.length+withA.gates.length+withB.gates.length],
          withB.outputs 0,withB.outputs 1]⟩ : CompiledRows 3) := by
    simp only [compilePointAddition,hSelectorsEq,hChordEq,hDoubledEq,hArithmeticEq,hWithAEq,hWithBEq]
  rw [hp]
  change readOutputs (eval (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates) wires) (withB.outputs 0) = _ ∧ readOutputs (eval (selectors.gates++chord.gates++doubled.gates++arithmetic.gates++withA.gates++withB.gates) wires) (withB.outputs 1) = _
  simpa only [wB,wA,wM,wD,wC,wS,eval_append] using And.intro hB0 hB1

theorem compilePointAddition_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t a b : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB A4 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hxa : readOutputs wires xa = XA.val) (hxb : readOutputs wires xb = XB.val)
    (hya : readOutputs wires ya = YA.val) (hyb : readOutputs wires yb = YB.val)
    (ha4 : readOutputs wires a4 = A4.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hxar : PrimeModularGates.wordNat XA < N) (hxbr : PrimeModularGates.wordNat XB < N)
    (hyar : PrimeModularGates.wordNat YA < N) (hybr : PrimeModularGates.wordNat YB < N)
    (ha4r : PrimeModularGates.wordNat A4 < N)
    (hcoeff : PrimeModularGates.wordValueMod N A4 = W.a₄)
    (hA : wires.getD a false = true → W.Nonsingular
      (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N YA))
    (hB : wires.getD b false = true → W.Nonsingular
      (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N YB)) :
    let P : W.Point := if h : wires.getD a false = true then Point.some _ _ (hA h) else 0
    let Q : W.Point := if h : wires.getD b false = true then Point.some _ _ (hB h) else 0
    let program := compilePointAddition f t a b N xa xb ya yb a4 ones mi
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval program.gates wires) (program.outputs r)) : ZMod N)
    if readOutputs (eval program.gates wires) (program.outputs 0) = [true] then
      ∃ hOut : W.Nonsingular (out 1) (out 2), Point.some _ _ hOut = P+Q
    else P+Q = 0 := by
  dsimp only
  have hflag := compilePointAddition_finite_iff_sum_ne_zero W hW f t a b xa xb ya yb a4 ones mi
    wires XA XB YA YB hf ht hxa hxb hya hyb hm hc hxar hxbr hyar hybr hA hB
  dsimp only at hflag
  split
  case isFalse hout => exact not_not.mp (fun hn => hout (hflag.mpr hn))
  rename_i hout
  have hxl : xa.length = width := by
    simpa only [readOutputs,List.length_map,XA.property] using congrArg List.length hxa
  have hxbl : xb.length = width := by
    simpa only [readOutputs,List.length_map,XB.property] using congrArg List.length hxb
  have hyl : ya.length = width := by
    simpa only [readOutputs,List.length_map,YA.property] using congrArg List.length hya
  have hybl : yb.length = width := by
    simpa only [readOutputs,List.length_map,YB.property] using congrArg List.length hyb
  have hal : a4.length = width := by
    simpa only [readOutputs,List.length_map,A4.property] using congrArg List.length ha4
  have hol : ones.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hcoords := compilePointAddition_coordinates f t a b N xa xb ya yb a4 ones mi wires
    (by omega) (by omega) (by omega) (by omega) (by omega) (by omega)
  dsimp only at hcoords
  generalize hSEq : compilePointSelectors f t a b xa xb ya yb mi = S at hcoords
  generalize hCEq : compileChordPoint (f+S.gates.length) (t+S.gates.length) 7 N
    (shiftRefs xa S.gates.length) (shiftRefs xb S.gates.length)
    (shiftRefs ya S.gates.length) (shiftRefs yb S.gates.length)
    (shiftRefs ones S.gates.length) (shiftRefs mi S.gates.length) = C at hcoords
  generalize hDEq : compileDoublePoint (f+(S.gates.length+C.gates.length))
    (t+(S.gates.length+C.gates.length)) (4+C.gates.length) N
    (shiftRefs xa (S.gates.length+C.gates.length)) (shiftRefs ya (S.gates.length+C.gates.length))
    (shiftRefs a4 (S.gates.length+C.gates.length)) (shiftRefs ones (S.gates.length+C.gates.length))
    (shiftRefs mi (S.gates.length+C.gates.length)) = D at hcoords
  let wS := eval S.gates wires
  let wC := eval C.gates wS
  have hs := compilePointSelectors_value f t a b xa xb ya yb mi wires XA XB YA YB
    hf ht hxa hxb hya hyb hm hc hxar hxbr hyar hybr
  have hsout : S.outputs = [7,4,0] := by rw [← hSEq]; rfl
  rw [runCompiled_value,hSEq,hsout] at hs
  have h7 := congrArg (fun bits : List Bool => bits.getD 0 false) hs
  have h4 := congrArg (fun bits : List Bool => bits.getD 1 false) hs
  simp only [readOutputs,List.map_cons,List.map_nil,List.getD_cons_succ,List.getD_cons_zero] at h7 h4
  have readSC (xs : List ℕ) : readOutputs wC (shiftRefs xs (S.gates.length+C.gates.length)) =
      readOutputs wires xs := by
    simpa only [wC,wS,List.length_append,eval_append] using read_shiftRefs (S.gates++C.gates) wires xs
  have getSC (i : ℕ) : wC.getD (i+(S.gates.length+C.gates.length)) false = wires.getD i false := by
    simpa only [wC,wS,List.length_append,eval_append] using eval_getD_old (S.gates++C.gates) wires i
  by_cases hfa : wires.getD a false = true
  · by_cases hfb : wires.getD b false = true
    · by_cases hx : PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB
      · have hsy : PrimeModularGates.wordValueMod N YA + PrimeModularGates.wordValueMod N YB ≠ 0 := by
          intro hz
          have hv := compilePointAddition_finite_value f t a b xa xb ya yb a4 ones mi wires XA XB YA YB
            hf ht hxa hxb hya hyb hm hc hxar hxbr hyar hybr
          rw [hout] at hv
          simp only [hfa,hfb,hx,hz,decide_true,Bool.true_and,Bool.true_or,Bool.not_true,Bool.and_false,List.cons.injEq,Bool.true_eq_false,false_and] at hv
        have hneg : PrimeModularGates.wordValueMod N YA ≠
            W.negY (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N YB) := by
          intro he
          apply hsy
          apply eq_neg_iff_add_eq_zero.mp
          simpa only [negY,hW.1,hW.2.2,zero_mul,sub_zero] using he
        have hy := Y_eq_of_Y_ne (hA hfa).1 (hB hfb).1 hx hneg
        have hdflag : (eval S.gates wires).getD 4 false = true := by
          simpa only [hfa,hfb,hx,hsy,decide_true,decide_false,Bool.true_and,Bool.not_false] using h4
        have hd := compileDoublePoint_point_add W hW
          (f+(S.gates.length+C.gates.length)) (t+(S.gates.length+C.gates.length)) (4+C.gates.length)
          (shiftRefs xa (S.gates.length+C.gates.length)) (shiftRefs ya (S.gates.length+C.gates.length))
          (shiftRefs a4 (S.gates.length+C.gates.length)) (shiftRefs ones (S.gates.length+C.gates.length))
          (shiftRefs mi (S.gates.length+C.gates.length)) wC XA YA A4
          (by rw [getSC]; exact hf) (by rw [getSC]; exact ht)
          (by rw [readSC]; exact hxa) (by rw [readSC]; exact hya)
          (by rw [readSC]; exact ha4) (by rw [readSC]; exact ho) (by rw [readSC]; exact hm)
          hc hxar hyar ha4r hcoeff (hA hfa)
          (by dsimp only [wC]; rw [eval_getD_old]; exact hdflag)
          (by simpa only [← hx,← hy] using hneg)
        rw [hDEq] at hd
        have hpq : Point.some _ _ (hA hfa) = Point.some _ _ (hB hfb) := by
          simpa only [Point.some.injEq] using And.intro hx hy
        simp only [hfa,hfb,↓reduceIte,hdflag] at hcoords
        rcases hd with ⟨hD,hDsum⟩
        simp only [hcoords.1,hcoords.2,hfa,hfb,↓reduceDIte]
        exact ⟨hD,by simpa only [← hpq] using hDsum⟩
      · have hcflag : (eval S.gates wires).getD 7 false = true := by simpa only [hfa,hfb,hx,decide_false,Bool.true_and,Bool.not_false] using h7
        have hdflag : (eval S.gates wires).getD 4 false = false := by simpa only [hfa,hfb,hx,decide_false,Bool.true_and,Bool.false_and] using h4
        have hp := compileChordPoint_point_add W hW (f+S.gates.length) (t+S.gates.length) 7
          (shiftRefs xa S.gates.length) (shiftRefs xb S.gates.length)
          (shiftRefs ya S.gates.length) (shiftRefs yb S.gates.length)
          (shiftRefs ones S.gates.length) (shiftRefs mi S.gates.length) wS XA XB YA YB
          (by dsimp only [wS]; rw [eval_getD_old]; exact hf)
          (by dsimp only [wS]; rw [eval_getD_old]; exact ht)
          (by rw [read_shiftRefs]; exact hxa) (by rw [read_shiftRefs]; exact hxb)
          (by rw [read_shiftRefs]; exact hya) (by rw [read_shiftRefs]; exact hyb)
          (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm)
          hc hxar hxbr hyar hybr (hA hfa) (hB hfb) hcflag hx
        rw [hCEq] at hp
        simp only [hfa,hfb,↓reduceIte,Bool.false_eq_true,hdflag,Bool.false_eq_true] at hcoords
        simpa only [hcoords.1,hcoords.2,hfa,hfb,↓reduceDIte] using hp
    · simp only [hfa,hfb,↓reduceIte,Bool.false_eq_true,hxa,hya] at hcoords
      simp only [hcoords.1,hcoords.2,hfa,hfb,↓reduceDIte]
      exact ⟨hA hfa,rfl⟩
  · by_cases hfb : wires.getD b false = true
    · simp only [hfa,↓reduceIte,Bool.false_eq_true,hxb,hyb] at hcoords
      simp only [hcoords.1,hcoords.2,hfa,hfb,↓reduceDIte]
      exact ⟨hB hfb,rfl⟩
    · have hn := hflag.mp hout
      simp only [hfa,hfb,Bool.false_eq_true,↓reduceDIte,zero_add,ne_eq,not_true_eq_false] at hn

end TensorBoundaryBounds.BooleanNetlist
