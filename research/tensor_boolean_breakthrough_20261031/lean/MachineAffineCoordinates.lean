import MachineAffineX
import MachineAffineY
import ECDLP.L30_Step

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

theorem readOutputs_pair (wires : List Bool) (a b : List ℕ) (u v : List Bool)
    (ha : readOutputs wires a = u) (hb : readOutputs wires b = v) (r : Fin 2) :
    readOutputs wires ((![a,b] : Fin 2 → List ℕ) r) = (![u,v] : Fin 2 → List Bool) r := by
  fin_cases r
  · exact ha
  · exact hb

def compileAffineCoordinates (f t : ℕ) (lr xa xb ya mi : List ℕ) : CompiledRows 2 :=
  let x := compileAffineX f t lr xa xb mi
  let y := compileAffineY (f+x.gates.length) (t+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
  ⟨x.gates ++ y.gates, ![shiftRefs x.outputs y.gates.length,y.outputs]⟩

theorem compileAffineCoordinates_value {width : ℕ} (f t N : ℕ) (lr xa xb ya mi : List ℕ)
    (wires : List Bool) (l XA XB YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hb : readOutputs wires xb = XB.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r : Fin 2) :
    let X := (PrimeModularGates.modSubWord N
      (PrimeModularGates.modSubWord N (PrimeModularGates.modMulWords N l l).value XA).value XB).value
    let Y := (PrimeModularGates.modSubWord N
      (PrimeModularGates.modMulWords N l (PrimeModularGates.modSubWord N XA X).value).value YA).value
    readOutputs (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
      ((compileAffineCoordinates f t lr xa xb ya mi).outputs r) = (![X.val,Y.val] : Fin 2 → List Bool) r := by
  let x := compileAffineX f t lr xa xb mi
  let X := (PrimeModularGates.modSubWord N
    (PrimeModularGates.modSubWord N (PrimeModularGates.modMulWords N l l).value XA).value XB).value
  have hx := compileAffineX_value f t N lr xa xb mi wires l XA XB hf ht hl ha hb hm
  rw [runCompiled_value] at hx
  have hy' := compileAffineY_value (f+x.gates.length) (t+x.gates.length) N
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length) (eval x.gates wires) l XA X YA
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hl) (by rw [read_shiftRefs]; exact ha)
    hx (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hy'
  let y := compileAffineY (f+x.gates.length) (t+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
  have hx' := read_shiftRefs y.gates (eval x.gates wires) x.outputs
  rw [hx] at hx'
  have hv := readOutputs_pair (eval y.gates (eval x.gates wires))
    (shiftRefs x.outputs y.gates.length) y.outputs _ _ hx' hy' r
  simpa only [compileAffineCoordinates,eval_append,x,y,X] using hv

theorem compileAffineCoordinates_field {width N : ℕ} [NeZero N] (f t : ℕ) (lr xa xb ya mi : List ℕ)
    (wires : List Bool) (l XA XB YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hb : readOutputs wires xb = XB.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N) :
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
        ((compileAffineCoordinates f t lr xa xb ya mi).outputs r)) : ZMod N)
    out 0 = PrimeModularGates.wordValueMod N l * PrimeModularGates.wordValueMod N l -
        PrimeModularGates.wordValueMod N XA - PrimeModularGates.wordValueMod N XB ∧
      out 1 = PrimeModularGates.wordValueMod N l * (PrimeModularGates.wordValueMod N XA-out 0) -
        PrimeModularGates.wordValueMod N YA := by
  have hv := compileAffineCoordinates_value f t N lr xa xb ya mi wires l XA XB YA hf ht hl ha hb hy hm
  have hs := PrimeModularGates.modMulWords_reduced l l (NeZero.pos N) hc hlr
  have hd := PrimeModularGates.modSubWord_reduced _ XA (NeZero.pos N) hc hs har
  have hx := PrimeModularGates.modSubWord_reduced _ XB (NeZero.pos N) hc hd hbr
  dsimp only
  constructor
  · rw [hv 0]
    change PrimeModularGates.wordValueMod N _ = _
    rw [PrimeModularGates.modSubWord_value _ XB hc hd hbr,
      PrimeModularGates.modSubWord_value _ XA hc hs har,
      PrimeModularGates.modMulWords_value l l hc hlr]
  · rw [hv 1,hv 0]
    simp only [Matrix.cons_val_zero,Matrix.cons_val_one]
    change PrimeModularGates.wordValueMod N _ = _
    rw [PrimeModularGates.modSubWord_value _ YA hc
      (PrimeModularGates.modMulWords_reduced l _ (NeZero.pos N) hc hlr) hyr,
      PrimeModularGates.modMulWords_value l _ hc hlr,
      PrimeModularGates.modSubWord_value XA _ hc har hx]
    simp only [PrimeModularGates.wordValueMod,PrimeModularGates.wordNat]

theorem compileAffineCoordinates_point_add_nonvertical {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t : ℕ) (lr xa xb ya mi : List ℕ) (wires : List Bool)
    (l XA XB YA : PrimeModularGates.Word width) (yB : ZMod N)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hb : readOutputs wires xb = XB.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N)
    (hA : W.Nonsingular (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N YA))
    (hB : W.Nonsingular (PrimeModularGates.wordValueMod N XB) yB)
    (hnv : ¬(PrimeModularGates.wordValueMod N XA = PrimeModularGates.wordValueMod N XB ∧
      PrimeModularGates.wordValueMod N YA = W.negY (PrimeModularGates.wordValueMod N XB) yB))
    (hsl : PrimeModularGates.wordValueMod N l = W.slope
      (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N XB)
      (PrimeModularGates.wordValueMod N YA) yB) :
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
        ((compileAffineCoordinates f t lr xa xb ya mi).outputs r)) : ZMod N)
    ∃ hS : W.Nonsingular (out 0) (out 1),
      Point.some (out 0) (out 1) hS = Point.some _ _ hA + Point.some _ _ hB := by
  let out := fun r => (PrimeModularGates.decode
    (readOutputs (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
      ((compileAffineCoordinates f t lr xa xb ya mi).outputs r)) : ZMod N)
  have hxy := compileAffineCoordinates_field f t lr xa xb ya mi wires l XA XB YA
    hf ht hl ha hb hy hm hc hlr har hbr hyr
  have hx : out 0 = PrimeModularGates.wordValueMod N l * PrimeModularGates.wordValueMod N l -
      PrimeModularGates.wordValueMod N XA - PrimeModularGates.wordValueMod N XB := hxy.1
  have hy' : out 1 = PrimeModularGates.wordValueMod N l *
      (PrimeModularGates.wordValueMod N XA-out 0) - PrimeModularGates.wordValueMod N YA := hxy.2
  have hxadd : out 0 = W.addX (PrimeModularGates.wordValueMod N XA)
      (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N l) := by
    rw [hx, addX, hW.1, hW.2.1]
    ring
  have hyadd : out 1 = W.addY (PrimeModularGates.wordValueMod N XA)
      (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N YA)
      (PrimeModularGates.wordValueMod N l) := by
    rw [hy', hx, addY, negY, negAddY, addX, hW.1, hW.2.1, hW.2.2]
    ring
  change ∃ hS : W.Nonsingular (out 0) (out 1),
    Point.some (out 0) (out 1) hS = Point.some _ _ hA + Point.some _ _ hB
  rw [hxadd, hyadd, hsl]
  exact ⟨nonsingular_add hA hB hnv, (Point.add_some hnv).symm⟩

theorem compileAffineCoordinates_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t : ℕ) (lr xa xb ya mi : List ℕ) (wires : List Bool)
    (l XA XB YA : PrimeModularGates.Word width) (yB : ZMod N)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hb : readOutputs wires xb = XB.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N)
    (hA : W.Nonsingular (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N YA))
    (hB : W.Nonsingular (PrimeModularGates.wordValueMod N XB) yB)
    (hne : PrimeModularGates.wordValueMod N XA ≠ PrimeModularGates.wordValueMod N XB)
    (hsl : PrimeModularGates.wordValueMod N l = W.slope
      (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N XB)
      (PrimeModularGates.wordValueMod N YA) yB) :
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
        ((compileAffineCoordinates f t lr xa xb ya mi).outputs r)) : ZMod N)
    ∃ hS : W.Nonsingular (out 0) (out 1),
      Point.some (out 0) (out 1) hS = Point.some _ _ hA + Point.some _ _ hB := by
  exact compileAffineCoordinates_point_add_nonvertical W hW f t lr xa xb ya mi wires
    l XA XB YA yB hf ht hl ha hb hy hm hc hlr har hbr hyr hA hB
    (fun h => hne h.1) hsl

theorem compileAffineCoordinates_lengths (f t : ℕ) (lr xa xb ya mi : List ℕ)
    (ha : xa.length = lr.length) (hb : xb.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length) :
    (compileAffineCoordinates f t lr xa xb ya mi).gates.length = 58*lr.length*lr.length+96*lr.length+4 ∧
      ∀ r, ((compileAffineCoordinates f t lr xa xb ya mi).outputs r).length = lr.length := by
  let x := compileAffineX f t lr xa xb mi
  let y := compileAffineY (f+x.gates.length) (t+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
  have hx := compileAffineX_lengths f t lr xa xb mi ha hb hm
  have hy' := compileAffineY_lengths (f+x.gates.length) (t+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
    (by simp only [shiftRefs_length,ha]) (by simpa only [shiftRefs_length] using hx.2)
    (by simp only [shiftRefs_length,hy]) (by simp only [shiftRefs_length,hm])
  have hxl : x.outputs.length = lr.length := hx.2
  have hyl : y.outputs.length = lr.length := by simpa only [shiftRefs_length] using hy'.2
  have hg : (x.gates ++ y.gates).length = 58*lr.length*lr.length+96*lr.length+4 := by
    rw [List.length_append,hx.1,hy'.1,shiftRefs_length]
    ring
  have ho : ∀ r : Fin 2,
      ((![shiftRefs x.outputs y.gates.length,y.outputs] : Fin 2 → List ℕ) r).length = lr.length := by
    simp only [Fin.forall_fin_two,Matrix.cons_val_zero,Matrix.cons_val_one,shiftRefs_length,hxl,hyl,and_self]
  simpa only [compileAffineCoordinates,x,y] using And.intro hg ho

theorem compileAffineCoordinates_steps_le (f t : ℕ) (lr xa xb ya mi : List ℕ) (wires : List Bool)
    (ha : xa.length = lr.length) (hb : xb.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length) :
    let w := lr.length
    let g := 58*w*w+96*w+4
    (runCompiled (flattenRows (compileAffineCoordinates f t lr xa xb ya mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(2*w)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileAffineCoordinates f t lr xa xb ya mi)) wires
  rw [flattenRows_outputs_length _ _ (compileAffineCoordinates_lengths f t lr xa xb ya mi ha hb hy hm).2] at h
  simpa only [flattenRows,(compileAffineCoordinates_lengths f t lr xa xb ya mi ha hb hy hm).1] using h

theorem compileAffineCoordinates_valid (f t n : ℕ) (lr xa xb ya mi : List ℕ)
    (ha : xa.length = lr.length) (hb : xb.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length)
    (hf : f < n) (ht : t < n) (hl : ∀ i ∈ lr, i < n)
    (hxa : ∀ i ∈ xa, i < n) (hxb : ∀ i ∈ xb, i < n)
    (hya : ∀ i ∈ ya, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileAffineCoordinates f t lr xa xb ya mi).gates ∧
      ∀ r, ∀ i ∈ (compileAffineCoordinates f t lr xa xb ya mi).outputs r,
        i < n+(compileAffineCoordinates f t lr xa xb ya mi).gates.length := by
  let x := compileAffineX f t lr xa xb mi
  let y := compileAffineY (f+x.gates.length) (t+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
  have hx := compileAffineX_valid f t n lr xa xb mi ha hb hm hf ht hl hxa hxb hmi
  have hxl := (compileAffineX_lengths f t lr xa xb mi ha hb hm).2
  have hy' := compileAffineY_valid (f+x.gates.length) (t+x.gates.length) (n+x.gates.length)
    (shiftRefs lr x.gates.length) (shiftRefs xa x.gates.length) x.outputs
    (shiftRefs ya x.gates.length) (shiftRefs mi x.gates.length)
    (by simp only [shiftRefs_length,ha]) (by simpa only [shiftRefs_length] using hxl)
    (by simp only [shiftRefs_length,hy]) (by simp only [shiftRefs_length,hm])
    (by omega) (by omega) (shiftRefs_valid _ n _ hl) (shiftRefs_valid _ n _ hxa)
    hx.2 (shiftRefs_valid _ n _ hya) (shiftRefs_valid _ n _ hmi)
  have hv : WellFormed n (x.gates ++ y.gates) := (wellFormed_append _ _ _).mpr ⟨hx.1,hy'.1⟩
  have ho : ∀ r : Fin 2, ∀ i ∈ ((![shiftRefs x.outputs y.gates.length,y.outputs] : Fin 2 → List ℕ) r),
      i < n+(x.gates ++ y.gates).length := by
    rw [Fin.forall_fin_two]
    constructor
    · simpa only [Matrix.cons_val_zero,List.length_append,Nat.add_assoc] using
        shiftRefs_valid x.outputs (n+x.gates.length) y.gates.length hx.2
    · simpa only [Matrix.cons_val_one,Matrix.cons_val_zero,List.length_append,Nat.add_assoc,y] using hy'.2
  simpa only [compileAffineCoordinates,x,y] using And.intro hv ho

theorem compileAffineCoordinates_reduced {width N : ℕ} (f t : ℕ) (lr xa xb ya mi : List ℕ)
    (wires : List Bool) (l XA XB YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hb : readOutputs wires xb = XB.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N) (r : Fin 2) :
    PrimeModularGates.decode (readOutputs
      (eval (compileAffineCoordinates f t lr xa xb ya mi).gates wires)
      ((compileAffineCoordinates f t lr xa xb ya mi).outputs r)) < N := by
  rw [compileAffineCoordinates_value f t N lr xa xb ya mi wires l XA XB YA hf ht hl ha hb hy hm r]
  have hs := PrimeModularGates.modMulWords_reduced l l hN hc hlr
  have hd := PrimeModularGates.modSubWord_reduced _ XA hN hc hs har
  have hx := PrimeModularGates.modSubWord_reduced _ XB hN hc hd hbr
  fin_cases r
  · exact hx
  · exact PrimeModularGates.modSubWord_reduced _ YA hN hc
      (PrimeModularGates.modMulWords_reduced l _ hN hc hlr) hyr

end TensorBoundaryBounds.BooleanNetlist
