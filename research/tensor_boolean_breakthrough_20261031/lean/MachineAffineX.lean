import MachineBooleanNetlist
import MachineModularSubtractionValue

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist

def compileAffineX (f t : ℕ) (lr x1 x2 mi : List ℕ) : CompiledWord :=
  let sq := compileMul f t lr mi lr
  let left := compileModSub (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
  let offset := sq.gates.length+left.gates.length
  let right := compileModSub (f+offset) (t+offset)
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset)
  ⟨sq.gates ++ left.gates ++ right.gates, right.outputs⟩

theorem compileAffineX_value {width : ℕ} (f t N : ℕ) (lr x1 x2 mi : List ℕ)
    (wires : List Bool) (l X1 X2 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (hx1 : readOutputs wires x1 = X1.val)
    (hx2 : readOutputs wires x2 = X2.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileAffineX f t lr x1 x2 mi) wires).value =
      (PrimeModularGates.modSubWord N
        (PrimeModularGates.modSubWord N (PrimeModularGates.modMulWords N l l).value X1).value X2).value.val := by
  let sq := compileMul f t lr mi lr
  let left := compileModSub (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
  let offset := sq.gates.length+left.gates.length
  have hs := compileMul_value f t N lr mi lr wires l hf ht hl hm
  rw [hl] at hs
  have ha := compileModSub_matches_modSubWord (f+sq.gates.length) (t+sq.gates.length) N
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length) (eval sq.gates wires)
    (PrimeModularGates.modMulWords N l l).value X1
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    hs (by rw [read_shiftRefs]; exact hx1) (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at ha
  have hb := compileModSub_matches_modSubWord (f+offset) (t+offset) N
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset) (eval left.gates (eval sq.gates wires))
    (PrimeModularGates.modSubWord N (PrimeModularGates.modMulWords N l l).value X1).value X2
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact hf)
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact ht)
    ha (by rw [show offset = sq.gates.length+left.gates.length from rfl,read_shiftRefs_two]; exact hx2)
    (by rw [show offset = sq.gates.length+left.gates.length from rfl,read_shiftRefs_two]; exact hm)
  rw [runCompiled_value] at hb ⊢
  simpa only [compileAffineX,eval_append] using hb

theorem compileAffineX_field {width N : ℕ} [NeZero N] (f t : ℕ) (lr x1 x2 mi : List ℕ)
    (wires : List Bool) (l X1 X2 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (hx1 : readOutputs wires x1 = X1.val)
    (hx2 : readOutputs wires x2 = X2.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (h1r : PrimeModularGates.wordNat X1 < N) (h2r : PrimeModularGates.wordNat X2 < N) :
    (PrimeModularGates.decode (runCompiled (compileAffineX f t lr x1 x2 mi) wires).value : ZMod N) =
      PrimeModularGates.wordValueMod N l * PrimeModularGates.wordValueMod N l -
        PrimeModularGates.wordValueMod N X1 - PrimeModularGates.wordValueMod N X2 := by
  rw [compileAffineX_value f t N lr x1 x2 mi wires l X1 X2 hf ht hl hx1 hx2 hm]
  change PrimeModularGates.wordValueMod N _ = _
  have hs := PrimeModularGates.modMulWords_reduced l l (NeZero.pos N) hc hlr
  have ha := PrimeModularGates.modSubWord_reduced _ X1 (NeZero.pos N) hc hs h1r
  rw [PrimeModularGates.modSubWord_value _ X2 hc ha h2r,
    PrimeModularGates.modSubWord_value _ X1 hc hs h1r,
    PrimeModularGates.modMulWords_value l l hc hlr]

theorem compileAffineX_reduced {width N : ℕ} (f t : ℕ) (lr x1 x2 mi : List ℕ)
    (wires : List Bool) (l X1 X2 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (hx1 : readOutputs wires x1 = X1.val)
    (hx2 : readOutputs wires x2 = X2.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (h1r : PrimeModularGates.wordNat X1 < N) (h2r : PrimeModularGates.wordNat X2 < N) :
    PrimeModularGates.decode (runCompiled (compileAffineX f t lr x1 x2 mi) wires).value < N := by
  rw [compileAffineX_value f t N lr x1 x2 mi wires l X1 X2 hf ht hl hx1 hx2 hm]
  exact PrimeModularGates.modSubWord_reduced _ X2 hN hc
    (PrimeModularGates.modSubWord_reduced _ X1 hN hc
      (PrimeModularGates.modMulWords_reduced l l hN hc hlr) h1r) h2r

theorem compileAffineX_lengths (f t : ℕ) (lr x1 x2 mi : List ℕ)
    (h1 : x1.length = lr.length) (h2 : x2.length = lr.length) (hm : mi.length = lr.length) :
    (compileAffineX f t lr x1 x2 mi).gates.length = 29*lr.length*lr.length+2*(24*lr.length+1) ∧
    (compileAffineX f t lr x1 x2 mi).outputs.length = lr.length := by
  let sq := compileMul f t lr mi lr
  let left := compileModSub (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
  let offset := sq.gates.length+left.gates.length
  have hs := compileMul_lengths f t lr mi lr hm
  have ha := compileModSub_length (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
    (by simpa only [shiftRefs_length,h1] using hs.2.symm)
    (by simpa only [shiftRefs_length,hm] using hs.2.symm)
  have hao := compileModSub_outputs_length (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
    (by simpa only [shiftRefs_length,h1] using hs.2.symm)
    (by simpa only [shiftRefs_length,hm] using hs.2.symm)
  have hal : left.outputs.length = lr.length := hao.trans hs.2
  have hb := compileModSub_length (f+offset) (t+offset)
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,h2,hal]) (by simp only [shiftRefs_length,hm,hal])
  have hbo := compileModSub_outputs_length (f+offset) (t+offset)
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,h2,hal]) (by simp only [shiftRefs_length,hm,hal])
  dsimp only [compileAffineX]
  rw [List.length_append,List.length_append,hb,hbo,ha,hao,hs.1,hs.2]
  constructor
  · ring
  · rfl

theorem compileAffineX_steps_le (f t : ℕ) (lr x1 x2 mi : List ℕ) (wires : List Bool)
    (h1 : x1.length = lr.length) (h2 : x2.length = lr.length) (hm : mi.length = lr.length) :
    let w := lr.length
    let g := 29*w*w+2*(24*w+1)
    (runCompiled (compileAffineX f t lr x1 x2 mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+w*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileAffineX f t lr x1 x2 mi) wires
  rw [(compileAffineX_lengths f t lr x1 x2 mi h1 h2 hm).1,
    (compileAffineX_lengths f t lr x1 x2 mi h1 h2 hm).2] at h
  exact h

theorem compileAffineX_valid (f t n : ℕ) (lr x1 x2 mi : List ℕ)
    (h1 : x1.length = lr.length) (h2 : x2.length = lr.length) (hm : mi.length = lr.length)
    (hf : f < n) (ht : t < n) (hl : ∀ i ∈ lr, i < n)
    (hx1 : ∀ i ∈ x1, i < n) (hx2 : ∀ i ∈ x2, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileAffineX f t lr x1 x2 mi).gates ∧
      ∀ i ∈ (compileAffineX f t lr x1 x2 mi).outputs,
        i < n+(compileAffineX f t lr x1 x2 mi).gates.length := by
  let sq := compileMul f t lr mi lr
  let left := compileModSub (f+sq.gates.length) (t+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
  let offset := sq.gates.length+left.gates.length
  let right := compileModSub (f+offset) (t+offset)
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset)
  have hs := compileMul_valid f t n lr mi lr hm hf ht hl hmi hl
  have hsl := (compileMul_lengths f t lr mi lr hm).2
  have ha := compileModSub_valid (f+sq.gates.length) (t+sq.gates.length) (n+sq.gates.length)
    sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
    (by simpa only [shiftRefs_length,h1] using hsl.symm)
    (by simpa only [shiftRefs_length,hm] using hsl.symm)
    (by omega) (by omega) hs.2 (shiftRefs_valid _ n _ hx1) (shiftRefs_valid _ n _ hmi)
  have hal : left.outputs.length = lr.length :=
    (compileModSub_outputs_length (f+sq.gates.length) (t+sq.gates.length)
      sq.outputs (shiftRefs x1 sq.gates.length) (shiftRefs mi sq.gates.length)
      (by simpa only [shiftRefs_length,h1] using hsl.symm)
      (by simpa only [shiftRefs_length,hm] using hsl.symm)).trans hsl
  have hb := compileModSub_valid (f+offset) (t+offset) (n+offset)
    left.outputs (shiftRefs x2 offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,h2,hal]) (by simp only [shiftRefs_length,hm,hal])
    (by omega) (by omega)
    (by
      intro i hi
      have h : i < (n+sq.gates.length)+left.gates.length := ha.2 i hi
      simpa only [offset,Nat.add_assoc] using h)
    (shiftRefs_valid _ n _ hx2) (shiftRefs_valid _ n _ hmi)
  have hv : WellFormed n (sq.gates ++ left.gates ++ right.gates) := by
    apply (wellFormed_append _ _ _).mpr
    refine ⟨(wellFormed_append _ _ _).mpr ⟨hs.1,ha.1⟩, ?_⟩
    simpa only [List.length_append,offset] using hb.1
  have ho : ∀ i ∈ right.outputs, i < n+(sq.gates ++ left.gates ++ right.gates).length := by
    intro i hi
    have h : i < (n+offset)+right.gates.length := hb.2 i hi
    rw [List.length_append,List.length_append]
    dsimp only [offset] at h
    omega
  simpa only [compileAffineX,sq,left,offset,right] using And.intro hv ho

end TensorBoundaryBounds.BooleanNetlist
