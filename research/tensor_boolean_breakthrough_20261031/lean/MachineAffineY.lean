import MachineBooleanNetlist
import MachineModularSubtractionValue

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist

def compileAffineY (f t : ℕ) (lr xa xs ya mi : List ℕ) : CompiledWord :=
  let delta := compileModSub f t xa xs mi
  let product := compileMul (f+delta.gates.length) (t+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
  let offset := delta.gates.length+product.gates.length
  let result := compileModSub (f+offset) (t+offset)
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset)
  ⟨delta.gates ++ product.gates ++ result.gates, result.outputs⟩

theorem compileAffineY_value {width : ℕ} (f t N : ℕ) (lr xa xs ya mi : List ℕ)
    (wires : List Bool) (l XA XS YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hs : readOutputs wires xs = XS.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileAffineY f t lr xa xs ya mi) wires).value =
      (PrimeModularGates.modSubWord N
        (PrimeModularGates.modMulWords N l (PrimeModularGates.modSubWord N XA XS).value).value YA).value.val := by
  let delta := compileModSub f t xa xs mi
  let product := compileMul (f+delta.gates.length) (t+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
  let offset := delta.gates.length+product.gates.length
  have hd := compileModSub_matches_modSubWord f t N xa xs mi wires XA XS hf ht ha hs hm
  rw [runCompiled_value] at hd
  have hp := compileMul_value (f+delta.gates.length) (t+delta.gates.length) N
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs (eval delta.gates wires) l
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hl) (by rw [read_shiftRefs]; exact hm)
  rw [hd] at hp
  have hr := compileModSub_matches_modSubWord (f+offset) (t+offset) N
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset) (eval product.gates (eval delta.gates wires))
    (PrimeModularGates.modMulWords N l (PrimeModularGates.modSubWord N XA XS).value).value YA
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact hf)
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact ht) hp
    (by rw [show offset = delta.gates.length+product.gates.length from rfl,read_shiftRefs_two]; exact hy)
    (by rw [show offset = delta.gates.length+product.gates.length from rfl,read_shiftRefs_two]; exact hm)
  rw [runCompiled_value] at hr ⊢
  simpa only [compileAffineY,eval_append] using hr

theorem compileAffineY_field {width N : ℕ} [NeZero N] (f t : ℕ) (lr xa xs ya mi : List ℕ)
    (wires : List Bool) (l XA XS YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hs : readOutputs wires xs = XS.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (har : PrimeModularGates.wordNat XA < N) (hsr : PrimeModularGates.wordNat XS < N)
    (hyr : PrimeModularGates.wordNat YA < N) :
    (PrimeModularGates.decode (runCompiled (compileAffineY f t lr xa xs ya mi) wires).value : ZMod N) =
      PrimeModularGates.wordValueMod N l *
        (PrimeModularGates.wordValueMod N XA-PrimeModularGates.wordValueMod N XS) -
        PrimeModularGates.wordValueMod N YA := by
  rw [compileAffineY_value f t N lr xa xs ya mi wires l XA XS YA hf ht hl ha hs hy hm]
  change PrimeModularGates.wordValueMod N _ = _
  rw [PrimeModularGates.modSubWord_value _ YA hc
    (PrimeModularGates.modMulWords_reduced l _ (NeZero.pos N) hc hlr) hyr,
    PrimeModularGates.modMulWords_value l _ hc hlr,
    PrimeModularGates.modSubWord_value XA XS hc har hsr]

theorem compileAffineY_reduced {width N : ℕ} (f t : ℕ) (lr xa xs ya mi : List ℕ)
    (wires : List Bool) (l XA XS YA : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hl : readOutputs wires lr = l.val) (ha : readOutputs wires xa = XA.val)
    (hs : readOutputs wires xs = XS.val) (hy : readOutputs wires ya = YA.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hlr : PrimeModularGates.wordNat l < N)
    (hyr : PrimeModularGates.wordNat YA < N) :
    PrimeModularGates.decode (runCompiled (compileAffineY f t lr xa xs ya mi) wires).value < N := by
  rw [compileAffineY_value f t N lr xa xs ya mi wires l XA XS YA hf ht hl ha hs hy hm]
  exact PrimeModularGates.modSubWord_reduced _ YA hN hc
    (PrimeModularGates.modMulWords_reduced l _ hN hc hlr) hyr

theorem compileAffineY_lengths (f t : ℕ) (lr xa xs ya mi : List ℕ)
    (ha : xa.length = lr.length) (hs : xs.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length) :
    (compileAffineY f t lr xa xs ya mi).gates.length = 29*lr.length*lr.length+2*(24*lr.length+1) ∧
    (compileAffineY f t lr xa xs ya mi).outputs.length = lr.length := by
  let delta := compileModSub f t xa xs mi
  let product := compileMul (f+delta.gates.length) (t+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
  let offset := delta.gates.length+product.gates.length
  have hd := compileModSub_length f t xa xs mi (hs.trans ha.symm) (hm.trans ha.symm)
  have hdo := compileModSub_outputs_length f t xa xs mi (hs.trans ha.symm) (hm.trans ha.symm)
  have hp := compileMul_lengths (f+delta.gates.length) (t+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
    (by simp only [shiftRefs_length,hm])
  have hpl : product.outputs.length = lr.length := by simpa only [shiftRefs_length] using hp.2
  have hr := compileModSub_length (f+offset) (t+offset)
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,hy,hpl]) (by simp only [shiftRefs_length,hm,hpl])
  have hro := compileModSub_outputs_length (f+offset) (t+offset)
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,hy,hpl]) (by simp only [shiftRefs_length,hm,hpl])
  dsimp only [compileAffineY]
  rw [List.length_append,List.length_append,hr,hro,hp.1,hp.2,hd,hdo]
  simp only [shiftRefs_length,ha]
  constructor
  · ring
  · trivial

theorem compileAffineY_steps_le (f t : ℕ) (lr xa xs ya mi : List ℕ) (wires : List Bool)
    (ha : xa.length = lr.length) (hs : xs.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length) :
    let w := lr.length
    let g := 29*w*w+2*(24*w+1)
    (runCompiled (compileAffineY f t lr xa xs ya mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+w*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileAffineY f t lr xa xs ya mi) wires
  rw [(compileAffineY_lengths f t lr xa xs ya mi ha hs hy hm).1,
    (compileAffineY_lengths f t lr xa xs ya mi ha hs hy hm).2] at h
  exact h

theorem compileAffineY_valid (f t n : ℕ) (lr xa xs ya mi : List ℕ)
    (ha : xa.length = lr.length) (hs : xs.length = lr.length)
    (hy : ya.length = lr.length) (hm : mi.length = lr.length)
    (hf : f < n) (ht : t < n) (hl : ∀ i ∈ lr, i < n)
    (hxa : ∀ i ∈ xa, i < n) (hxs : ∀ i ∈ xs, i < n)
    (hya : ∀ i ∈ ya, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileAffineY f t lr xa xs ya mi).gates ∧
      ∀ i ∈ (compileAffineY f t lr xa xs ya mi).outputs,
        i < n+(compileAffineY f t lr xa xs ya mi).gates.length := by
  let delta := compileModSub f t xa xs mi
  let product := compileMul (f+delta.gates.length) (t+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
  let offset := delta.gates.length+product.gates.length
  let result := compileModSub (f+offset) (t+offset)
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset)
  have hd := compileModSub_valid f t n xa xs mi (hs.trans ha.symm) (hm.trans ha.symm)
    hf ht hxa hxs hmi
  have hp := compileMul_valid (f+delta.gates.length) (t+delta.gates.length) (n+delta.gates.length)
    (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
    (by simp only [shiftRefs_length,hm]) (by omega) (by omega)
    (shiftRefs_valid _ n _ hl) (shiftRefs_valid _ n _ hmi) hd.2
  have hpl : product.outputs.length = lr.length := by
    simpa only [shiftRefs_length] using
      (compileMul_lengths (f+delta.gates.length) (t+delta.gates.length)
        (shiftRefs lr delta.gates.length) (shiftRefs mi delta.gates.length) delta.outputs
        (by simp only [shiftRefs_length,hm])).2
  have hr := compileModSub_valid (f+offset) (t+offset) (n+offset)
    product.outputs (shiftRefs ya offset) (shiftRefs mi offset)
    (by simp only [shiftRefs_length,hy,hpl]) (by simp only [shiftRefs_length,hm,hpl])
    (by omega) (by omega)
    (by
      intro i hi
      have h : i < (n+delta.gates.length)+product.gates.length := hp.2 i hi
      simpa only [offset,Nat.add_assoc] using h)
    (shiftRefs_valid _ n _ hya) (shiftRefs_valid _ n _ hmi)
  have hv : WellFormed n (delta.gates ++ product.gates ++ result.gates) := by
    apply (wellFormed_append _ _ _).mpr
    refine ⟨(wellFormed_append _ _ _).mpr ⟨hd.1,hp.1⟩, ?_⟩
    simpa only [List.length_append,offset] using hr.1
  have ho : ∀ i ∈ result.outputs, i < n+(delta.gates ++ product.gates ++ result.gates).length := by
    intro i hi
    have h : i < (n+offset)+result.gates.length := hr.2 i hi
    rw [List.length_append,List.length_append]
    dsimp only [offset] at h
    omega
  simpa only [compileAffineY,delta,product,offset,result] using And.intro hv ho

end TensorBoundaryBounds.BooleanNetlist
