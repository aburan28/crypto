import MachineSelectedQuotient
import MachineModularSubtractionValue

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist

def compileChordSlope (f t select N : ℕ) (x1 x2 y1 y2 ones mi : List ℕ) : CompiledWord :=
  let num := compileModSub f t y1 y2 mi
  let den := compileModSub (f+num.gates.length) (t+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
  let offset := num.gates.length+den.gates.length
  let quotient := compileSelectedQuotient (f+offset) (t+offset) (select+offset) N
    (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones offset) (shiftRefs mi offset)
  ⟨num.gates ++ den.gates ++ quotient.gates,quotient.outputs⟩

theorem compileChordSlope_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t select : ℕ) (x1 x2 y1 y2 ones mi : List ℕ) (wires : List Bool)
    (X1 X2 Y1 Y2 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx1 : readOutputs wires x1 = X1.val) (hx2 : readOutputs wires x2 = X2.val)
    (hy1 : readOutputs wires y1 = Y1.val) (hy2 : readOutputs wires y2 = Y2.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hX1 : PrimeModularGates.wordNat X1 < N) (hX2 : PrimeModularGates.wordNat X2 < N)
    (hY1 : PrimeModularGates.wordNat Y1 < N) (hY2 : PrimeModularGates.wordNat Y2 < N)
    (hne : wires.getD select false = true → PrimeModularGates.wordValueMod N X1 ≠ PrimeModularGates.wordValueMod N X2) :
    (PrimeModularGates.decode (runCompiled (compileChordSlope f t select N x1 x2 y1 y2 ones mi) wires).value : ZMod N) =
      (PrimeModularGates.wordValueMod N Y1-PrimeModularGates.wordValueMod N Y2) /
      (if wires.getD select false then PrimeModularGates.wordValueMod N X1-PrimeModularGates.wordValueMod N X2 else 1) := by
  let num := compileModSub f t y1 y2 mi
  let den := compileModSub (f+num.gates.length) (t+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
  let offset := num.gates.length+den.gates.length
  have hn := compileModSub_matches_modSubWord f t N y1 y2 mi wires Y1 Y2 hf ht hy1 hy2 hm
  rw [runCompiled_value] at hn
  have hd := compileModSub_matches_modSubWord (f+num.gates.length) (t+num.gates.length) N
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
    (eval num.gates wires) X1 X2
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hx1) (by rw [read_shiftRefs]; exact hx2)
    (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hd
  have hq := compileSelectedQuotient_value (f+offset) (t+offset) (select+offset)
    (shiftRefs num.outputs den.gates.length) den.outputs (shiftRefs ones offset) (shiftRefs mi offset)
    (eval den.gates (eval num.gates wires))
    (PrimeModularGates.modSubWord N Y1 Y2).value (PrimeModularGates.modSubWord N X1 X2).value
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact hf)
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hn) hd
    (by rw [show offset = num.gates.length+den.gates.length from rfl,read_shiftRefs_two]; exact ho)
    (by rw [show offset = num.gates.length+den.gates.length from rfl,read_shiftRefs_two]; exact hm)
    hc (PrimeModularGates.modSubWord_reduced Y1 Y2 (NeZero.pos N) hc hY1 hY2)
    (PrimeModularGates.modSubWord_reduced X1 X2 (NeZero.pos N) hc hX1 hX2)
    (by
      intro hs
      have hs0 : wires.getD select false = true := by
        simpa only [offset,← Nat.add_assoc,eval_getD_old] using hs
      rw [PrimeModularGates.modSubWord_value X1 X2 hc hX1 hX2]
      exact sub_ne_zero.mpr (hne hs0))
  rw [runCompiled_value] at hq ⊢
  rw [PrimeModularGates.modSubWord_value Y1 Y2 hc hY1 hY2,
    PrimeModularGates.modSubWord_value X1 X2 hc hX1 hX2] at hq
  simpa only [compileChordSlope,eval_append,offset,← Nat.add_assoc,eval_getD_old] using hq

theorem compileChordSlope_affine_slope {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t select : ℕ) (x1 x2 y1 y2 ones mi : List ℕ) (wires : List Bool)
    (X1 X2 Y1 Y2 : PrimeModularGates.Word width) (W : WeierstrassCurve.Affine (ZMod N))
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx1 : readOutputs wires x1 = X1.val) (hx2 : readOutputs wires x2 = X2.val)
    (hy1 : readOutputs wires y1 = Y1.val) (hy2 : readOutputs wires y2 = Y2.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (hX1 : PrimeModularGates.wordNat X1 < N) (hX2 : PrimeModularGates.wordNat X2 < N)
    (hY1 : PrimeModularGates.wordNat Y1 < N) (hY2 : PrimeModularGates.wordNat Y2 < N)
    (hsel : wires.getD select false = true)
    (hne : PrimeModularGates.wordValueMod N X1 ≠ PrimeModularGates.wordValueMod N X2) :
    (PrimeModularGates.decode (runCompiled (compileChordSlope f t select N x1 x2 y1 y2 ones mi) wires).value : ZMod N) =
      W.slope (PrimeModularGates.wordValueMod N X1) (PrimeModularGates.wordValueMod N X2)
        (PrimeModularGates.wordValueMod N Y1) (PrimeModularGates.wordValueMod N Y2) := by
  have h := compileChordSlope_value f t select x1 x2 y1 y2 ones mi wires X1 X2 Y1 Y2
    hf ht hx1 hx2 hy1 hy2 ho hm hc hX1 hX2 hY1 hY2 (fun _ => hne)
  simpa only [hsel,ite_true,W.slope_of_X_ne hne] using h

theorem compileChordSlope_lengths (f t select N : ℕ) (x1 x2 y1 y2 ones mi : List ℕ)
    (hx2 : x2.length = x1.length) (hy1 : y1.length = x1.length) (hy2 : y2.length = x1.length)
    (ho : ones.length = x1.length) (hm : mi.length = x1.length) :
    (compileChordSlope f t select N x1 x2 y1 y2 ones mi).gates.length =
      2*(24*x1.length+1)+(3*x1.length+(58*x1.length*x1.length+3*x1.length)*Nat.size (N-2)+29*x1.length*x1.length) ∧
    (compileChordSlope f t select N x1 x2 y1 y2 ones mi).outputs.length = x1.length := by
  let num := compileModSub f t y1 y2 mi
  let den := compileModSub (f+num.gates.length) (t+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
  let offset := num.gates.length+den.gates.length
  have hnl : num.gates.length = 24*x1.length+1 := by
    simpa only [num,hy1] using compileModSub_length f t y1 y2 mi (by omega) (by omega)
  have hno : num.outputs.length = x1.length := by
    simpa only [num,hy1] using compileModSub_outputs_length f t y1 y2 mi (by omega) (by omega)
  have hdl : den.gates.length = 24*x1.length+1 := by
    simpa only [den,shiftRefs_length] using compileModSub_length (f+num.gates.length) (t+num.gates.length)
      (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
      (by simp [hx2]) (by simp [hm])
  have hdo : den.outputs.length = x1.length := by
    simpa only [den,shiftRefs_length] using compileModSub_outputs_length (f+num.gates.length) (t+num.gates.length)
      (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
      (by simp [hx2]) (by simp [hm])
  have hq := compileSelectedQuotient_lengths (f+offset) (t+offset) (select+offset) N
    (shiftRefs num.outputs den.gates.length) den.outputs (shiftRefs ones offset) (shiftRefs mi offset)
    (by simp [hdo,hno]) (by simp [ho,hno]) (by simp [hm,hno])
  simp only [compileChordSlope,List.length_append]
  change num.gates.length+den.gates.length+_ = _ ∧ _ = _
  rw [hq.1,hq.2]
  simp only [shiftRefs_length,hno,hnl,hdl]
  constructor
  · ring
  · trivial

theorem compileChordSlope_steps_le (f t select N : ℕ) (x1 x2 y1 y2 ones mi : List ℕ)
    (wires : List Bool) (hx2 : x2.length = x1.length)
    (hy1 : y1.length = x1.length) (hy2 : y2.length = x1.length)
    (ho : ones.length = x1.length) (hm : mi.length = x1.length) :
    let g := 2*(24*x1.length+1)+(3*x1.length+(58*x1.length*x1.length+3*x1.length)*Nat.size (N-2)+29*x1.length*x1.length)
    (runCompiled (compileChordSlope f t select N x1 x2 y1 y2 ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+x1.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileChordSlope f t select N x1 x2 y1 y2 ones mi) wires
  rw [(compileChordSlope_lengths f t select N x1 x2 y1 y2 ones mi hx2 hy1 hy2 ho hm).1,
    (compileChordSlope_lengths f t select N x1 x2 y1 y2 ones mi hx2 hy1 hy2 ho hm).2] at h
  exact h

theorem compileChordSlope_valid (f t select N n : ℕ) (x1 x2 y1 y2 ones mi : List ℕ)
    (hxl : x2.length = x1.length) (hyl : y1.length = x1.length) (hy2l : y2.length = x1.length)
    (hol : ones.length = x1.length) (hml : mi.length = x1.length)
    (hf : f < n) (ht : t < n) (hs : select < n)
    (hx1 : ∀ i ∈ x1, i < n) (hx2 : ∀ i ∈ x2, i < n)
    (hy1 : ∀ i ∈ y1, i < n) (hy2 : ∀ i ∈ y2, i < n)
    (ho : ∀ i ∈ ones, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileChordSlope f t select N x1 x2 y1 y2 ones mi).gates ∧
      ∀ i ∈ (compileChordSlope f t select N x1 x2 y1 y2 ones mi).outputs,
        i < n+(compileChordSlope f t select N x1 x2 y1 y2 ones mi).gates.length := by
  let num := compileModSub f t y1 y2 mi
  let den := compileModSub (f+num.gates.length) (t+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
  let offset := num.gates.length+den.gates.length
  have hn := compileModSub_valid f t n y1 y2 mi (by omega) (by omega) hf ht hy1 hy2 hm
  have hd := compileModSub_valid (f+num.gates.length) (t+num.gates.length) (n+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
    (by simp [hxl]) (by simp [hml]) (by omega) (by omega)
    (shiftRefs_valid x1 n _ hx1) (shiftRefs_valid x2 n _ hx2) (shiftRefs_valid mi n _ hm)
  have hno : num.outputs.length = x1.length := by
    simpa only [num,hyl] using compileModSub_outputs_length f t y1 y2 mi (by omega) (by omega)
  have hdo : den.outputs.length = x1.length := by
    simpa only [den,shiftRefs_length] using compileModSub_outputs_length (f+num.gates.length) (t+num.gates.length)
      (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
      (by simp [hxl]) (by simp [hml])
  have hq := compileSelectedQuotient_valid (f+offset) (t+offset) (select+offset) N (n+offset)
    (shiftRefs num.outputs den.gates.length) den.outputs (shiftRefs ones offset) (shiftRefs mi offset)
    (by simp [hdo,hno]) (by simp [hol,hno]) (by simp [hml,hno])
    (by omega) (by omega) (by omega)
    (by simpa only [offset,Nat.add_assoc] using shiftRefs_valid num.outputs (n+num.gates.length) den.gates.length hn.2)
    (by simpa only [offset,Nat.add_assoc] using hd.2)
    (shiftRefs_valid ones n _ ho) (shiftRefs_valid mi n _ hm)
  let quotient := compileSelectedQuotient (f+offset) (t+offset) (select+offset) N
    (shiftRefs num.outputs den.gates.length) den.outputs (shiftRefs ones offset) (shiftRefs mi offset)
  change WellFormed n ((num.gates++den.gates)++quotient.gates) ∧
    ∀ i ∈ quotient.outputs, i < n+((num.gates++den.gates)++quotient.gates).length
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨(wellFormed_append _ _ _).mpr ⟨hn.1,hd.1⟩,
      by simpa only [List.length_append] using hq.1⟩
  · intro i h
    have hb : i < (n+offset)+quotient.gates.length := hq.2 i h
    rw [List.length_append,List.length_append]
    dsimp only [offset] at hb
    omega

theorem compileChordSlope_reduced {width : ℕ} (f t select N : ℕ)
    (x1 x2 y1 y2 ones mi : List ℕ) (wires : List Bool)
    (Y1 Y2 : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hy1 : readOutputs wires y1 = Y1.val) (hy2 : readOutputs wires y2 = Y2.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width)
    (hY1 : PrimeModularGates.wordNat Y1 < N) (hY2 : PrimeModularGates.wordNat Y2 < N) :
    PrimeModularGates.decode (runCompiled (compileChordSlope f t select N x1 x2 y1 y2 ones mi) wires).value < N := by
  let num := compileModSub f t y1 y2 mi
  let den := compileModSub (f+num.gates.length) (t+num.gates.length)
    (shiftRefs x1 num.gates.length) (shiftRefs x2 num.gates.length) (shiftRefs mi num.gates.length)
  let offset := num.gates.length+den.gates.length
  have hn := compileModSub_matches_modSubWord f t N y1 y2 mi wires Y1 Y2 hf ht hy1 hy2 hm
  rw [runCompiled_value] at hn
  have hq := compileSelectedQuotient_reduced (f+offset) (t+offset) (select+offset) N
    (shiftRefs num.outputs den.gates.length) den.outputs (shiftRefs ones offset) (shiftRefs mi offset)
    (eval den.gates (eval num.gates wires)) (PrimeModularGates.modSubWord N Y1 Y2).value
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact hf)
    (by simp only [offset,← Nat.add_assoc,eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hn)
    (by rw [show offset = num.gates.length+den.gates.length from rfl,read_shiftRefs_two]; exact hm)
    hN hc (PrimeModularGates.modSubWord_reduced Y1 Y2 hN hc hY1 hY2)
  rw [runCompiled_value] at hq ⊢
  simpa only [compileChordSlope,eval_append] using hq

end TensorBoundaryBounds.BooleanNetlist
