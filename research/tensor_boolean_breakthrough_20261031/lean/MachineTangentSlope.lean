import MachineTangentNumerator
import MachineSelectedQuotient
import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point

/-! Compiled finite nonvertical doubling contracts. Generic upstream candidates.
Costs concern the existing list evaluator; infinity and vertical cases remain open. -/

namespace TensorBoundaryBounds.BooleanNetlist

def compileTangentSlope (f t select N : ℕ) (xs ys a4 ones mi : List ℕ) : CompiledWord :=
  let num := compileTangentNumerator f t xs a4 mi
  let den := compileModAdd (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length)
  let firstTwo := num.gates ++ den.gates
  let quotient := compileSelectedQuotient (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length)
  ⟨firstTwo ++ quotient.gates, quotient.outputs⟩

theorem compileTangentSlope_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t select : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (x y A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ha : readOutputs wires a4 = A.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) (har : PrimeModularGates.wordNat A < N)
    (hnz : wires.getD select false = true → 2*PrimeModularGates.wordValueMod N y ≠ 0) :
    (PrimeModularGates.decode (runCompiled (compileTangentSlope f t select N xs ys a4 ones mi) wires).value : ZMod N) =
      (3*(PrimeModularGates.wordValueMod N x)^2+PrimeModularGates.wordValueMod N A) /
        (if wires.getD select false then 2*PrimeModularGates.wordValueMod N y else 1) := by
  let s := (PrimeModularGates.modMulWords N x x).value
  let d := (PrimeModularGates.modAddWord N s s).value
  let q := (PrimeModularGates.modAddWord N d s).value
  let M := (PrimeModularGates.modAddWord N q A).value
  let D := (PrimeModularGates.modAddWord N y y).value
  let num := compileTangentNumerator f t xs a4 mi
  let den := compileModAdd (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length)
  let firstTwo := num.gates ++ den.gates
  have hn : (runCompiled num wires).value = M.val :=
    compileTangentNumerator_value f t N xs a4 mi wires x A hf ht hx ha hm
  have hmr := compileTangentNumerator_reduced f t N xs a4 mi wires x A hf ht hx ha hm
    (NeZero.pos N) hc hxr har
  change PrimeModularGates.decode (runCompiled num wires).value < N at hmr
  rw [hn] at hmr
  have hmf := compileTangentNumerator_field f t xs a4 mi wires x A hf ht hx ha hm hc hxr har
  change (PrimeModularGates.decode (runCompiled num wires).value : ZMod N) = _ at hmf
  rw [hn] at hmf
  have hdf : PrimeModularGates.wordValueMod N D = 2*PrimeModularGates.wordValueMod N y := by
    rw [show D = (PrimeModularGates.modAddWord N y y).value from rfl,
      PrimeModularGates.modAddWord_field y y hc hyr hyr]
    ring
  have hdr := PrimeModularGates.modAddWord_nat_lt y y (NeZero.pos N) hc hyr hyr
  have hd := compileModAdd_zip_value (f+num.gates.length) (t+num.gates.length) N
    (shiftRefs ys num.gates.length) (shiftRefs ys num.gates.length) (shiftRefs mi num.gates.length)
    (eval num.gates wires) y y
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hy)
    (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hd hn
  have hmn : readOutputs (eval firstTwo wires) (shiftRefs num.outputs den.gates.length) = M.val := by
    rw [show firstTwo = num.gates ++ den.gates from rfl,eval_append,read_shiftRefs]
    exact hn
  have hdn : readOutputs (eval firstTwo wires) den.outputs = D.val := by
    simpa only [firstTwo,eval_append] using hd
  have hvalue := compileSelectedQuotient_value (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length) (eval firstTwo wires) M D
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hmn hdn
    (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm)
    hc hmr hdr (by rw [eval_getD_old,hdf]; exact hnz)
  change PrimeModularGates.wordValueMod N M = _ at hmf
  rw [hmf,hdf,eval_getD_old] at hvalue
  simpa only [runCompiled_value,compileTangentSlope,firstTwo,num,den,eval_append] using hvalue


theorem compileTangentSlope_affine_slope {width N : ℕ} [NeZero N] [Fact N.Prime]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t select : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (x y A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ha : readOutputs wires a4 = A.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) (har : PrimeModularGates.wordNat A < N)
    (hcoeff : PrimeModularGates.wordValueMod N A = W.a₄)
    (hsel : wires.getD select false = true)
    (hY : PrimeModularGates.wordValueMod N y ≠ W.negY
      (PrimeModularGates.wordValueMod N x) (PrimeModularGates.wordValueMod N y)) :
    (PrimeModularGates.decode (runCompiled (compileTangentSlope f t select N xs ys a4 ones mi) wires).value : ZMod N) =
      W.slope (PrimeModularGates.wordValueMod N x) (PrimeModularGates.wordValueMod N x)
        (PrimeModularGates.wordValueMod N y) (PrimeModularGates.wordValueMod N y) := by
  have hyneg : PrimeModularGates.wordValueMod N y ≠ -PrimeModularGates.wordValueMod N y := by
    simpa only [WeierstrassCurve.Affine.negY,hW.1,hW.2.2,zero_mul,sub_zero] using hY
  have hnz : 2*PrimeModularGates.wordValueMod N y ≠ 0 := by
    rw [two_mul,← sub_neg_eq_add]
    exact sub_ne_zero.mpr hyneg
  have h := compileTangentSlope_value f t select xs ys a4 ones mi wires x y A
    hf ht hx hy ha ho hm hc hxr hyr har (fun _ => hnz)
  simpa only [hsel,ite_true,hcoeff,W.slope_of_Y_ne rfl hY,
    WeierstrassCurve.Affine.negY,hW.1,hW.2.1,hW.2.2,mul_zero,zero_mul,
    add_zero,zero_add,sub_zero,sub_neg_eq_add,two_mul] using h


theorem compileTangentSlope_lengths (f t select N : ℕ) (xs ys a4 ones mi : List ℕ)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    (compileTangentSlope f t select N xs ys a4 ones mi).gates.length =
      (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+58*xs.length*xs.length+59*xs.length ∧
      (compileTangentSlope f t select N xs ys a4 ones mi).outputs.length = xs.length := by
  let num := compileTangentNumerator f t xs a4 mi
  let den := compileModAdd (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length)
  let firstTwo := num.gates ++ den.gates
  let quotient := compileSelectedQuotient (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length)
  have hn := compileTangentNumerator_lengths f t xs a4 mi ha hm
  have hno : num.outputs.length = xs.length := hn.2
  have hp : (shiftRefs mi num.gates.length).length =
      ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)).length := by
    simp only [shiftRefs_length,List.length_zip,hy,hm,Nat.min_self]
  have hd := compileModAdd_length (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length) hp
  have hdo : den.outputs.length = xs.length := by
    rw [compileModAdd_outputs_length _ _ _ _ hp]
    simp only [List.length_zip,shiftRefs_length,hy,Nat.min_self]
  have hdl : den.gates.length = 14*xs.length := by
    simpa only [List.length_zip,shiftRefs_length,hy,Nat.min_self] using hd
  have hq := compileSelectedQuotient_lengths (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length)
    (by simp only [shiftRefs_length,hno,hdo])
    (by simp only [shiftRefs_length,hno,ho]) (by simp only [shiftRefs_length,hno,hm])
  have hql : quotient.gates.length = 3*xs.length+
      (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+29*xs.length*xs.length := by
    simpa only [shiftRefs_length,hno] using hq.1
  have hqo : quotient.outputs.length = xs.length := by
    simpa only [shiftRefs_length,hno] using hq.2
  have h : (firstTwo ++ quotient.gates).length =
      (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+58*xs.length*xs.length+59*xs.length ∧
      quotient.outputs.length = xs.length := by
    constructor
    · rw [List.length_append,show firstTwo = num.gates ++ den.gates from rfl,List.length_append,
        hql,hdl,hn.1]
      ring
    · exact hqo
  simpa only [compileTangentSlope,num,den,firstTwo,quotient] using h

theorem compileTangentSlope_steps_le (f t select N : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    let g := (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+58*xs.length*xs.length+59*xs.length
    (runCompiled (compileTangentSlope f t select N xs ys a4 ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+xs.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileTangentSlope f t select N xs ys a4 ones mi) wires
  rw [(compileTangentSlope_lengths f t select N xs ys a4 ones mi hy ha ho hm).1,
    (compileTangentSlope_lengths f t select N xs ys a4 ones mi hy ha ho hm).2] at h
  exact h


theorem compileTangentSlope_reduced {width : ℕ} (f t select N : ℕ)
    (xs ys a4 ones mi : List ℕ) (wires : List Bool) (x A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (ha : readOutputs wires a4 = A.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hp : 0 < N) (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (har : PrimeModularGates.wordNat A < N) :
    PrimeModularGates.decode (runCompiled (compileTangentSlope f t select N xs ys a4 ones mi) wires).value < N := by
  let s := (PrimeModularGates.modMulWords N x x).value
  let d := (PrimeModularGates.modAddWord N s s).value
  let q := (PrimeModularGates.modAddWord N d s).value
  let M := (PrimeModularGates.modAddWord N q A).value
  let num := compileTangentNumerator f t xs a4 mi
  let den := compileModAdd (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length)
  let firstTwo := num.gates ++ den.gates
  let quotient := compileSelectedQuotient (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length)
  have hn : (runCompiled num wires).value = M.val :=
    compileTangentNumerator_value f t N xs a4 mi wires x A hf ht hx ha hm
  have hmr := compileTangentNumerator_reduced f t N xs a4 mi wires x A hf ht hx ha hm hp hc hxr har
  change PrimeModularGates.decode (runCompiled num wires).value < N at hmr
  rw [hn] at hmr
  rw [runCompiled_value] at hn
  have hmn : readOutputs (eval firstTwo wires) (shiftRefs num.outputs den.gates.length) = M.val := by
    rw [show firstTwo = num.gates ++ den.gates from rfl,eval_append,read_shiftRefs]
    exact hn
  have hr := compileSelectedQuotient_reduced (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length) (eval firstTwo wires) M
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hmn
    (by rw [read_shiftRefs]; exact hm) hp hc hmr
  simpa only [runCompiled_value,compileTangentSlope,num,den,firstTwo,eval_append] using hr


theorem compileTangentSlope_valid (f t select N n : ℕ) (xs ys a4 ones mi : List ℕ)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hsel : select < n)
    (hxs : ∀ i ∈ xs, i < n) (hys : ∀ i ∈ ys, i < n)
    (ha4 : ∀ i ∈ a4, i < n) (hones : ∀ i ∈ ones, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileTangentSlope f t select N xs ys a4 ones mi).gates ∧
      ∀ i ∈ (compileTangentSlope f t select N xs ys a4 ones mi).outputs,
        i < n+(compileTangentSlope f t select N xs ys a4 ones mi).gates.length := by
  generalize hnEq : compileTangentNumerator f t xs a4 mi = num
  generalize hdEq : compileModAdd (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length) = den
  let firstTwo := num.gates ++ den.gates
  generalize hqEq : compileSelectedQuotient (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length) = quotient
  have hn := compileTangentNumerator_valid f t n xs a4 mi ha hm hf ht hxs ha4 hmi
  rw [hnEq] at hn
  have hnl := compileTangentNumerator_lengths f t xs a4 mi ha hm
  rw [hnEq] at hnl
  have hp : (shiftRefs mi num.gates.length).length =
      ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)).length := by
    simp only [shiftRefs_length,List.length_zip,hy,hm,Nat.min_self]
  have hd := compileModAdd_valid (f+num.gates.length) (t+num.gates.length) (n+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length)
    hp (by omega) (by omega)
    (zip_reference_bounds _ _ _ rfl (shiftRefs_valid _ n _ hys) (shiftRefs_valid _ n _ hys))
    (shiftRefs_valid _ n _ hmi)
  rw [hdEq] at hd
  have hdo := compileModAdd_outputs_length (f+num.gates.length) (t+num.gates.length)
    ((shiftRefs ys num.gates.length).zip (shiftRefs ys num.gates.length)) (shiftRefs mi num.gates.length) hp
  rw [hdEq] at hdo
  simp only [List.length_zip,shiftRefs_length,hy,Nat.min_self] at hdo
  have hq := compileSelectedQuotient_valid (f+firstTwo.length) (t+firstTwo.length)
    (select+firstTwo.length) N (n+firstTwo.length) (shiftRefs num.outputs den.gates.length) den.outputs
    (shiftRefs ones firstTwo.length) (shiftRefs mi firstTwo.length)
    (by simp only [shiftRefs_length,hnl.2,hdo])
    (by simp only [shiftRefs_length,hnl.2,ho]) (by simp only [shiftRefs_length,hnl.2,hm])
    (by omega) (by omega) (by omega)
    (by simpa only [firstTwo,List.length_append,Nat.add_assoc] using
      (shiftRefs_valid num.outputs (n+num.gates.length) den.gates.length hn.2))
    (by intro i hi; have h := hd.2 i hi; simpa only [firstTwo,List.length_append,Nat.add_assoc] using h)
    (shiftRefs_valid _ n _ hones) (shiftRefs_valid _ n _ hmi)
  rw [hqEq] at hq
  have hpv : WellFormed n firstTwo := (wellFormed_append num.gates den.gates n).mpr ⟨hn.1,hd.1⟩
  have hv := (wellFormed_append firstTwo quotient.gates n).mpr ⟨hpv,hq.1⟩
  have hvout : ∀ i ∈ quotient.outputs, i < n+(firstTwo ++ quotient.gates).length := by
    intro i hi
    simpa only [List.length_append,Nat.add_assoc] using hq.2 i hi
  dsimp only [firstTwo] at hqEq
  simpa only [compileTangentSlope,hnEq,hdEq,hqEq,firstTwo] using And.intro hv hvout

end TensorBoundaryBounds.BooleanNetlist
