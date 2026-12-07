import MachineBooleanNetlist
import MachineModularAdditionValue

/-! Compiled finite nonvertical doubling contracts. Generic upstream candidates.
Costs concern the existing list evaluator; infinity and vertical cases remain open. -/

namespace TensorBoundaryBounds.BooleanNetlist

theorem compileModAdd_zip_value {width : ℕ} (f t N : ℕ) (xs ys mi : List ℕ)
    (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileModAdd f t (xs.zip ys) mi) wires).value =
      (PrimeModularGates.modAddWord N x y).value.val := by
  have hxl : xs.length = width := by
    simpa only [readOutputs, List.length_map, x.property] using congrArg List.length hx
  have hyl : ys.length = width := by
    simpa only [readOutputs, List.length_map, y.property] using congrArg List.length hy
  exact compileModAdd_matches_modAddWord f t N (xs.zip ys) mi wires x y hf ht
    (by rw [readZip_left _ _ _ (by omega)]; exact hx)
    (by rw [readZip_right _ _ _ (by omega)]; exact hy) hm

def compileTangentNumerator (f t : ℕ) (xs a4 mi : List ℕ) : CompiledWord :=
  let square := compileMul f t xs mi xs
  let twice := compileModAdd (f+square.gates.length) (t+square.gates.length)
    (square.outputs.zip square.outputs) (shiftRefs mi square.gates.length)
  let firstTwo := square.gates ++ twice.gates
  let thrice := compileModAdd (f+firstTwo.length) (t+firstTwo.length)
    (twice.outputs.zip (shiftRefs square.outputs twice.gates.length)) (shiftRefs mi firstTwo.length)
  let prefix3 := firstTwo ++ thrice.gates
  let result := compileModAdd (f+prefix3.length) (t+prefix3.length)
    (thrice.outputs.zip (shiftRefs a4 prefix3.length)) (shiftRefs mi prefix3.length)
  ⟨prefix3 ++ result.gates, result.outputs⟩

theorem compileTangentNumerator_value {width : ℕ} (f t N : ℕ) (xs a4 mi : List ℕ)
    (wires : List Bool) (x A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (ha : readOutputs wires a4 = A.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    let s := (PrimeModularGates.modMulWords N x x).value
    let d := (PrimeModularGates.modAddWord N s s).value
    let q := (PrimeModularGates.modAddWord N d s).value
    (runCompiled (compileTangentNumerator f t xs a4 mi) wires).value =
      (PrimeModularGates.modAddWord N q A).value.val := by
  let s := (PrimeModularGates.modMulWords N x x).value
  let d := (PrimeModularGates.modAddWord N s s).value
  let q := (PrimeModularGates.modAddWord N d s).value
  let square := compileMul f t xs mi xs
  let twice := compileModAdd (f+square.gates.length) (t+square.gates.length)
    (square.outputs.zip square.outputs) (shiftRefs mi square.gates.length)
  let firstTwo := square.gates ++ twice.gates
  let thrice := compileModAdd (f+firstTwo.length) (t+firstTwo.length)
    (twice.outputs.zip (shiftRefs square.outputs twice.gates.length)) (shiftRefs mi firstTwo.length)
  let prefix3 := firstTwo ++ thrice.gates
  have hs := compileMul_value f t N xs mi xs wires x hf ht hx hm
  rw [hx] at hs
  have hd := compileModAdd_zip_value (f+square.gates.length) (t+square.gates.length) N
    square.outputs square.outputs (shiftRefs mi square.gates.length) (eval square.gates wires) s s
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    hs hs (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hd
  have hd' : readOutputs (eval firstTwo wires) twice.outputs = d.val := by
    simpa only [firstTwo, eval_append] using hd
  have hs' : readOutputs (eval firstTwo wires) (shiftRefs square.outputs twice.gates.length) = s.val := by
    rw [show firstTwo = square.gates ++ twice.gates from rfl, eval_append, read_shiftRefs]
    exact hs
  have hq := compileModAdd_zip_value (f+firstTwo.length) (t+firstTwo.length) N
    twice.outputs (shiftRefs square.outputs twice.gates.length) (shiftRefs mi firstTwo.length)
    (eval firstTwo wires) d s
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    hd' hs' (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hq
  have hq' : readOutputs (eval prefix3 wires) thrice.outputs = q.val := by
    simpa only [prefix3, eval_append] using hq
  have hr := compileModAdd_zip_value (f+prefix3.length) (t+prefix3.length) N
    thrice.outputs (shiftRefs a4 prefix3.length) (shiftRefs mi prefix3.length)
    (eval prefix3 wires) q A
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    hq' (by rw [read_shiftRefs]; exact ha) (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hr ⊢
  simpa only [compileTangentNumerator, eval_append, prefix3, firstTwo, thrice, twice, square, q, d, s] using hr


theorem compileTangentNumerator_field {width N : ℕ} [NeZero N] (f t : ℕ) (xs a4 mi : List ℕ)
    (wires : List Bool) (x A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (ha : readOutputs wires a4 = A.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (har : PrimeModularGates.wordNat A < N) :
    (PrimeModularGates.decode (runCompiled (compileTangentNumerator f t xs a4 mi) wires).value : ZMod N) =
      3*(PrimeModularGates.wordValueMod N x)^2 + PrimeModularGates.wordValueMod N A := by
  rw [compileTangentNumerator_value f t N xs a4 mi wires x A hf ht hx ha hm]
  change PrimeModularGates.wordValueMod N _ = _
  have hs := PrimeModularGates.modMulWords_reduced x x (NeZero.pos N) hc hxr
  have hd := PrimeModularGates.modAddWord_nat_lt _ _ (NeZero.pos N) hc hs hs
  have hq := PrimeModularGates.modAddWord_nat_lt _ _ (NeZero.pos N) hc hd hs
  rw [PrimeModularGates.modAddWord_field _ A hc hq har,
    PrimeModularGates.modAddWord_field _ _ hc hd hs,
    PrimeModularGates.modAddWord_field _ _ hc hs hs,
    PrimeModularGates.modMulWords_value x x hc hxr]
  ring

theorem compileTangentNumerator_reduced {width : ℕ} (f t N : ℕ) (xs a4 mi : List ℕ)
    (wires : List Bool) (x A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (ha : readOutputs wires a4 = A.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hp : 0 < N) (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (har : PrimeModularGates.wordNat A < N) :
    PrimeModularGates.decode (runCompiled (compileTangentNumerator f t xs a4 mi) wires).value < N := by
  rw [compileTangentNumerator_value f t N xs a4 mi wires x A hf ht hx ha hm]
  have hs := PrimeModularGates.modMulWords_reduced x x hp hc hxr
  have hd := PrimeModularGates.modAddWord_nat_lt _ _ hp hc hs hs
  have hq := PrimeModularGates.modAddWord_nat_lt _ _ hp hc hd hs
  simpa only [PrimeModularGates.wordNat] using (PrimeModularGates.modAddWord_nat_lt _ A hp hc hq har)


theorem compileTangentNumerator_lengths (f t : ℕ) (xs a4 mi : List ℕ)
    (ha : a4.length = xs.length) (hm : mi.length = xs.length) :
    (compileTangentNumerator f t xs a4 mi).gates.length = 29*xs.length*xs.length+42*xs.length ∧
      (compileTangentNumerator f t xs a4 mi).outputs.length = xs.length := by
  let square := compileMul f t xs mi xs
  let twice := compileModAdd (f+square.gates.length) (t+square.gates.length)
    (square.outputs.zip square.outputs) (shiftRefs mi square.gates.length)
  let firstTwo := square.gates ++ twice.gates
  let thrice := compileModAdd (f+firstTwo.length) (t+firstTwo.length)
    (twice.outputs.zip (shiftRefs square.outputs twice.gates.length)) (shiftRefs mi firstTwo.length)
  let prefix3 := firstTwo ++ thrice.gates
  let result := compileModAdd (f+prefix3.length) (t+prefix3.length)
    (thrice.outputs.zip (shiftRefs a4 prefix3.length)) (shiftRefs mi prefix3.length)
  have hadd (f' t' : ℕ) (u v m : List ℕ) (hu : u.length = xs.length)
      (hv : v.length = xs.length) (hm' : m.length = xs.length) :
      (compileModAdd f' t' (u.zip v) m).gates.length = 14*xs.length ∧
        (compileModAdd f' t' (u.zip v) m).outputs.length = xs.length := by
    have hp : m.length = (u.zip v).length := by simp only [List.length_zip,hu,hv,hm',Nat.min_self]
    rw [compileModAdd_length _ _ _ _ hp, compileModAdd_outputs_length _ _ _ _ hp]
    simp only [List.length_zip,hu,hv,Nat.min_self,and_self]
  have hs := compileMul_lengths f t xs mi xs hm
  have hd := hadd (f+square.gates.length) (t+square.gates.length)
    square.outputs square.outputs (shiftRefs mi square.gates.length) hs.2 hs.2
    (by simp only [shiftRefs_length,hm])
  have hq := hadd (f+firstTwo.length) (t+firstTwo.length)
    twice.outputs (shiftRefs square.outputs twice.gates.length) (shiftRefs mi firstTwo.length)
    hd.2 (by simpa only [shiftRefs_length] using hs.2) (by simp only [shiftRefs_length,hm])
  have hr := hadd (f+prefix3.length) (t+prefix3.length)
    thrice.outputs (shiftRefs a4 prefix3.length) (shiftRefs mi prefix3.length)
    hq.2 (by simp only [shiftRefs_length,ha]) (by simp only [shiftRefs_length,hm])
  have h : (prefix3 ++ result.gates).length = 29*xs.length*xs.length+42*xs.length ∧
      result.outputs.length = xs.length := by
    constructor
    · dsimp only [prefix3,firstTwo]
      rw [List.length_append,List.length_append,List.length_append]
      rw [hs.1,hd.1,hq.1,hr.1]
      ring
    · exact hr.2
  simpa only [compileTangentNumerator,square,twice,firstTwo,thrice,prefix3,result] using h

theorem compileTangentNumerator_steps_le (f t : ℕ) (xs a4 mi : List ℕ) (wires : List Bool)
    (ha : a4.length = xs.length) (hm : mi.length = xs.length) :
    let g := 29*xs.length*xs.length+42*xs.length
    (runCompiled (compileTangentNumerator f t xs a4 mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+xs.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileTangentNumerator f t xs a4 mi) wires
  rw [(compileTangentNumerator_lengths f t xs a4 mi ha hm).1,
    (compileTangentNumerator_lengths f t xs a4 mi ha hm).2] at h
  exact h


theorem compileTangentNumerator_valid (f t n : ℕ) (xs a4 mi : List ℕ)
    (ha : a4.length = xs.length) (hm : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hx : ∀ i ∈ xs, i < n)
    (ha4 : ∀ i ∈ a4, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileTangentNumerator f t xs a4 mi).gates ∧
      ∀ i ∈ (compileTangentNumerator f t xs a4 mi).outputs,
        i < n+(compileTangentNumerator f t xs a4 mi).gates.length := by
  let square := compileMul f t xs mi xs
  let twice := compileModAdd (f+square.gates.length) (t+square.gates.length)
    (square.outputs.zip square.outputs) (shiftRefs mi square.gates.length)
  let firstTwo := square.gates ++ twice.gates
  let thrice := compileModAdd (f+firstTwo.length) (t+firstTwo.length)
    (twice.outputs.zip (shiftRefs square.outputs twice.gates.length)) (shiftRefs mi firstTwo.length)
  let prefix3 := firstTwo ++ thrice.gates
  let result := compileModAdd (f+prefix3.length) (t+prefix3.length)
    (thrice.outputs.zip (shiftRefs a4 prefix3.length)) (shiftRefs mi prefix3.length)
  have appendValid (a b : List Gate) (nn : ℕ) (h1 : WellFormed nn a)
      (h2 : WellFormed (nn+a.length) b) : WellFormed nn (a++b) :=
    (wellFormed_append a b nn).mpr ⟨h1,h2⟩
  have hadd (ff tt nn : ℕ) (u v m : List ℕ) (hl : u.length = v.length)
      (hml : m.length = u.length) (hff : ff < nn) (htt : tt < nn)
      (hu : ∀ i ∈ u, i < nn) (hv : ∀ i ∈ v, i < nn) (hmr : ∀ i ∈ m, i < nn) :
      WellFormed nn (compileModAdd ff tt (u.zip v) m).gates ∧
        (∀ i ∈ (compileModAdd ff tt (u.zip v) m).outputs,
          i < nn+(compileModAdd ff tt (u.zip v) m).gates.length) ∧
        (compileModAdd ff tt (u.zip v) m).outputs.length = u.length := by
    have hp : m.length = (u.zip v).length := by simp only [List.length_zip,← hl,hml,Nat.min_self]
    have hz := compileModAdd_valid ff tt nn (u.zip v) m hp hff htt
      (zip_reference_bounds u v nn hl hu hv) hmr
    refine ⟨hz.1,hz.2,?_⟩
    rw [compileModAdd_outputs_length _ _ _ _ hp]
    simp only [List.length_zip,← hl,Nat.min_self]
  have hs := compileMul_valid f t n xs mi xs hm hf ht hx hmi hx
  have hsl : square.outputs.length = xs.length := (compileMul_lengths f t xs mi xs hm).2
  have hd := hadd (f+square.gates.length) (t+square.gates.length) (n+square.gates.length)
    square.outputs square.outputs (shiftRefs mi square.gates.length) rfl
    (by simpa only [shiftRefs_length,hm] using hsl.symm)
    (by omega) (by omega) hs.2 hs.2 (shiftRefs_valid _ n _ hmi)
  have hdl : twice.outputs.length = xs.length := hd.2.2.trans hsl
  have hq := hadd (f+firstTwo.length) (t+firstTwo.length) (n+firstTwo.length)
    twice.outputs (shiftRefs square.outputs twice.gates.length) (shiftRefs mi firstTwo.length)
    (by simp only [shiftRefs_length,hdl,hsl])
    (by simp only [shiftRefs_length,hm,hdl])
    (by omega) (by omega)
    (by intro i hi; have h : i < (n+square.gates.length)+twice.gates.length := hd.2.1 i hi; simpa only [firstTwo,List.length_append,Nat.add_assoc] using h)
    (by simpa only [firstTwo,List.length_append,Nat.add_assoc] using
      (shiftRefs_valid square.outputs (n+square.gates.length) twice.gates.length hs.2))
    (shiftRefs_valid _ n _ hmi)
  have hql : thrice.outputs.length = xs.length := hq.2.2.trans hdl
  have hr := hadd (f+prefix3.length) (t+prefix3.length) (n+prefix3.length)
    thrice.outputs (shiftRefs a4 prefix3.length) (shiftRefs mi prefix3.length)
    (by simp only [shiftRefs_length,hql,ha]) (by simp only [shiftRefs_length,hm,hql])
    (by omega) (by omega)
    (by intro i hi; have h : i < (n+firstTwo.length)+thrice.gates.length := hq.2.1 i hi; simpa only [prefix3,List.length_append,Nat.add_assoc] using h)
    (shiftRefs_valid _ n _ ha4) (shiftRefs_valid _ n _ hmi)
  have hv2 : WellFormed n firstTwo := appendValid square.gates twice.gates n hs.1 hd.1
  have hv3 : WellFormed n prefix3 := appendValid firstTwo thrice.gates n hv2 hq.1
  generalize heq : compileModAdd (f+prefix3.length) (t+prefix3.length)
    (thrice.outputs.zip (shiftRefs a4 prefix3.length)) (shiftRefs mi prefix3.length) = lastBlock at hr
  generalize hg : prefix3 = firstGates at hv3 hr
  have hv := appendValid firstGates lastBlock.gates n hv3 hr.1
  have ho : ∀ i ∈ lastBlock.outputs, i < n+(firstGates ++ lastBlock.gates).length := by
    intro i hi
    have h : i < (n+firstGates.length)+lastBlock.gates.length := hr.2.1 i hi
    simpa only [List.length_append,Nat.add_assoc] using h
  simpa only [← hg,← heq,compileTangentNumerator,square,twice,firstTwo,thrice,prefix3,result] using And.intro hv ho

end TensorBoundaryBounds.BooleanNetlist
