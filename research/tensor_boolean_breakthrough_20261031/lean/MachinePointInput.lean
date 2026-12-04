import MachinePointBinaryExecution

/-! Prepared binary point execution contracts. Source-word acquisition, constant
generation, compilation, encoding/templates and physical allocation remain excluded. -/

namespace TensorBoundaryBounds.BooleanNetlist

def pointInput {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) : List Bool :=
  [false,true,a,b] ++ packInputWords words

def preparePointInput {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) : Counted (List Bool) :=
  let data := prepareInputWords words
  let prefixed := copyInputBits [false,true,a,b] data.value
  ⟨prefixed.value,data.steps+prefixed.steps+1⟩

theorem preparePointInput_value {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    (preparePointInput a b words).value = pointInput a b words := by
  simp only [preparePointInput,copyInputBits_value,prepareInputWords_value,pointInput]

theorem preparePointInput_steps {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    (preparePointInput a b words).steps = 7*(width+2)+7 := by
  simp only [preparePointInput,copyInputBits_steps,prepareInputWords_steps,List.length_cons,List.length_nil]

theorem pointInput_length {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    (pointInput a b words).length = 7*width+4 := by
  simp only [pointInput,List.length_append,List.length_cons,List.length_nil,packInputWords_length]
  omega

def pointWordRefs (width : ℕ) (i : Fin 7) : List ℕ :=
  List.ofFn (fun j : Fin width => 4+i.val*width+j.val)

theorem pointWordRefs_length (width : ℕ) (i : Fin 7) : (pointWordRefs width i).length = width := List.length_ofFn

theorem pointInput_read {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) (i : Fin 7) :
    readOutputs (pointInput a b words) (pointWordRefs width i) = (words i).val := by
  have h (j : Fin width) : (pointInput a b words).getD (4+i.val*width+j.val) false =
      (words i).val.getD j.val false := by
    have hoff : 4+i.val*width+j.val = (i.val*width+j.val)+4 := by omega
    rw [hoff]
    change (packInputWords words).getD (i.val*width+j.val) false = _
    exact packInputWords_getD words i j
  simp only [pointWordRefs,readOutputs,List.map_ofFn,Function.comp_def,h]
  exact word_ofFn_getD (words i)

theorem pointWordRefs_valid (width : ℕ) (i : Fin 7) :
    ∀ j ∈ pointWordRefs width i, j < 7*width+4 := by
  intro j hj
  obtain ⟨k,rfl⟩ := List.mem_ofFn.mp hj
  have hi := i.isLt
  have hk := k.isLt
  nlinarith

theorem pointInput_flags {width : ℕ} (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    (pointInput a b words).getD 0 false = false ∧
    (pointInput a b words).getD 1 false = true ∧
    (pointInput a b words).getD 2 false = a ∧
    (pointInput a b words).getD 3 false = b := by
  simp only [pointInput,List.cons_append,List.nil_append,List.getD_cons_zero,List.getD_cons_succ,and_self]

def canonicalPointAddition (N width : ℕ) : CompiledRows 3 :=
  compilePointAddition 0 1 2 3 N (pointWordRefs width 0) (pointWordRefs width 1)
    (pointWordRefs width 2) (pointWordRefs width 3) (pointWordRefs width 4)
    (pointWordRefs width 5) (pointWordRefs width 6)

theorem canonicalPointAddition_valid (N width : ℕ) :
    WellFormed (7*width+4) (canonicalPointAddition N width).gates ∧
      ∀ r, ∀ i ∈ (canonicalPointAddition N width).outputs r,
        i < 7*width+4+(canonicalPointAddition N width).gates.length := by
  have h := compilePointAddition_valid 0 1 2 3 N (7*width+4)
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by omega) (by omega) (by omega) (by omega)
    (pointWordRefs_valid width 0) (pointWordRefs_valid width 1) (pointWordRefs_valid width 2)
    (pointWordRefs_valid width 3) (pointWordRefs_valid width 4) (pointWordRefs_valid width 5)
    (pointWordRefs_valid width 6)
  generalize hp : compilePointAddition 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) = p at h
  simp only [canonicalPointAddition,hp]
  exact h

def runPointBinaryWords {width : ℕ} (N : ℕ) (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    Counted (Option (List Bool)) :=
  let input := preparePointInput a b words
  let p := canonicalPointAddition N width
  let result := runEncodedNetlist (encodeNetlistBits (Nat.size (7*width+4+p.gates.length)) (flattenRows p)) input.value
  ⟨result.value,input.steps+result.steps⟩

theorem runPointBinaryWords_value {width : ℕ} (N : ℕ) (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    (runPointBinaryWords N a b words).value =
      some ((List.ofFn (fun r => readOutputs (eval (canonicalPointAddition N width).gates (pointInput a b words))
        ((canonicalPointAddition N width).outputs r))).flatten) := by
  have hv := canonicalPointAddition_valid N width
  have hf := flattenRows_reference_fit (canonicalPointAddition N width) (7*width+4) hv.1 hv.2
  have h := runEncodedNetlist_encode_value (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
    (flattenRows (canonicalPointAddition N width)) (pointInput a b words) hf.1 hf.2
  simpa only [runPointBinaryWords,preparePointInput_value,flattenRows_value] using h

theorem runPointBinaryWords_steps_le {width : ℕ} (N : ℕ) (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width) :
    let g := 2*(58*width*width+3*width)*Nat.size (N-2)+203*width*width+360*width+23
    let k := Nat.size (7*width+4+g)
    (runPointBinaryWords N a b words).steps ≤ 7*(width+2)+7+
      (3+g*(4*k+10+2*(5*k+3)*(7*width+4+g+1))+
        (1+2*width)*(2*k+5+(5*k+3)*(7*width+4+g+1))) := by
  have h := compilePointAddition_binary_steps_le 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) (pointInput a b words)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by rw [pointInput_length]; omega) (by rw [pointInput_length]; omega)
    (by rw [pointInput_length]; omega) (by rw [pointInput_length]; omega)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 0)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 1)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 2)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 3)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 4)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 5)
    (by simpa only [pointInput_length] using pointWordRefs_valid width 6)
  have hl := compilePointAddition_lengths 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
  have h' := Nat.add_le_add_left h (7*(width+2)+7)
  simpa only [runPointBinaryWords,preparePointInput_value,preparePointInput_steps,canonicalPointAddition,
    pointInput_length,pointWordRefs_length,hl.1] using h'

end TensorBoundaryBounds.BooleanNetlist
