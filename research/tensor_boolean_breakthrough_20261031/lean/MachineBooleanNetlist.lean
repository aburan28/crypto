import MachinePrimeModularGates

/-!
# Counted list-backed Boolean netlist evaluator

Wire zero is the newest wire; each gate prepends its result. Costs count one
unit per visited list node, one Boolean operation, one gate dispatch and one
list-cell insertion. The terminal dispatch also costs one. This is an explicit
abstract-step model, not a bit-level bound for index arithmetic, allocator or
Lean runtime. Input materialization and netlist construction are excluded.
Compilation from the Howell Gated evaluators is a separate open obligation.
-/
namespace TensorBoundaryBounds.BooleanNetlist

inductive Op where
  | xor | and | or
  deriving DecidableEq, Repr

def Op.apply : Op → Bool → Bool → Bool
  | .xor => Bool.xor
  | .and => Bool.and
  | .or => Bool.or

structure Gate where
  op : Op
  left : ℕ
  right : ℕ
  deriving DecidableEq, Repr

structure Counted (α : Type) where
  value : α
  steps : ℕ
  deriving Repr

/-- Out-of-range reads default to false. WellFormed rules them out. -/
def readWire : List Bool → ℕ → Counted Bool
  | [], _ => ⟨false, 1⟩
  | b :: _, 0 => ⟨b, 1⟩
  | _ :: bs, i + 1 =>
    let tail := readWire bs i
    ⟨tail.value, tail.steps + 1⟩

theorem readWire_value (wires : List Bool) (i : ℕ) :
    (readWire wires i).value = wires.getD i false := by
  induction wires generalizing i with
  | nil => simp [readWire]
  | cons b bs ih => cases i <;> simp [readWire, ih, List.getD]

theorem readWire_steps (wires : List Bool) (i : ℕ) :
    (readWire wires i).steps = min i wires.length + 1 := by
  induction wires generalizing i with
  | nil => simp [readWire]
  | cons b bs ih => cases i <;> simp [readWire, ih]

def evalGate (g : Gate) (wires : List Bool) : Bool :=
  g.op.apply (wires.getD g.left false) (wires.getD g.right false)

def countedGate (g : Gate) (wires : List Bool) : Counted Bool :=
  let l := readWire wires g.left
  let r := readWire wires g.right
  ⟨g.op.apply l.value r.value, l.steps + r.steps + 1⟩

theorem countedGate_value (g : Gate) (wires : List Bool) :
    (countedGate g wires).value = evalGate g wires := by
  simp [countedGate, evalGate, readWire_value]

theorem countedGate_steps_le (g : Gate) (wires : List Bool) :
    (countedGate g wires).steps ≤ 2 * wires.length + 3 := by
  simp only [countedGate, readWire_steps]
  omega

def eval : List Gate → List Bool → List Bool
  | [], wires => wires
  | g :: gs, wires => eval gs (evalGate g wires :: wires)

def run : List Gate → List Bool → Counted (List Bool)
  | [], wires => ⟨wires, 1⟩
  | g :: gs, wires =>
    let head := countedGate g wires
    let tail := run gs (head.value :: wires)
    ⟨tail.value, head.steps + tail.steps + 2⟩

theorem run_value (gates : List Gate) (wires : List Bool) :
    (run gates wires).value = eval gates wires := by
  induction gates generalizing wires with
  | nil => rfl
  | cons g gs ih => simp only [run, eval, ih, countedGate_value]

theorem eval_length (gates : List Gate) (wires : List Bool) :
    (eval gates wires).length = wires.length + gates.length := by
  induction gates generalizing wires with
  | nil => simp [eval]
  | cons g gs ih => simp [eval, ih]; omega

/-- The growing store and both linear wire lookups are included. -/
theorem run_steps_le (gates : List Gate) (wires : List Bool) :
    (run gates wires).steps ≤ 1 + gates.length * (2*wires.length + 2*gates.length + 5) := by
  induction gates generalizing wires with
  | nil => simp [run]
  | cons g gs ih =>
    have ht := ih ((countedGate g wires).value :: wires)
    have hh := countedGate_steps_le g wires
    simp only [run, List.length_cons] at *
    nlinarith

/-- Every gate references two wires already in the store. -/
def WellFormed : ℕ → List Gate → Prop
  | _, [] => True
  | n, g :: gs => g.left < n ∧ g.right < n ∧ WellFormed (n + 1) gs

theorem readWire_in_range (wires : List Bool) (i : ℕ) (hi : i < wires.length) :
    (readWire wires i).value = wires[i] := by
  rw [readWire_value]
  simp [List.getD, List.getElem?_eq_getElem hi]

/-- After the first gate, well-formedness is preserved for the actual store. -/
theorem wellFormed_tail (g : Gate) (gs : List Gate) (wires : List Bool)
    (h : WellFormed wires.length (g :: gs)) :
    WellFormed (evalGate g wires :: wires).length gs := h.2.2

-- Checks relative wire addressing and all three Boolean operators.
example : (run [⟨.xor, 0, 1⟩, ⟨.and, 0, 1⟩, ⟨.or, 0, 2⟩] [true, false]).value =
    [true, true, true, true, false] := by decide
example : WellFormed 2 [⟨.xor, 0, 1⟩, ⟨.and, 0, 1⟩, ⟨.or, 0, 2⟩] := by simp [WellFormed]
example : (run [⟨.xor, 0, 1⟩] [true, false]).steps = 7 := by decide

/-! ### Mux compilation and netlist composition -/

theorem eval_append (first second : List Gate) (wires : List Bool) :
    eval (first ++ second) wires = eval second (eval first wires) := by
  induction first generalizing wires with
  | nil => rfl
  | cons g gs ih => simp only [List.cons_append, eval, ih]

theorem wellFormed_append (first second : List Gate) (n : ℕ) :
    WellFormed n (first ++ second) ↔
      WellFormed n first ∧ WellFormed (n + first.length) second := by
  induction first generalizing n with
  | nil => simp [WellFormed]
  | cons g gs ih => simp [WellFormed, ih, and_assoc, Nat.add_comm, Nat.add_left_comm]

/-- Each isolated run pays a terminal dispatch. Concatenation pays it once. -/
theorem run_append_steps (first second : List Gate) (wires : List Bool) :
    (run (first ++ second) wires).steps + 1 =
      (run first wires).steps + (run second (eval first wires)).steps := by
  induction first generalizing wires with
  | nil => simp [run, eval]; omega
  | cons g gs ih =>
    have h := ih ((countedGate g wires).value :: wires)
    simp only [List.cons_append, run, eval, countedGate_value] at *
    omega

/-- References are relative to the current newest-first store. Each emitted
gate shifts old references by one. The three gates match muxBit exactly. -/
def compileMux (select x y : ℕ) : List Gate :=
  [⟨.xor, x, y⟩, ⟨.and, select + 1, 0⟩, ⟨.xor, y + 2, 0⟩]

@[simp] theorem compileMux_length (select x y : ℕ) : (compileMux select x y).length = 3 := rfl

theorem compileMux_wellFormed (select x y n : ℕ)
    (hs : select < n) (hx : x < n) (hy : y < n) :
    WellFormed n (compileMux select x y) := by
  simp [compileMux, WellFormed]
  omega

theorem compileMux_eval (select x y : ℕ) (wires : List Bool) :
    eval (compileMux select x y) wires =
      (PrimeModularGates.muxBit (wires.getD select false) (wires.getD x false)
        (wires.getD y false)).value ::
      ((wires.getD select false) && ((wires.getD x false) ^^ (wires.getD y false))) ::
      ((wires.getD x false) ^^ (wires.getD y false)) :: wires := by
  simp [compileMux, eval, evalGate, Op.apply, List.getD, PrimeModularGates.muxBit,
    PrimeModularGates.emitXor, PrimeModularGates.emitAnd]

theorem compileMux_value (select x y : ℕ) (wires : List Bool) :
    ((run (compileMux select x y) wires).value).getD 0 false =
      if wires.getD select false then wires.getD x false else wires.getD y false := by
  rw [run_value, compileMux_eval]
  simp [PrimeModularGates.muxBit_value]

theorem compileMux_preserves_inputs (select x y : ℕ) (wires : List Bool) :
    ((run (compileMux select x y) wires).value).drop 3 = wires := by
  rw [run_value, compileMux_eval]
  rfl

theorem compileMux_matches_gate_count (select x y : ℕ) (wires : List Bool) :
    (compileMux select x y).length =
      (PrimeModularGates.muxBit (wires.getD select false) (wires.getD x false)
        (wires.getD y false)).gates := rfl

theorem compileMux_steps_le (select x y : ℕ) (wires : List Bool) :
    (run (compileMux select x y) wires).steps ≤ 6 * wires.length + 34 := by
  have h := run_steps_le (compileMux select x y) wires
  simp only [compileMux_length] at h
  omega

-- Chaining keeps the first result as input to the second compiled mux.
example : ((run (compileMux 0 1 2 ++ compileMux 3 0 5) [true, false, true]).value).getD 0 false = false := by
  decide

/-! ### Word mux compilation with output addresses -/

/-- Original wires survive at addresses shifted by the emitted gate count. -/
theorem eval_getD_old (gates : List Gate) (wires : List Bool) (i : ℕ) :
    (eval gates wires).getD (i + gates.length) false = wires.getD i false := by
  induction gates generalizing wires i with
  | nil => simp [eval]
  | cons g gs ih =>
    have h := ih (evalGate g wires :: wires) (i + 1)
    simpa [eval, List.getD, Nat.add_assoc, Nat.add_comm, Nat.add_left_comm] using h

structure CompiledWord where
  gates : List Gate
  outputs : List ℕ
  deriving Repr

def readOutputs (wires : List Bool) (outputs : List ℕ) : List Bool :=
  outputs.map (fun i => wires.getD i false)

/-- Compile the tail first, then shift the original inputs past its gates.
The new head output is wire zero; each older output shifts by three wires. -/
def compileWordMux (select : ℕ) : List (ℕ × ℕ) → CompiledWord
  | [] => ⟨[], []⟩
  | (x,y) :: pairs =>
    let tail := compileWordMux select pairs
    ⟨tail.gates ++ compileMux (select + tail.gates.length)
      (x + tail.gates.length) (y + tail.gates.length),
      0 :: tail.outputs.map (fun i => i + 3)⟩

@[simp] theorem compileWordMux_length (s : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileWordMux s pairs).gates.length = 3 * pairs.length := by
  induction pairs with
  | nil => rfl
  | cons p ps ih => simp [compileWordMux, ih]; omega

@[simp] theorem compileWordMux_outputs_length (s : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileWordMux s pairs).outputs.length = pairs.length := by
  induction pairs with
  | nil => rfl
  | cons p ps ih => simp [compileWordMux, ih]

theorem readOutputs_cons (wires : List Bool) (i : ℕ) (rest : List ℕ) :
    readOutputs wires (i :: rest) = wires.getD i false :: readOutputs wires rest := rfl

theorem readOutputs_mux_shift (s x y : ℕ) (wires : List Bool) (out : List ℕ) :
    readOutputs (eval (compileMux s x y) wires) (out.map (fun i => i + 3)) =
      readOutputs wires out := by
  simp [readOutputs, compileMux_eval, List.map_map, List.getD]

theorem eval_mux_head (s x y : ℕ) (wires : List Bool) :
    (eval (compileMux s x y) wires).getD 0 false =
      if wires.getD s false then wires.getD x false else wires.getD y false := by
  rw [compileMux_eval]
  simp [PrimeModularGates.muxBit_value]

theorem compileWordMux_value (s : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    readOutputs (eval (compileWordMux s pairs).gates wires) (compileWordMux s pairs).outputs =
      pairs.map (fun p => if wires.getD s false then wires.getD p.1 false else wires.getD p.2 false) := by
  induction pairs with
  | nil => rfl
  | cons p ps ih =>
    simp only [compileWordMux, eval_append, readOutputs_cons, eval_mux_head,
      readOutputs_mux_shift, eval_getD_old, ih, List.map_cons]

theorem compileWordMux_wellFormed (s n : ℕ) (pairs : List (ℕ × ℕ))
    (hs : s < n) (hp : ∀ p ∈ pairs, p.1 < n ∧ p.2 < n) :
    WellFormed n (compileWordMux s pairs).gates := by
  induction pairs with
  | nil => trivial
  | cons p ps ih =>
    simp only [compileWordMux, wellFormed_append]
    constructor
    · exact ih (fun q hq => hp q (List.mem_cons_of_mem _ hq))
    · have h := hp p (List.mem_cons_self)
      apply compileMux_wellFormed <;> omega

theorem compileWordMux_outputs_in_range (s n : ℕ) (pairs : List (ℕ × ℕ)) :
    ∀ i ∈ (compileWordMux s pairs).outputs, i < n + (compileWordMux s pairs).gates.length := by
  induction pairs with
  | nil => simp [compileWordMux]
  | cons p ps ih =>
    intro i hi
    simp only [compileWordMux, List.mem_cons, List.mem_map] at hi
    rcases hi with rfl | ⟨j, hj, rfl⟩
    · simp [compileWordMux]
    · have h := ih j hj
      simp only [compileWordMux, List.length_append, compileMux_length]
      omega

/-- This bridge identifies both the bit ordering and the selected word with
existing muxBits. Output gathering is an interpretation; its cost is separate. -/
theorem compileWordMux_matches_muxBits (s : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    readOutputs (run (compileWordMux s pairs).gates wires).value (compileWordMux s pairs).outputs =
      (PrimeModularGates.muxBits (wires.getD s false)
        (pairs.map (fun p => wires.getD p.1 false))
        (pairs.map (fun p => wires.getD p.2 false))).value := by
  rw [run_value, compileWordMux_value, PrimeModularGates.muxBits_value _ _ _ (by simp)]
  cases wires.getD s false <;> simp

theorem compileWordMux_steps_le (s : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (run (compileWordMux s pairs).gates wires).steps ≤
      1 + 3*pairs.length*(2*wires.length + 6*pairs.length + 5) := by
  have h := run_steps_le (compileWordMux s pairs).gates wires
  rw [compileWordMux_length] at h
  nlinarith


example : readOutputs (run (compileWordMux 0 [(1,3),(2,4)]).gates
    [true, true, false, false, true]).value (compileWordMux 0 [(1,3),(2,4)]).outputs =
    [true, false] := by decide

/-! ### Counted output gathering and complete execution -/

/-- Gather ordered output bits, charging each wire read, output-list insertion
and dispatch. Repeated addresses are read and charged repeatedly. -/
def gatherOutputs (wires : List Bool) : List ℕ → Counted (List Bool)
  | [] => ⟨[], 1⟩
  | i :: outputs =>
    let head := readWire wires i
    let tail := gatherOutputs wires outputs
    ⟨head.value :: tail.value, head.steps + tail.steps + 2⟩

theorem gatherOutputs_value (wires : List Bool) (outputs : List ℕ) :
    (gatherOutputs wires outputs).value = readOutputs wires outputs := by
  induction outputs with
  | nil => rfl
  | cons i rest ih => simp [gatherOutputs, readOutputs, readWire_value, ih]

theorem gatherOutputs_length (wires : List Bool) (outputs : List ℕ) :
    (gatherOutputs wires outputs).value.length = outputs.length := by
  rw [gatherOutputs_value]
  simp [readOutputs]

theorem gatherOutputs_steps (wires : List Bool) (outputs : List ℕ) :
    (gatherOutputs wires outputs).steps =
      1 + (outputs.map (fun i => min i wires.length + 3)).sum := by
  induction outputs with
  | nil => simp [gatherOutputs]
  | cons i rest ih => simp [gatherOutputs, readWire_steps, ih]; omega

theorem gatherOutputs_steps_le (wires : List Bool) (outputs : List ℕ) :
    (gatherOutputs wires outputs).steps ≤ 1 + outputs.length * (wires.length + 3) := by
  induction outputs with
  | nil => simp [gatherOutputs]
  | cons i rest ih =>
    simp only [gatherOutputs, readWire_steps, List.length_cons]
    have hm : min i wires.length ≤ wires.length := Nat.min_le_right _ _
    nlinarith

/-- Execute an already-constructed netlist and gather its ordered output word.
This includes both terminal dispatches; construction and input preparation
remain outside the abstract-step count. -/
def runCompiled (program : CompiledWord) (wires : List Bool) : Counted (List Bool) :=
  let evaluated := run program.gates wires
  let gathered := gatherOutputs evaluated.value program.outputs
  ⟨gathered.value, evaluated.steps + gathered.steps⟩

theorem runCompiled_value (program : CompiledWord) (wires : List Bool) :
    (runCompiled program wires).value = readOutputs (eval program.gates wires) program.outputs := by
  simp only [runCompiled, gatherOutputs_value, run_value]

theorem runCompiled_steps_le (program : CompiledWord) (wires : List Bool) :
    (runCompiled program wires).steps ≤
      2 + program.gates.length * (2*wires.length + 2*program.gates.length + 5) +
        program.outputs.length * (wires.length + program.gates.length + 3) := by
  have he := run_steps_le program.gates wires
  have hg := gatherOutputs_steps_le (run program.gates wires).value program.outputs
  rw [run_value, eval_length] at hg
  simp only [runCompiled, run_value]
  omega

theorem runCompiled_wordMux_value (s : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileWordMux s pairs) wires).value =
      (PrimeModularGates.muxBits (wires.getD s false)
        (pairs.map (fun p => wires.getD p.1 false))
        (pairs.map (fun p => wires.getD p.2 false))).value := by
  simp only [runCompiled, gatherOutputs_value]
  exact compileWordMux_matches_muxBits s pairs wires

theorem runCompiled_wordMux_steps_le (s : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileWordMux s pairs) wires).steps ≤
      2 + 7*wires.length*pairs.length + 21*pairs.length^2 + 18*pairs.length := by
  have h := runCompiled_steps_le (compileWordMux s pairs) wires
  rw [compileWordMux_length, compileWordMux_outputs_length] at h
  nlinarith

-- Output order and repeated reads are observable in values and in cost.
example : (gatherOutputs [true, false] [1,0,1]).value = [false,true,false] := by decide
example : (gatherOutputs [true, false] [1,0,1]).steps = 12 := by decide
example : (runCompiled (compileWordMux 0 [(1,3),(2,4)])
    [false, true, false, false, true]).value = [false,true] := by decide

/-! ### Full-adder netlist compilation -/

/-- Five gates matching fullAdder. Final relative outputs are sum at wire 3
and carry at wire 0. Input references may alias and are shifted after each gate. -/
def compileFullAdder (a b carry : ℕ) : CompiledWord :=
  ⟨[⟨.xor, a, b⟩, ⟨.xor, 0, carry + 1⟩, ⟨.and, a + 2, b + 2⟩,
    ⟨.and, 2, carry + 3⟩, ⟨.or, 1, 0⟩], [3, 0]⟩

@[simp] theorem compileFullAdder_length (a b carry : ℕ) :
    (compileFullAdder a b carry).gates.length = 5 := rfl

theorem compileFullAdder_wellFormed (a b carry n : ℕ)
    (ha : a < n) (hb : b < n) (hc : carry < n) :
    WellFormed n (compileFullAdder a b carry).gates := by
  simp [compileFullAdder, WellFormed]
  omega

theorem compileFullAdder_outputs_in_range (a b carry n : ℕ) :
    ∀ i ∈ (compileFullAdder a b carry).outputs,
      i < n + (compileFullAdder a b carry).gates.length := by
  simp [compileFullAdder]

theorem compileFullAdder_value (a b carry : ℕ) (wires : List Bool) :
    (runCompiled (compileFullAdder a b carry) wires).value =
      [(PrimeModularGates.fullAdder (wires.getD a false) (wires.getD b false)
        (wires.getD carry false)).value.1,
       (PrimeModularGates.fullAdder (wires.getD a false) (wires.getD b false)
        (wires.getD carry false)).value.2] := by
  rw [runCompiled_value]
  simp [compileFullAdder, readOutputs, eval, evalGate, Op.apply, List.getD,
    PrimeModularGates.fullAdder, PrimeModularGates.emitXor,
    PrimeModularGates.emitAnd, PrimeModularGates.emitOr]

/-- The executable gathered sum/carry bits satisfy binary addition. -/
theorem compileFullAdder_identity (a b carry : ℕ) (wires : List Bool) :
    (wires.getD a false).toNat + (wires.getD b false).toNat + (wires.getD carry false).toNat =
      ((runCompiled (compileFullAdder a b carry) wires).value.getD 0 false).toNat +
        2 * ((runCompiled (compileFullAdder a b carry) wires).value.getD 1 false).toNat := by
  rw [compileFullAdder_value]
  simpa using PrimeModularGates.fullAdder_identity
    (wires.getD a false) (wires.getD b false) (wires.getD carry false)

theorem compileFullAdder_preserves_inputs (a b carry : ℕ) (wires : List Bool) (i : ℕ) :
    (eval (compileFullAdder a b carry).gates wires).getD (i + 5) false = wires.getD i false :=
  eval_getD_old (compileFullAdder a b carry).gates wires i

theorem compileFullAdder_matches_gate_count (a b carry : ℕ) (wires : List Bool) :
    (compileFullAdder a b carry).gates.length =
      (PrimeModularGates.fullAdder (wires.getD a false) (wires.getD b false)
        (wires.getD carry false)).gates := rfl

theorem compileFullAdder_steps_le (a b carry : ℕ) (wires : List Bool) :
    (runCompiled (compileFullAdder a b carry) wires).steps ≤ 12*wires.length + 93 := by
  have h := runCompiled_steps_le (compileFullAdder a b carry) wires
  simp only [compileFullAdder, List.length_cons, List.length_nil] at *
  omega

-- Carry propagation and aliased inputs are both allowed by the compiler.
example : (runCompiled (compileFullAdder 0 1 2) [true,true,false]).value = [false,true] := by decide
example : (runCompiled (compileFullAdder 0 0 0) [true]).value = [true,true] := by decide

/-! ### Ripple-carry word compilation -/

theorem fullAdder_eval_sum (a b carry : ℕ) (wires : List Bool) :
    (eval (compileFullAdder a b carry).gates wires).getD 3 false =
      (PrimeModularGates.fullAdder (wires.getD a false) (wires.getD b false)
        (wires.getD carry false)).value.1 := by
  simp [compileFullAdder, eval, evalGate, Op.apply, List.getD,
    PrimeModularGates.fullAdder, PrimeModularGates.emitXor,
    PrimeModularGates.emitAnd, PrimeModularGates.emitOr]

theorem fullAdder_eval_carry (a b carry : ℕ) (wires : List Bool) :
    (eval (compileFullAdder a b carry).gates wires).getD 0 false =
      (PrimeModularGates.fullAdder (wires.getD a false) (wires.getD b false)
        (wires.getD carry false)).value.2 := by
  simp [compileFullAdder, eval, evalGate, Op.apply, List.getD,
    PrimeModularGates.fullAdder, PrimeModularGates.emitXor,
    PrimeModularGates.emitAnd, PrimeModularGates.emitOr]

/-- LSB-first ripple compilation. offset tracks shifts of original input
addresses; carry is a current-store reference. Outputs are sum bits followed
by the final carry. The empty word retains the input carry address. -/
def compileRipple (carry offset : ℕ) : List (ℕ × ℕ) → CompiledWord
  | [] => ⟨[], [carry]⟩
  | (a,b) :: pairs =>
    let head := compileFullAdder (a + offset) (b + offset) carry
    let tail := compileRipple 0 (offset + 5) pairs
    ⟨head.gates ++ tail.gates, (3 + tail.gates.length) :: tail.outputs⟩

@[simp] theorem compileRipple_length (carry offset : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileRipple carry offset pairs).gates.length = 5 * pairs.length := by
  induction pairs generalizing carry offset with
  | nil => rfl
  | cons p ps ih => simp [compileRipple, ih]; omega

@[simp] theorem compileRipple_outputs_length (carry offset : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileRipple carry offset pairs).outputs.length = pairs.length + 1 := by
  induction pairs generalizing carry offset with
  | nil => rfl
  | cons p ps ih => simp [compileRipple, ih]

theorem compileRipple_value (carry offset : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    readOutputs (eval (compileRipple carry offset pairs).gates wires)
      (compileRipple carry offset pairs).outputs =
      let result := PrimeModularGates.ripple (wires.getD carry false)
        (pairs.map (fun p => wires.getD (p.1 + offset) false))
        (pairs.map (fun p => wires.getD (p.2 + offset) false))
      result.value.1 ++ [result.value.2] := by
  induction pairs generalizing carry offset wires with
  | nil => simp [compileRipple, readOutputs, eval, PrimeModularGates.ripple]
  | cons p ps ih =>
    simp only [compileRipple, eval_append, readOutputs_cons, eval_getD_old, fullAdder_eval_sum]
    rw [ih]
    have hshift (i : ℕ) :
        (eval (compileFullAdder (p.1+offset) (p.2+offset) carry).gates wires).getD
          (i + (offset + 5)) false = wires.getD (i + offset) false := by
      simpa only [compileFullAdder_length, Nat.add_assoc] using
        eval_getD_old (compileFullAdder (p.1+offset) (p.2+offset) carry).gates wires (i+offset)
    simp only [fullAdder_eval_carry, hshift, List.map_cons, PrimeModularGates.ripple,
      List.cons_append]

theorem compileRipple_wellFormed (carry offset n : ℕ) (pairs : List (ℕ × ℕ))
    (hc : carry < n) (hp : ∀ p ∈ pairs, p.1 + offset < n ∧ p.2 + offset < n) :
    WellFormed n (compileRipple carry offset pairs).gates := by
  induction pairs generalizing carry offset n with
  | nil => trivial
  | cons p ps ih =>
    simp only [compileRipple, wellFormed_append, compileFullAdder_length]
    constructor
    · exact compileFullAdder_wellFormed _ _ _ _ (hp p (List.mem_cons_self)).1
        (hp p (List.mem_cons_self)).2 hc
    · apply ih 0 (offset + 5) (n + 5) (by omega)
      intro q hq
      have h := hp q (List.mem_cons_of_mem _ hq)
      omega

theorem compileRipple_outputs_in_range (carry offset n : ℕ) (pairs : List (ℕ × ℕ))
    (hc : carry < n) :
    ∀ i ∈ (compileRipple carry offset pairs).outputs,
      i < n + (compileRipple carry offset pairs).gates.length := by
  induction pairs generalizing carry offset n with
  | nil => simpa [compileRipple] using hc
  | cons p ps ih =>
    intro i hi
    simp only [compileRipple, List.mem_cons] at hi
    rcases hi with rfl | hi
    · simp only [compileRipple, List.length_append, compileFullAdder_length]
      omega
    · have h := ih 0 (offset+5) (n+5) (by omega) i hi
      simp only [compileRipple, List.length_append, compileFullAdder_length]
      omega

theorem runCompiled_ripple_value (carry : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileRipple carry 0 pairs) wires).value =
      let result := PrimeModularGates.ripple (wires.getD carry false)
        (pairs.map (fun p => wires.getD p.1 false)) (pairs.map (fun p => wires.getD p.2 false))
      result.value.1 ++ [result.value.2] := by
  simpa only [runCompiled_value, Nat.add_zero] using compileRipple_value carry 0 pairs wires

theorem runCompiled_ripple_steps_le (carry offset : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileRipple carry offset pairs) wires).steps ≤
      5 + wires.length + 11*wires.length*pairs.length + 55*pairs.length^2 + 33*pairs.length := by
  have h := runCompiled_steps_le (compileRipple carry offset pairs) wires
  rw [compileRipple_length, compileRipple_outputs_length] at h
  nlinarith

-- 3 + 1 in two bits produces [0,0] with final carry 1.
example : (runCompiled (compileRipple 0 0 [(1,3),(2,4)])
    [false,true,true,true,false]).value = [false,false,true] := by decide
example : (runCompiled (compileRipple 0 0 []) [true]).value = [true] := by decide
/-! ### Subtraction netlist compilation -/

/-- Complement the subtrahend using an explicit true wire, then add with carry. -/
def compileSubBit (a b carry truth : ℕ) : List Gate :=
  [⟨.xor, b, truth⟩] ++ (compileFullAdder (a+1) 0 (carry+1)).gates

@[simp] theorem compileSubBit_length (a b carry truth : ℕ) :
    (compileSubBit a b carry truth).length = 6 := rfl

theorem compileSubBit_sum (a b carry truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (eval (compileSubBit a b carry truth) wires).getD 3 false =
      (PrimeModularGates.fullAdder (wires.getD a false) (!(wires.getD b false))
        (wires.getD carry false)).value.1 := by
  simp only [compileSubBit, eval_append, fullAdder_eval_sum, eval, evalGate, Op.apply]
  rw [ht]
  simp [List.getD]

theorem compileSubBit_carry (a b carry truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (eval (compileSubBit a b carry truth) wires).getD 0 false =
      (PrimeModularGates.fullAdder (wires.getD a false) (!(wires.getD b false))
        (wires.getD carry false)).value.2 := by
  simp only [compileSubBit, eval_append, fullAdder_eval_carry, eval, evalGate, Op.apply]
  rw [ht]
  simp [List.getD]

theorem compileSubBit_wellFormed (a b carry truth n : ℕ)
    (ha : a < n) (hb : b < n) (hc : carry < n) (ht : truth < n) :
    WellFormed n (compileSubBit a b carry truth) := by
  rw [compileSubBit, wellFormed_append]
  constructor
  · simp [WellFormed, hb, ht]
  · apply compileFullAdder_wellFormed <;> simp only [List.length_cons, List.length_nil] <;> omega

/-- Six gates per bit, retaining difference bits followed by no-borrow carry.
truth is an original-store true-wire index; carry is a current-store index. -/
def compileSubtract (carry truth offset : ℕ) : List (ℕ × ℕ) → CompiledWord
  | [] => ⟨[], [carry]⟩
  | (a,b) :: pairs =>
    let head := compileSubBit (a+offset) (b+offset) carry (truth+offset)
    let tail := compileSubtract 0 truth (offset+6) pairs
    ⟨head ++ tail.gates, (3+tail.gates.length) :: tail.outputs⟩

@[simp] theorem compileSubtract_length (carry truth offset : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileSubtract carry truth offset pairs).gates.length = 6*pairs.length := by
  induction pairs generalizing carry offset with
  | nil => rfl
  | cons p ps ih => simp [compileSubtract, ih]; omega

@[simp] theorem compileSubtract_outputs_length (carry truth offset : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileSubtract carry truth offset pairs).outputs.length = pairs.length+1 := by
  induction pairs generalizing carry offset with
  | nil => rfl
  | cons p ps ih => simp [compileSubtract, ih]

theorem compileSubtract_value (carry truth offset : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool)
    (ht : wires.getD (truth+offset) false = true) :
    readOutputs (eval (compileSubtract carry truth offset pairs).gates wires)
      (compileSubtract carry truth offset pairs).outputs =
      let result := PrimeModularGates.ripple (wires.getD carry false)
        (pairs.map (fun p => wires.getD (p.1+offset) false))
        (pairs.map (fun p => !(wires.getD (p.2+offset) false)))
      result.value.1 ++ [result.value.2] := by
  induction pairs generalizing carry offset wires with
  | nil => simp [compileSubtract, readOutputs, eval, PrimeModularGates.ripple]
  | cons p ps ih =>
    have hs (i : ℕ) :
        (eval (compileSubBit (p.1+offset) (p.2+offset) carry (truth+offset)) wires).getD
          (i+(offset+6)) false = wires.getD (i+offset) false := by
      simpa only [compileSubBit_length, Nat.add_assoc] using
        eval_getD_old (compileSubBit (p.1+offset) (p.2+offset) carry (truth+offset)) wires (i+offset)
    simp only [compileSubtract, eval_append, readOutputs_cons, eval_getD_old,
      compileSubBit_sum _ _ _ _ wires ht]
    rw [ih _ _ _ (by rw [hs]; exact ht)]
    simp only [compileSubBit_carry _ _ _ _ wires ht, hs, List.map_cons,
      PrimeModularGates.ripple, List.cons_append]

theorem compileSubtract_wellFormed (carry truth offset n : ℕ) (pairs : List (ℕ × ℕ))
    (hc : carry < n) (ht : truth+offset < n)
    (hp : ∀ p ∈ pairs, p.1+offset < n ∧ p.2+offset < n) :
    WellFormed n (compileSubtract carry truth offset pairs).gates := by
  induction pairs generalizing carry offset n with
  | nil => trivial
  | cons p ps ih =>
    simp only [compileSubtract, wellFormed_append, compileSubBit_length]
    constructor
    · exact compileSubBit_wellFormed _ _ _ _ _ (hp p (List.mem_cons_self)).1
        (hp p (List.mem_cons_self)).2 hc ht
    · apply ih 0 (offset+6) (n+6) (by omega) (by omega)
      intro q hq
      have h := hp q (List.mem_cons_of_mem _ hq)
      omega

theorem compileSubtract_outputs_in_range (carry truth offset n : ℕ) (pairs : List (ℕ × ℕ))
    (hc : carry < n) :
    ∀ i ∈ (compileSubtract carry truth offset pairs).outputs,
      i < n + (compileSubtract carry truth offset pairs).gates.length := by
  induction pairs generalizing carry offset n with
  | nil => simpa [compileSubtract] using hc
  | cons p ps ih =>
    intro i hi
    simp only [compileSubtract, List.mem_cons] at hi
    rcases hi with rfl | hi
    · simp only [compileSubtract, List.length_append, compileSubBit_length]
      omega
    · have h := ih 0 (offset+6) (n+6) (by omega) i hi
      simp only [compileSubtract, List.length_append, compileSubBit_length]
      omega

theorem invertBits_eq_map_not (bits : List Bool) :
    (PrimeModularGates.invertBits bits).value = bits.map Bool.not := by
  induction bits with
  | nil => rfl
  | cons b bs ih => simp [PrimeModularGates.invertBits, PrimeModularGates.emitXor, ih]

/-- A true initial carry produces subtraction, with the same retained
no-borrow bit as subWord. The true input wire is a caller obligation. -/
theorem runCompiled_subtract_matches_subWord {width : ℕ} (truth : ℕ)
    (pairs : List (ℕ × ℕ)) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (ht : wires.getD truth false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hy : pairs.map (fun p => wires.getD p.2 false) = y.val) :
    (runCompiled (compileSubtract truth truth 0 pairs) wires).value =
      (PrimeModularGates.subWord x y).value.1.val ++ [(PrimeModularGates.subWord x y).value.2] := by
  rw [runCompiled_value, compileSubtract_value _ _ _ _ _ (by simpa using ht)]
  simp only [Nat.add_zero, ht, hx]
  have hn : pairs.map (fun p => !(wires.getD p.2 false)) = (PrimeModularGates.invertBits y.val).value := by
    rw [invertBits_eq_map_not, ← hy, List.map_map]
    rfl
  rw [hn]
  rfl

theorem runCompiled_subtract_steps_le (carry truth offset : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileSubtract carry truth offset pairs) wires).steps ≤
      5+wires.length+13*wires.length*pairs.length+78*pairs.length^2+39*pairs.length := by
  have h := runCompiled_steps_le (compileSubtract carry truth offset pairs) wires
  rw [compileSubtract_length, compileSubtract_outputs_length] at h
  nlinarith

example : (runCompiled (compileSubtract 0 0 0 [(1,3),(2,4)])
    [true,false,true,true,false]).value = [true,false,true] := by decide
example : (runCompiled (compileSubtract 0 0 0 [(1,3),(2,4)])
    [true,true,false,false,true]).value = [true,true,false] := by decide

/-! ### Zero-test netlist compilation -/

/-- Tail-first OR reduction with an explicit caller-supplied false wire. -/
def compileAny (falseWire : ℕ) : List ℕ → List Gate × ℕ
  | [] => ([], falseWire)
  | i :: inputs =>
    let tail := compileAny falseWire inputs
    (tail.1 ++ [⟨.or, i + tail.1.length, tail.2⟩], 0)

@[simp] theorem compileAny_length (falseWire : ℕ) (inputs : List ℕ) :
    (compileAny falseWire inputs).1.length = inputs.length := by
  induction inputs with
  | nil => rfl
  | cons i inputs ih => simp [compileAny, ih]

theorem compileAny_value (falseWire : ℕ) (inputs : List ℕ) (wires : List Bool)
    (hz : wires.getD falseWire false = false) :
    (eval (compileAny falseWire inputs).1 wires).getD (compileAny falseWire inputs).2 false =
      (PrimeModularGates.anyBits (inputs.map (fun i => wires.getD i false))).value := by
  induction inputs with
  | nil => simpa [compileAny, eval, PrimeModularGates.anyBits] using hz
  | cons i inputs ih =>
    simp only [compileAny, eval_append, eval, evalGate, Op.apply, List.getD_cons_zero, eval_getD_old]
    simpa [List.getD, PrimeModularGates.anyBits, PrimeModularGates.emitOr] using
      congrArg (fun b => wires.getD i false || b) ih

theorem compileAny_valid (falseWire n : ℕ) (inputs : List ℕ)
    (hz : falseWire < n) (hi : ∀ i ∈ inputs, i < n) :
    WellFormed n (compileAny falseWire inputs).1 ∧
      (compileAny falseWire inputs).2 < n + (compileAny falseWire inputs).1.length := by
  induction inputs with
  | nil => simpa [compileAny, WellFormed] using hz
  | cons i inputs ih =>
    have ht := ih (by intro j hj; exact hi j (List.mem_cons_of_mem i hj))
    have hx := hi i List.mem_cons_self
    simp only [compileAny, wellFormed_append, List.length_append, List.length_cons, List.length_nil]
    constructor
    · exact ⟨ht.1, by exact ⟨by dsimp; omega, ht.2, trivial⟩⟩
    · omega

/-- Zero test with explicit false/true input wires; construction and input preparation
are excluded from the evaluator cost. -/
def compileZero (falseWire truth : ℕ) (inputs : List ℕ) : CompiledWord :=
  let any := compileAny falseWire inputs
  ⟨any.1 ++ [⟨.xor, any.2, truth + any.1.length⟩], [0]⟩

@[simp] theorem compileZero_length (falseWire truth : ℕ) (inputs : List ℕ) :
    (compileZero falseWire truth inputs).gates.length = inputs.length + 1 := by
  simp [compileZero]

theorem compileZero_value (falseWire truth : ℕ) (inputs : List ℕ) (wires : List Bool)
    (hz : wires.getD falseWire false = false) (ht : wires.getD truth false = true) :
    (runCompiled (compileZero falseWire truth inputs) wires).value =
      [(PrimeModularGates.zeroBits (inputs.map (fun i => wires.getD i false))).value] := by
  rw [runCompiled_value]
  simp only [compileZero, readOutputs, List.map_cons, List.map_nil, eval_append, eval,
    evalGate, Op.apply]
  simp only [List.getD_cons_zero, eval_getD_old, compileAny_value falseWire inputs wires hz, ht]
  rfl

theorem compileZero_valid (falseWire truth n : ℕ) (inputs : List ℕ)
    (hz : falseWire < n) (ht : truth < n) (hi : ∀ i ∈ inputs, i < n) :
    WellFormed n (compileZero falseWire truth inputs).gates ∧
      ∀ i ∈ (compileZero falseWire truth inputs).outputs,
        i < n + (compileZero falseWire truth inputs).gates.length := by
  have ha := compileAny_valid falseWire n inputs hz hi
  simp only [compileZero, wellFormed_append]
  constructor
  · exact ⟨ha.1, by exact ⟨ha.2, by dsimp; omega, trivial⟩⟩
  · simp

theorem compileZero_steps_le (falseWire truth : ℕ) (inputs : List ℕ) (wires : List Bool) :
    (runCompiled (compileZero falseWire truth inputs) wires).steps ≤
      13 + 3*wires.length + 2*wires.length*inputs.length + 2*inputs.length^2 + 10*inputs.length := by
  have h := runCompiled_steps_le (compileZero falseWire truth inputs) wires
  rw [compileZero_length] at h
  simp only [compileZero, List.length_cons, List.length_nil] at h
  simp only [compileZero]
  nlinarith

theorem compileZero_correct (falseWire truth : ℕ) (inputs : List ℕ) (wires : List Bool)
    (hz : wires.getD falseWire false = false) (ht : wires.getD truth false = true) :
    (runCompiled (compileZero falseWire truth inputs) wires).value = [true] ↔
      PrimeModularGates.decode (inputs.map (fun i => wires.getD i false)) = 0 := by
  rw [compileZero_value falseWire truth inputs wires hz ht]
  simp only [List.cons.injEq, and_true]
  exact PrimeModularGates.zeroBits_correct _

example : (runCompiled (compileZero 0 1 [2,3]) [false,true,false,false]).value = [true] := by decide
example : (runCompiled (compileZero 0 1 [2,3]) [false,true,false,true]).value = [false] := by decide
example : (runCompiled (compileZero 0 1 []) [false,true]).value = [true] := by decide

end TensorBoundaryBounds.BooleanNetlist
