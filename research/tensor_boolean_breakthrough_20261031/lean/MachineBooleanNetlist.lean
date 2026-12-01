import MachinePrimeModularGates

/-!
# Counted list-backed Boolean netlist evaluator

Wire zero is the newest wire; each gate prepends its result. Costs count one
unit per visited list node, one Boolean operation, one gate dispatch and one
list-cell insertion. The terminal dispatch also costs one. This is an explicit
abstract-step model, not a bit-level bound for index arithmetic, allocator or
Lean runtime. The module also compiles the complete Howell circuit and provides
a canonical materialized-word entry point with a separate copy counter. Circuit
construction, input acquisition and concrete runtime refinement remain outside
those counters. Fixed-width encodings account for bit payload, not heap layout.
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

/-! ### Modular-negation netlist compilation -/

/-- The zero flag is computed before subtraction; the latter preserves it
at its gate-count offset. Constants are supplied as input wires. -/
def modNegZero (falseWire truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  compileZero falseWire truth (pairs.map Prod.snd)

def modNegSub (falseWire truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  compileSubtract (truth + (modNegZero falseWire truth pairs).gates.length)
    truth (modNegZero falseWire truth pairs).gates.length pairs

def modNegMux (falseWire truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  let z := modNegZero falseWire truth pairs
  let s := modNegSub falseWire truth pairs
  compileWordMux s.gates.length ((s.outputs.take pairs.length).map
    (fun i => (falseWire + z.gates.length + s.gates.length, i)))

def compileModNeg (falseWire truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  let z := modNegZero falseWire truth pairs
  let s := modNegSub falseWire truth pairs
  let m := modNegMux falseWire truth pairs
  ⟨z.gates ++ s.gates ++ m.gates, m.outputs⟩

@[simp] theorem modNegZero_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (modNegZero f t pairs).gates.length = pairs.length + 1 := by simp [modNegZero]
@[simp] theorem modNegSub_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (modNegSub f t pairs).gates.length = 6*pairs.length := by simp [modNegSub]
@[simp] theorem modNegSub_outputs_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (modNegSub f t pairs).outputs.length = pairs.length+1 := by simp [modNegSub]
@[simp] theorem modNegMux_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (modNegMux f t pairs).gates.length = 3*pairs.length := by simp [modNegMux]
@[simp] theorem compileModNeg_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileModNeg f t pairs).gates.length = 10*pairs.length+1 := by
  simp [compileModNeg]; omega
@[simp] theorem compileModNeg_outputs_length (f t : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileModNeg f t pairs).outputs.length = pairs.length := by
  simp [compileModNeg, modNegMux]

theorem modNegZero_value (f t : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    (eval (modNegZero f t pairs).gates wires).getD 0 false =
      (PrimeModularGates.zeroBits (pairs.map (fun p => wires.getD p.2 false))).value := by
  have h := compileZero_value f t (pairs.map Prod.snd) wires hf ht
  rw [runCompiled_value] at h
  simpa [modNegZero, compileZero, readOutputs, List.map_map, Function.comp_def] using h

theorem modNegSub_value {width : ℕ} (f t : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool)
    (a x : PrimeModularGates.Word width)
    (ht : wires.getD t false = true)
    (ha : pairs.map (fun p => wires.getD p.1 false) = a.val)
    (hx : pairs.map (fun p => wires.getD p.2 false) = x.val) :
    readOutputs (eval (modNegSub f t pairs).gates
      (eval (modNegZero f t pairs).gates wires)) (modNegSub f t pairs).outputs =
      (PrimeModularGates.subWord a x).value.1.val ++ [(PrimeModularGates.subWord a x).value.2] := by
  rw [modNegSub, compileSubtract_value _ _ _ _ _ (by rw [eval_getD_old]; exact ht)]
  simp only [eval_getD_old, ht, ha]
  have hn : pairs.map (fun p => !(wires.getD p.2 false)) =
      (PrimeModularGates.invertBits x.val).value := by
    rw [invertBits_eq_map_not, ← hx, List.map_map]
    rfl
  rw [hn]
  rfl

theorem compileModNeg_value {width : ℕ} (f t : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool)
    (a x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ha : pairs.map (fun p => wires.getD p.1 false) = a.val)
    (hx : pairs.map (fun p => wires.getD p.2 false) = x.val) :
    (runCompiled (compileModNeg f t pairs) wires).value =
      if (PrimeModularGates.zeroWord x).value then List.replicate width false
      else (PrimeModularGates.subWord a x).value.1.val := by
  have hw : pairs.length = width := by
    have h := congrArg List.length hx
    simpa only [List.length_map, x.property] using h
  have hs := modNegSub_value f t pairs wires a x ht ha hx
  have hd : readOutputs (eval (modNegSub f t pairs).gates
      (eval (modNegZero f t pairs).gates wires))
      ((modNegSub f t pairs).outputs.take pairs.length) =
      (PrimeModularGates.subWord a x).value.1.val := by
    rw [readOutputs, List.map_take, ← readOutputs, hs, hw]
    simpa only [(PrimeModularGates.subWord a x).value.1.property] using
      (List.take_left (l₁ := (PrimeModularGates.subWord a x).value.1.val)
        (l₂ := [(PrimeModularGates.subWord a x).value.2]))
  rw [runCompiled_value]
  simp only [compileModNeg, eval_append, modNegMux, compileWordMux_value, List.map_map]
  have hflag := modNegZero_value f t pairs wires hf ht
  have hshift : (eval (modNegSub f t pairs).gates (eval (modNegZero f t pairs).gates wires)).getD
      (modNegSub f t pairs).gates.length false =
      (eval (modNegZero f t pairs).gates wires).getD 0 false := by
    simpa only [Nat.zero_add] using eval_getD_old (modNegSub f t pairs).gates
      (eval (modNegZero f t pairs).gates wires) 0
  rw [hshift]
  rw [hflag, hx]
  simp only [Function.comp_def, eval_getD_old, hf]
  cases hz : (PrimeModularGates.zeroWord x).value
  · change (PrimeModularGates.zeroBits x.val).value = false at hz
    simpa only [readOutputs, hz, Bool.false_eq_true, ↓reduceIte] using hd
  · simp [PrimeModularGates.zeroWord] at hz
    simp [hz, hw]

theorem compileModNeg_valid (f t n : ℕ) (pairs : List (ℕ × ℕ))
    (hf : f < n) (ht : t < n) (hp : ∀ p ∈ pairs, p.1 < n ∧ p.2 < n) :
    WellFormed n (compileModNeg f t pairs).gates ∧
      ∀ i ∈ (compileModNeg f t pairs).outputs,
        i < n + (compileModNeg f t pairs).gates.length := by
  have hz : WellFormed n (modNegZero f t pairs).gates := by
    apply (compileZero_valid f t n (pairs.map Prod.snd) hf ht ?_).1
    intro i hi
    obtain ⟨p, hmem, rfl⟩ := List.mem_map.mp hi
    exact (hp p hmem).2
  have hs : WellFormed (n + (modNegZero f t pairs).gates.length)
      (modNegSub f t pairs).gates := by
    apply compileSubtract_wellFormed <;> try omega
    intro p hmem
    have h := hp p hmem
    omega
  have ho : ∀ i ∈ (modNegSub f t pairs).outputs,
      i < n + (modNegZero f t pairs).gates.length + (modNegSub f t pairs).gates.length := by
    apply compileSubtract_outputs_in_range
    omega
  have hm : WellFormed (n + (modNegZero f t pairs).gates.length + (modNegSub f t pairs).gates.length)
      (modNegMux f t pairs).gates := by
    apply compileWordMux_wellFormed
    · omega
    · intro p hmem
      obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hmem
      have h := ho i (List.mem_of_mem_take hi)
      constructor <;> dsimp <;> omega
  constructor
  · simpa only [compileModNeg, wellFormed_append, List.length_append, Nat.add_assoc] using
      And.intro (And.intro hz hs) hm
  · intro i hi
    have h := compileWordMux_outputs_in_range
      (modNegSub f t pairs).gates.length
      (n + (modNegZero f t pairs).gates.length + (modNegSub f t pairs).gates.length)
      (((modNegSub f t pairs).outputs.take pairs.length).map
        (fun j => (f + (modNegZero f t pairs).gates.length + (modNegSub f t pairs).gates.length, j))) i hi
    simpa only [compileModNeg, List.length_append, Nat.add_assoc, modNegMux] using h

theorem compileModNeg_steps_le (f t : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileModNeg f t pairs) wires).steps ≤
      9 + 2*wires.length + 21*wires.length*pairs.length + 210*pairs.length^2 + 94*pairs.length := by
  have h := runCompiled_steps_le (compileModNeg f t pairs) wires
  rw [compileModNeg_length, compileModNeg_outputs_length] at h
  nlinarith

theorem encode_zero_replicate (width : ℕ) :
    PrimeModularGates.encode width 0 = List.replicate width false := by
  induction width with
  | zero => rfl
  | succ w ih => simp [PrimeModularGates.encode, ih, List.replicate_succ]

theorem compileModNeg_matches_modNegWord {width : ℕ} (f t modulus : ℕ)
    (pairs : List (ℕ × ℕ)) (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hm : pairs.map (fun p => wires.getD p.1 false) = (PrimeModularGates.ofNatWord width modulus).val)
    (hx : pairs.map (fun p => wires.getD p.2 false) = x.val) :
    (runCompiled (compileModNeg f t pairs) wires).value =
      (PrimeModularGates.modNegWord modulus x).value.val := by
  rw [compileModNeg_value f t pairs wires (PrimeModularGates.ofNatWord width modulus) x hf ht hm hx]
  simp only [PrimeModularGates.modNegWord, PrimeModularGates.muxWord_value]
  split <;> simp_all [PrimeModularGates.ofNatWord, encode_zero_replicate]

theorem compileModNeg_nat {width : ℕ} (f t modulus : ℕ)
    (pairs : List (ℕ × ℕ)) (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hm : pairs.map (fun p => wires.getD p.1 false) = (PrimeModularGates.ofNatWord width modulus).val)
    (hx : pairs.map (fun p => wires.getD p.2 false) = x.val)
    (hPositive : 0 < modulus) (hWidth : modulus < 2^width)
    (hReduced : PrimeModularGates.wordNat x < modulus) :
    PrimeModularGates.decode (runCompiled (compileModNeg f t pairs) wires).value =
      (modulus - PrimeModularGates.wordNat x) % modulus := by
  rw [compileModNeg_matches_modNegWord f t modulus pairs wires x hf ht hm hx]
  exact PrimeModularGates.modNegWord_nat x hPositive hWidth hReduced

example : (runCompiled (compileModNeg 0 1 [(2,5),(3,6),(4,7)])
    [false,true,true,false,true,false,true,false]).value = [true,true,false] := by decide
example : (runCompiled (compileModNeg 0 1 [(2,5),(3,6),(4,7)])
    [false,true,true,false,true,false,false,false]).value = [false,false,false] := by decide

/-! ### Conditional reduction netlist compilation -/

def reductionSub (truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  compileSubtract truth truth 0 pairs

/-- Address of the retained no-borrow output, including the empty-word case. -/
def reductionCarry (truth : ℕ) (pairs : List (ℕ × ℕ)) : ℕ :=
  (reductionSub truth pairs).outputs[pairs.length]'(by simp [reductionSub])

def reductionPairs (truth : ℕ) (pairs : List (ℕ × ℕ)) : List (ℕ × ℕ) :=
  ((reductionSub truth pairs).outputs.take pairs.length).zip
    (pairs.map (fun p => p.1 + (reductionSub truth pairs).gates.length))

/-- One conditional subtraction. The modulus and true wire are input data;
netlist construction and input preparation are outside execution cost. -/
def compileReduce (truth : ℕ) (pairs : List (ℕ × ℕ)) : CompiledWord :=
  let s := reductionSub truth pairs
  let m := compileWordMux (reductionCarry truth pairs) (reductionPairs truth pairs)
  ⟨s.gates ++ m.gates, m.outputs⟩

@[simp] theorem reductionPairs_length (t : ℕ) (pairs : List (ℕ × ℕ)) :
    (reductionPairs t pairs).length = pairs.length := by
  simp [reductionPairs, reductionSub]
@[simp] theorem compileReduce_length (t : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileReduce t pairs).gates.length = 9*pairs.length := by
  simp [compileReduce, reductionSub]; omega
@[simp] theorem compileReduce_outputs_length (t : ℕ) (pairs : List (ℕ × ℕ)) :
    (compileReduce t pairs).outputs.length = pairs.length := by simp [compileReduce]

theorem reductionCarry_value {width : ℕ} (t : ℕ) (pairs : List (ℕ × ℕ))
    (wires : List Bool) (x m : PrimeModularGates.Word width)
    (ht : wires.getD t false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hm : pairs.map (fun p => wires.getD p.2 false) = m.val) :
    (eval (reductionSub t pairs).gates wires).getD (reductionCarry t pairs) false =
      (PrimeModularGates.subWord x m).value.2 := by
  have hw : pairs.length = width := by
    simpa only [List.length_map, x.property] using congrArg List.length hx
  have h := runCompiled_subtract_matches_subWord t pairs wires x m ht hx hm
  rw [runCompiled_value] at h
  have hlast := congrArg (fun l : List Bool => l[pairs.length]?) h
  have hi : pairs.length < (compileSubtract t t 0 pairs).outputs.length := by simp
  simp only [readOutputs, List.getElem?_map] at hlast
  rw [List.getElem?_eq_getElem hi] at hlast
  rw [List.getElem?_append_right (by simp [(PrimeModularGates.subWord x m).value.1.property, hw])] at hlast
  simpa [reductionCarry, reductionSub, hw, (PrimeModularGates.subWord x m).value.1.property] using hlast

theorem compileWordMux_zip_value (s : ℕ) (xs ys : List ℕ) (wires : List Bool)
    (hl : xs.length = ys.length) :
    readOutputs (eval (compileWordMux s (xs.zip ys)).gates wires)
      (compileWordMux s (xs.zip ys)).outputs =
      if wires.getD s false then readOutputs wires xs else readOutputs wires ys := by
  rw [← run_value, compileWordMux_matches_muxBits]
  have hx : (xs.zip ys).map (fun p => wires.getD p.1 false) = readOutputs wires xs := by
    rw [show (fun p : ℕ × ℕ => wires.getD p.1 false) = (fun i => wires.getD i false) ∘ Prod.fst from rfl,
      ← List.map_map, List.map_fst_zip (by omega)]
    rfl
  have hy : (xs.zip ys).map (fun p => wires.getD p.2 false) = readOutputs wires ys := by
    rw [show (fun p : ℕ × ℕ => wires.getD p.2 false) = (fun i => wires.getD i false) ∘ Prod.snd from rfl,
      ← List.map_map, List.map_snd_zip (by omega)]
    rfl
  rw [hx, hy, PrimeModularGates.muxBits_value _ _ _ (by simpa [readOutputs] using hl)]

theorem compileReduce_value {width : ℕ} (t : ℕ) (pairs : List (ℕ × ℕ))
    (wires : List Bool) (x m : PrimeModularGates.Word width)
    (ht : wires.getD t false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hm : pairs.map (fun p => wires.getD p.2 false) = m.val) :
    (runCompiled (compileReduce t pairs) wires).value =
      if (PrimeModularGates.subWord x m).value.2 then
        (PrimeModularGates.subWord x m).value.1.val else x.val := by
  have hw : pairs.length = width := by
    simpa only [List.length_map, x.property] using congrArg List.length hx
  have hs := runCompiled_subtract_matches_subWord t pairs wires x m ht hx hm
  rw [runCompiled_value] at hs
  have hd : readOutputs (eval (reductionSub t pairs).gates wires)
      ((reductionSub t pairs).outputs.take pairs.length) = (PrimeModularGates.subWord x m).value.1.val := by
    rw [readOutputs, List.map_take, ← readOutputs, reductionSub, hs, hw]
    simpa only [(PrimeModularGates.subWord x m).value.1.property] using
      (List.take_left (l₁ := (PrimeModularGates.subWord x m).value.1.val)
        (l₂ := [(PrimeModularGates.subWord x m).value.2]))
  rw [runCompiled_value]
  simp only [compileReduce, eval_append, reductionPairs]
  rw [compileWordMux_zip_value _ _ _ _ (by simp [reductionSub]),
    reductionCarry_value t pairs wires x m ht hx hm, hd]
  simp only [readOutputs, List.map_map, Function.comp_def, eval_getD_old, hx]

theorem compileReduce_valid (t n : ℕ) (pairs : List (ℕ × ℕ))
    (ht : t < n) (hp : ∀ p ∈ pairs, p.1 < n ∧ p.2 < n) :
    WellFormed n (compileReduce t pairs).gates ∧
      ∀ i ∈ (compileReduce t pairs).outputs,
        i < n + (compileReduce t pairs).gates.length := by
  have hs : WellFormed n (reductionSub t pairs).gates := by
    exact compileSubtract_wellFormed t t 0 n pairs ht (by simpa using ht)
      (by simpa only [Nat.add_zero] using hp)
  have ho : ∀ i ∈ (reductionSub t pairs).outputs,
      i < n + (reductionSub t pairs).gates.length :=
    compileSubtract_outputs_in_range t t 0 n pairs ht
  have hc : reductionCarry t pairs < n + (reductionSub t pairs).gates.length :=
    ho _ (List.getElem_mem _)
  have hm : WellFormed (n + (reductionSub t pairs).gates.length)
      (compileWordMux (reductionCarry t pairs) (reductionPairs t pairs)).gates := by
    apply compileWordMux_wellFormed _ _ _ hc
    intro p hmem
    have hleft : p.1 ∈ (reductionPairs t pairs).map Prod.fst := List.mem_map.mpr ⟨p, hmem, rfl⟩
    have hright : p.2 ∈ (reductionPairs t pairs).map Prod.snd := List.mem_map.mpr ⟨p, hmem, rfl⟩
    simp only [reductionPairs] at hleft hright
    rw [List.map_fst_zip (by simp [reductionSub])] at hleft
    rw [List.map_snd_zip (by simp [reductionSub])] at hright
    obtain ⟨q, hq, heq⟩ := List.mem_map.mp hright
    have hqbound := (hp q hq).1
    exact ⟨ho _ (List.mem_of_mem_take hleft), by omega⟩
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hs, hm⟩
  · intro i hi
    have h := compileWordMux_outputs_in_range (reductionCarry t pairs)
      (n + (reductionSub t pairs).gates.length) (reductionPairs t pairs) i hi
    simpa only [compileReduce, List.length_append, Nat.add_assoc] using h

theorem compileReduce_steps_le (t : ℕ) (pairs : List (ℕ × ℕ)) (wires : List Bool) :
    (runCompiled (compileReduce t pairs) wires).steps ≤
      2 + 19*wires.length*pairs.length + 171*pairs.length^2 + 48*pairs.length := by
  have h := runCompiled_steps_le (compileReduce t pairs) wires
  rw [compileReduce_length, compileReduce_outputs_length] at h
  nlinarith

theorem compileReduce_nat {width : ℕ} (t : ℕ) (pairs : List (ℕ × ℕ))
    (wires : List Bool) (x m : PrimeModularGates.Word width)
    (ht : wires.getD t false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hm : pairs.map (fun p => wires.getD p.2 false) = m.val)
    (_hPositive : 0 < PrimeModularGates.wordNat m)
    (hRange : PrimeModularGates.wordNat x < 2 * PrimeModularGates.wordNat m) :
    PrimeModularGates.decode (runCompiled (compileReduce t pairs) wires).value =
      PrimeModularGates.wordNat x % PrimeModularGates.wordNat m := by
  rw [compileReduce_value t pairs wires x m ht hx hm]
  by_cases hle : PrimeModularGates.wordNat m ≤ PrimeModularGates.wordNat x
  · have hc := (PrimeModularGates.subWord_carry_eq_true_iff x m).mpr hle
    simp only [hc, ↓reduceIte]
    change PrimeModularGates.wordNat (PrimeModularGates.subWord x m).value.1 = _
    rw [PrimeModularGates.subWord_nat_of_le x m hle, Nat.mod_eq_sub_mod hle,
      Nat.mod_eq_of_lt (by omega)]
  · have hc : (PrimeModularGates.subWord x m).value.2 = false := by
      cases h : (PrimeModularGates.subWord x m).value.2
      · rfl
      · exact (hle ((PrimeModularGates.subWord_carry_eq_true_iff x m).mp h)).elim
    simp only [hc, Bool.false_eq_true, ↓reduceIte]
    change PrimeModularGates.wordNat x = _
    exact (Nat.mod_eq_of_lt (by omega)).symm

example : (runCompiled (compileReduce 0 [(1,4),(2,5),(3,6)])
    [true,true,true,true,true,false,true]).value = [false,true,false] := by decide
example : (runCompiled (compileReduce 0 [(1,4),(2,5),(3,6)])
    [true,false,true,false,true,false,true]).value = [false,true,false] := by decide
example : (runCompiled (compileReduce 0 [(1,4),(2,5),(3,6)])
    [true,true,false,true,true,false,true]).value = [false,false,false] := by decide

example : (runCompiled (compileReduce 0 []) [true]).value = [] := by decide

/-! ### Modular-addition netlist compilation -/

def modAddPairs (f : ℕ) (pairs : List (ℕ × ℕ)) (modulusInputs : List ℕ) : List (ℕ × ℕ) :=
  ((compileRipple f 0 pairs).outputs.take pairs.length).zip
    (modulusInputs.map (fun i => i + (compileRipple f 0 pairs).gates.length))

/-- Add then reduce, using caller-supplied modulus and Boolean constants.
The numeric specification retains the capacity needed to avoid word overflow. -/
def compileModAdd (f t : ℕ) (pairs : List (ℕ × ℕ)) (modulusInputs : List ℕ) : CompiledWord :=
  let a := compileRipple f 0 pairs
  let r := compileReduce (t + a.gates.length) (modAddPairs f pairs modulusInputs)
  ⟨a.gates ++ r.gates, r.outputs⟩

@[simp] theorem modAddPairs_length (f : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (hl : mi.length = pairs.length) : (modAddPairs f pairs mi).length = pairs.length := by
  simp [modAddPairs, hl]

theorem compileModAdd_length (f t : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (hl : mi.length = pairs.length) : (compileModAdd f t pairs mi).gates.length = 14*pairs.length := by
  simp [compileModAdd, modAddPairs_length f pairs mi hl]; omega

theorem compileModAdd_outputs_length (f t : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (hl : mi.length = pairs.length) : (compileModAdd f t pairs mi).outputs.length = pairs.length := by
  simp [compileModAdd, modAddPairs_length f pairs mi hl]

theorem compileRipple_matches_addWord {width : ℕ} (f : ℕ) (pairs : List (ℕ × ℕ))
    (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hy : pairs.map (fun p => wires.getD p.2 false) = y.val) :
    readOutputs (eval (compileRipple f 0 pairs).gates wires)
      ((compileRipple f 0 pairs).outputs.take pairs.length) = (PrimeModularGates.addWord x y).value.val := by
  have hw : pairs.length = width := by
    simpa only [List.length_map, x.property] using congrArg List.length hx
  rw [readOutputs, List.map_take, ← readOutputs, compileRipple_value]
  simp only [Nat.add_zero, hf, hx, hy]
  have hlen : (PrimeModularGates.ripple false x.val y.val).value.1.length = pairs.length := by
    rw [PrimeModularGates.ripple_length _ _ _ (by rw [x.property, y.property]), x.property, hw]
  simpa only [hlen, PrimeModularGates.addWord] using
    (List.take_left (l₁ := (PrimeModularGates.ripple false x.val y.val).value.1)
      (l₂ := [(PrimeModularGates.ripple false x.val y.val).value.2]))

theorem modAddPairs_values {width : ℕ} (f : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (wires : List Bool) (x y m : PrimeModularGates.Word width)
    (hf : wires.getD f false = false)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hy : pairs.map (fun p => wires.getD p.2 false) = y.val)
    (hm : readOutputs wires mi = m.val) :
    let w := eval (compileRipple f 0 pairs).gates wires
    (modAddPairs f pairs mi).map (fun p => w.getD p.1 false) = (PrimeModularGates.addWord x y).value.val ∧
    (modAddPairs f pairs mi).map (fun p => w.getD p.2 false) = m.val := by
  have hw : pairs.length = width := by
    simpa only [List.length_map, x.property] using congrArg List.length hx
  have hl : mi.length = pairs.length := by
    have h := congrArg List.length hm
    simpa only [readOutputs, List.length_map, m.property, hw] using h
  dsimp only
  constructor
  · rw [show (fun p : ℕ × ℕ => (eval (compileRipple f 0 pairs).gates wires).getD p.1 false) =
        (fun i => (eval (compileRipple f 0 pairs).gates wires).getD i false) ∘ Prod.fst from rfl,
      ← List.map_map, modAddPairs, List.map_fst_zip (by simp [hl])]
    exact compileRipple_matches_addWord f pairs wires x y hf hx hy
  · rw [show (fun p : ℕ × ℕ => (eval (compileRipple f 0 pairs).gates wires).getD p.2 false) =
        (fun i => (eval (compileRipple f 0 pairs).gates wires).getD i false) ∘ Prod.snd from rfl,
      ← List.map_map, modAddPairs, List.map_snd_zip (by simp [hl])]
    simpa only [readOutputs, List.map_map, Function.comp_def, eval_getD_old] using hm

theorem compileModAdd_matches_modAddWord {width : ℕ} (f t modulus : ℕ)
    (pairs : List (ℕ × ℕ)) (mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hy : pairs.map (fun p => wires.getD p.2 false) = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    (runCompiled (compileModAdd f t pairs mi) wires).value =
      (PrimeModularGates.modAddWord modulus x y).value.val := by
  have hv := modAddPairs_values f pairs mi wires x y (PrimeModularGates.ofNatWord width modulus) hf hx hy hm
  have hr := compileReduce_value (t + (compileRipple f 0 pairs).gates.length) (modAddPairs f pairs mi)
    (eval (compileRipple f 0 pairs).gates wires) (PrimeModularGates.addWord x y).value
    (PrimeModularGates.ofNatWord width modulus) (by rw [eval_getD_old]; exact ht) hv.1 hv.2
  rw [runCompiled_value] at hr ⊢
  simp only [compileModAdd, eval_append]
  rw [hr, PrimeModularGates.modAddWord_value]
  split <;> rfl

theorem compileModAdd_nat {width : ℕ} (f t modulus : ℕ)
    (pairs : List (ℕ × ℕ)) (mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : pairs.map (fun p => wires.getD p.1 false) = x.val)
    (hy : pairs.map (fun p => wires.getD p.2 false) = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val)
    (hPositive : 0 < modulus) (hCapacity : 2*modulus ≤ 2^width)
    (hxr : PrimeModularGates.wordNat x < modulus) (hyr : PrimeModularGates.wordNat y < modulus) :
    PrimeModularGates.decode (runCompiled (compileModAdd f t pairs mi) wires).value =
      (PrimeModularGates.wordNat x + PrimeModularGates.wordNat y) % modulus := by
  rw [compileModAdd_matches_modAddWord f t modulus pairs mi wires x y hf ht hx hy hm]
  exact PrimeModularGates.modAddWord_nat x y hPositive hCapacity hxr hyr

theorem compileModAdd_valid (f t n : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (hl : mi.length = pairs.length) (hf : f < n) (ht : t < n)
    (hp : ∀ p ∈ pairs, p.1 < n ∧ p.2 < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileModAdd f t pairs mi).gates ∧
      ∀ i ∈ (compileModAdd f t pairs mi).outputs,
        i < n + (compileModAdd f t pairs mi).gates.length := by
  have ha := compileRipple_wellFormed f 0 n pairs hf (by simpa only [Nat.add_zero] using hp)
  have ho := compileRipple_outputs_in_range f 0 n pairs hf
  have hr := compileReduce_valid (t + (compileRipple f 0 pairs).gates.length)
    (n + (compileRipple f 0 pairs).gates.length) (modAddPairs f pairs mi) (by omega) ?_
  · constructor
    · exact (wellFormed_append _ _ _).mpr ⟨ha, hr.1⟩
    · intro i hi
      have h := hr.2 i hi
      simpa only [compileModAdd, List.length_append, Nat.add_assoc] using h
  · intro p hmem
    have hleft : p.1 ∈ (modAddPairs f pairs mi).map Prod.fst := List.mem_map.mpr ⟨p, hmem, rfl⟩
    have hright : p.2 ∈ (modAddPairs f pairs mi).map Prod.snd := List.mem_map.mpr ⟨p, hmem, rfl⟩
    simp only [modAddPairs] at hleft hright
    rw [List.map_fst_zip (by simp [hl])] at hleft
    rw [List.map_snd_zip (by simp [hl])] at hright
    obtain ⟨j, hj, heq⟩ := List.mem_map.mp hright
    have hjbound := hm j hj
    exact ⟨ho _ (List.mem_of_mem_take hleft), by omega⟩

theorem compileModAdd_steps_le (f t : ℕ) (pairs : List (ℕ × ℕ)) (mi : List ℕ)
    (wires : List Bool) (hl : mi.length = pairs.length) :
    (runCompiled (compileModAdd f t pairs mi) wires).steps ≤
      2 + 29*wires.length*pairs.length + 406*pairs.length^2 + 73*pairs.length := by
  have h := runCompiled_steps_le (compileModAdd f t pairs mi) wires
  rw [compileModAdd_length f t pairs mi hl, compileModAdd_outputs_length f t pairs mi hl] at h
  nlinarith

-- Three-bit words, modulus three: 2+2 reduces to one, 0+1 stays one.
example : (runCompiled (compileModAdd 0 1 [(2,5),(3,6),(4,7)] [8,9,10])
    [false,true,false,true,false,false,true,false,true,true,false]).value = [true,false,false] := by decide
example : (runCompiled (compileModAdd 0 1 [(2,5),(3,6),(4,7)] [8,9,10])
    [false,true,false,false,false,true,false,false,true,true,false]).value = [true,false,false] := by decide
example : (runCompiled (compileModAdd 0 1 [(2,5),(3,6),(4,7)] [8,9,10])
    [false,true,false,true,false,true,false,false,true,true,false]).value = [false,false,false] := by decide
example : (runCompiled (compileModAdd 0 1 [] []) [false,true]).value = [] := by decide

/-! ### Modular-subtraction netlist compilation -/

theorem readZip_left (xs ys : List ℕ) (wires : List Bool) (hl : xs.length ≤ ys.length) :
    (xs.zip ys).map (fun p => wires.getD p.1 false) = readOutputs wires xs := by
  rw [show (fun p : ℕ × ℕ => wires.getD p.1 false) = (fun i => wires.getD i false) ∘ Prod.fst from rfl,
    ← List.map_map, List.map_fst_zip hl]
  rfl

theorem readZip_right (xs ys : List ℕ) (wires : List Bool) (hl : ys.length ≤ xs.length) :
    (xs.zip ys).map (fun p => wires.getD p.2 false) = readOutputs wires ys := by
  rw [show (fun p : ℕ × ℕ => wires.getD p.2 false) = (fun i => wires.getD i false) ∘ Prod.snd from rfl,
    ← List.map_map, List.map_snd_zip hl]
  rfl

theorem readOutputs_shift (gates : List Gate) (wires : List Bool) (inputs : List ℕ) :
    readOutputs (eval gates wires) (inputs.map (fun i => i + gates.length)) = readOutputs wires inputs := by
  simp only [readOutputs, List.map_map, Function.comp_def, eval_getD_old]

def subNeg (f t : ℕ) (ys mi : List ℕ) : CompiledWord := compileModNeg f t (mi.zip ys)

def subAddPairs (f t : ℕ) (xs ys mi : List ℕ) : List (ℕ × ℕ) :=
  (xs.map (fun i => i + (subNeg f t ys mi).gates.length)).zip (subNeg f t ys mi).outputs

/-- Modular subtraction through negation and addition. Modulus and Boolean
constants are caller inputs; construction/preparation costs are excluded. -/
def compileModSub (f t : ℕ) (xs ys mi : List ℕ) : CompiledWord :=
  let n := subNeg f t ys mi
  let a := compileModAdd (f+n.gates.length) (t+n.gates.length)
    (subAddPairs f t xs ys mi) (mi.map (fun i => i+n.gates.length))
  ⟨n.gates ++ a.gates, a.outputs⟩

theorem subNeg_lengths (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (subNeg f t ys mi).gates.length = 10*xs.length+1 ∧
    (subNeg f t ys mi).outputs.length = xs.length := by
  simp [subNeg, hy, hm]

theorem subAddPairs_length (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (subAddPairs f t xs ys mi).length = xs.length := by
  simp [subAddPairs, (subNeg_lengths f t xs ys mi hy hm).2]

theorem compileModSub_length (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileModSub f t xs ys mi).gates.length = 24*xs.length+1 := by
  simp only [compileModSub, List.length_append]
  rw [compileModAdd_length _ _ _ _ (by simp [subAddPairs_length f t xs ys mi hy hm, hm]),
    subAddPairs_length f t xs ys mi hy hm, (subNeg_lengths f t xs ys mi hy hm).1]
  omega

theorem compileModSub_outputs_length (f t : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileModSub f t xs ys mi).outputs.length = xs.length := by
  simp only [compileModSub]
  rw [compileModAdd_outputs_length _ _ _ _ (by simp [subAddPairs_length f t xs ys mi hy hm, hm]),
    subAddPairs_length f t xs ys mi hy hm]

theorem compileModSub_matches_modSubWord {width : ℕ} (f t modulus : ℕ)
    (xs ys mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    (runCompiled (compileModSub f t xs ys mi) wires).value =
      (PrimeModularGates.modSubWord modulus x y).value.val := by
  have hxl : xs.length = width := by simpa only [readOutputs, List.length_map, x.property] using congrArg List.length hx
  have hyl : ys.length = xs.length := by simpa only [readOutputs, List.length_map, y.property, hxl] using congrArg List.length hy
  have hml : mi.length = xs.length := by
    simpa only [readOutputs, List.length_map, (PrimeModularGates.ofNatWord width modulus).property, hxl] using congrArg List.length hm
  have hn := compileModNeg_matches_modNegWord f t modulus (mi.zip ys) wires y hf ht
    (by rw [readZip_left _ _ _ (by omega)]; exact hm)
    (by rw [readZip_right _ _ _ (by omega)]; exact hy)
  rw [runCompiled_value] at hn
  have ha := compileModAdd_matches_modAddWord (f+(subNeg f t ys mi).gates.length)
    (t+(subNeg f t ys mi).gates.length) modulus (subAddPairs f t xs ys mi)
    (mi.map (fun i => i+(subNeg f t ys mi).gates.length))
    (eval (subNeg f t ys mi).gates wires) x (PrimeModularGates.modNegWord modulus y).value
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [subAddPairs, readZip_left _ _ _ (by simp [(subNeg_lengths f t xs ys mi hyl hml).2]), readOutputs_shift]; exact hx)
    (by rw [subAddPairs, readZip_right _ _ _ (by simp [(subNeg_lengths f t xs ys mi hyl hml).2])]; exact hn)
    (by rw [readOutputs_shift]; exact hm)
  rw [runCompiled_value] at ha ⊢
  simpa only [compileModSub, eval_append, PrimeModularGates.modSubWord] using ha

theorem compileModSub_nat {width : ℕ} (f t modulus : ℕ)
    (xs ys mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val)
    (hPositive : 0 < modulus) (hCapacity : 2*modulus ≤ 2^width)
    (hxr : PrimeModularGates.wordNat x < modulus) (hyr : PrimeModularGates.wordNat y < modulus) :
    PrimeModularGates.decode (runCompiled (compileModSub f t xs ys mi) wires).value =
      (PrimeModularGates.wordNat x + (modulus - PrimeModularGates.wordNat y)) % modulus := by
  rw [compileModSub_matches_modSubWord f t modulus xs ys mi wires x y hf ht hx hy hm]
  exact PrimeModularGates.modSubWord_nat x y hPositive hCapacity hxr hyr

theorem zip_reference_bounds (xs ys : List ℕ) (n : ℕ) (hl : xs.length = ys.length)
    (hx : ∀ i ∈ xs, i < n) (hy : ∀ i ∈ ys, i < n) :
    ∀ p ∈ xs.zip ys, p.1 < n ∧ p.2 < n := by
  intro p hp
  have hleft : p.1 ∈ (xs.zip ys).map Prod.fst := List.mem_map.mpr ⟨p, hp, rfl⟩
  have hright : p.2 ∈ (xs.zip ys).map Prod.snd := List.mem_map.mpr ⟨p, hp, rfl⟩
  rw [List.map_fst_zip (by omega)] at hleft
  rw [List.map_snd_zip (by omega)] at hright
  exact ⟨hx _ hleft, hy _ hright⟩

theorem compileModSub_valid (f t n : ℕ) (xs ys mi : List ℕ)
    (hyl : ys.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n)
    (hx : ∀ i ∈ xs, i < n) (hy : ∀ i ∈ ys, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileModSub f t xs ys mi).gates ∧
      ∀ i ∈ (compileModSub f t xs ys mi).outputs,
        i < n + (compileModSub f t xs ys mi).gates.length := by
  have hn := compileModNeg_valid f t n (mi.zip ys) hf ht
    (zip_reference_bounds mi ys n (by omega) hm hy)
  have hp : ∀ p ∈ subAddPairs f t xs ys mi,
      p.1 < n + (subNeg f t ys mi).gates.length ∧ p.2 < n + (subNeg f t ys mi).gates.length := by
    apply zip_reference_bounds
    · simp [(subNeg_lengths f t xs ys mi hyl hml).2]
    · intro i hi
      obtain ⟨j, hj, rfl⟩ := List.mem_map.mp hi
      have h := hx j hj
      omega
    · exact hn.2
  have hmshift : ∀ i ∈ mi.map (fun j => j + (subNeg f t ys mi).gates.length),
      i < n + (subNeg f t ys mi).gates.length := by
    intro i hi
    obtain ⟨j, hj, rfl⟩ := List.mem_map.mp hi
    have h := hm j hj
    omega
  have ha := compileModAdd_valid (f+(subNeg f t ys mi).gates.length)
    (t+(subNeg f t ys mi).gates.length) (n+(subNeg f t ys mi).gates.length)
    (subAddPairs f t xs ys mi) (mi.map (fun j => j+(subNeg f t ys mi).gates.length))
    (by simp [subAddPairs_length f t xs ys mi hyl hml, hml]) (by omega) (by omega) hp hmshift
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hn.1, ha.1⟩
  · intro i hi
    have h := ha.2 i hi
    simpa only [compileModSub, List.length_append, Nat.add_assoc] using h

theorem compileModSub_steps_le (f t : ℕ) (xs ys mi : List ℕ) (wires : List Bool)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (runCompiled (compileModSub f t xs ys mi) wires).steps ≤
      9 + 2*wires.length + 49*wires.length*xs.length + 1176*xs.length^2 + 220*xs.length := by
  have h := runCompiled_steps_le (compileModSub f t xs ys mi) wires
  rw [compileModSub_length f t xs ys mi hy hm, compileModSub_outputs_length f t xs ys mi hy hm] at h
  nlinarith

-- Three-bit words, modulus three: wraparound, ordinary subtraction, zero subtrahend.
example : (runCompiled (compileModSub 0 1 [2,3,4] [5,6,7] [8,9,10])
    [false,true,true,false,false,false,true,false,true,true,false]).value = [false,true,false] := by decide
example : (runCompiled (compileModSub 0 1 [2,3,4] [5,6,7] [8,9,10])
    [false,true,false,true,false,true,false,false,true,true,false]).value = [true,false,false] := by decide
example : (runCompiled (compileModSub 0 1 [2,3,4] [5,6,7] [8,9,10])
    [false,true,false,true,false,false,false,false,true,true,false]).value = [false,true,false] := by decide
example : (runCompiled (compileModSub 0 1 [] [] []) [false,true]).value = [] := by decide

/-! ### Word-mask netlist compilation -/

/-- Tail-first word masking, one AND gate per bit. -/
def compileMask (select : ℕ) : List ℕ → CompiledWord
  | [] => ⟨[], []⟩
  | i :: inputs =>
    let tail := compileMask select inputs
    ⟨tail.gates ++ [⟨.and, select+tail.gates.length, i+tail.gates.length⟩],
      0 :: tail.outputs.map (fun j => j+1)⟩

@[simp] theorem compileMask_length (select : ℕ) (inputs : List ℕ) :
    (compileMask select inputs).gates.length = inputs.length := by
  induction inputs with
  | nil => rfl
  | cons i inputs ih => simp [compileMask, ih]

@[simp] theorem compileMask_outputs_length (select : ℕ) (inputs : List ℕ) :
    (compileMask select inputs).outputs.length = inputs.length := by
  induction inputs with
  | nil => rfl
  | cons i inputs ih => simp [compileMask, ih]

theorem compileMask_value (select : ℕ) (inputs : List ℕ) (wires : List Bool) :
    readOutputs (eval (compileMask select inputs).gates wires) (compileMask select inputs).outputs =
      (PrimeModularGates.maskBits (wires.getD select false) (readOutputs wires inputs)).value := by
  induction inputs with
  | nil => rfl
  | cons i inputs ih =>
    simp only [compileMask, eval_append, readOutputs_cons]
    have hshift : readOutputs
        (eval [⟨.and, select+(compileMask select inputs).gates.length, i+(compileMask select inputs).gates.length⟩]
          (eval (compileMask select inputs).gates wires))
        ((compileMask select inputs).outputs.map (fun j => j+1)) =
        readOutputs (eval (compileMask select inputs).gates wires) (compileMask select inputs).outputs :=
      readOutputs_shift _ _ _
    rw [hshift, ih]
    simp only [eval, evalGate, Op.apply, List.getD_cons_zero, eval_getD_old,
      PrimeModularGates.maskBits, PrimeModularGates.emitAnd]

theorem compileMask_valid (select n : ℕ) (inputs : List ℕ)
    (hs : select < n) (hi : ∀ i ∈ inputs, i < n) :
    WellFormed n (compileMask select inputs).gates ∧
      ∀ i ∈ (compileMask select inputs).outputs, i < n + (compileMask select inputs).gates.length := by
  induction inputs with
  | nil => simp [compileMask, WellFormed]
  | cons i inputs ih =>
    have ht := ih (fun j hj => hi j (List.mem_cons_of_mem i hj))
    have hx := hi i List.mem_cons_self
    constructor
    · rw [compileMask, wellFormed_append]
      exact ⟨ht.1, ⟨by dsimp; omega, by dsimp; omega, trivial⟩⟩
    · intro j hj
      simp only [compileMask, List.mem_cons, List.mem_map] at hj
      rcases hj with rfl | ⟨k, hk, rfl⟩
      · simp [compileMask]
      · have h := ht.2 k hk
        simp only [compileMask, List.length_append, List.length_cons, List.length_nil]
        omega

theorem compileMask_matches_maskWord {width : ℕ} (select : ℕ) (inputs : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hx : readOutputs wires inputs = x.val) :
    (runCompiled (compileMask select inputs) wires).value =
      (PrimeModularGates.maskWord (wires.getD select false) x).value.val := by
  rw [runCompiled_value, compileMask_value, hx]
  rfl

theorem compileMask_nat {width : ℕ} (select : ℕ) (inputs : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hx : readOutputs wires inputs = x.val) :
    PrimeModularGates.decode (runCompiled (compileMask select inputs) wires).value =
      (wires.getD select false).toNat * PrimeModularGates.wordNat x := by
  rw [compileMask_matches_maskWord select inputs wires x hx]
  exact PrimeModularGates.maskWord_nat _ x

theorem compileMask_reduced {width modulus : ℕ} (select : ℕ) (inputs : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hx : readOutputs wires inputs = x.val) (hPositive : 0 < modulus)
    (hReduced : PrimeModularGates.wordNat x < modulus) :
    PrimeModularGates.decode (runCompiled (compileMask select inputs) wires).value < modulus := by
  rw [compileMask_matches_maskWord select inputs wires x hx]
  exact PrimeModularGates.maskWord_nat_lt _ x hPositive hReduced

theorem compileMask_steps_le (select : ℕ) (inputs : List ℕ) (wires : List Bool) :
    (runCompiled (compileMask select inputs) wires).steps ≤
      2 + 3*wires.length*inputs.length + 3*inputs.length^2 + 8*inputs.length := by
  have h := runCompiled_steps_le (compileMask select inputs) wires
  rw [compileMask_length, compileMask_outputs_length] at h
  nlinarith

example : (runCompiled (compileMask 0 [1,2,3]) [true,true,false,true]).value = [true,false,true] := by decide
example : (runCompiled (compileMask 0 [1,2,3]) [false,true,false,true]).value = [false,false,false] := by decide
example : (runCompiled (compileMask 0 [0,0]) [true]).value = [true,true] := by decide
example : (runCompiled (compileMask 0 []) [false]).value = [] := by decide

/-! ### Recursive modular-multiplication netlist compilation -/

def shiftRefs (inputs : List ℕ) (offset : ℕ) : List ℕ := inputs.map (fun i => i+offset)
@[simp] theorem shiftRefs_length (inputs : List ℕ) (offset : ℕ) :
    (shiftRefs inputs offset).length = inputs.length := by simp [shiftRefs]
theorem read_shiftRefs (gates : List Gate) (wires : List Bool) (inputs : List ℕ) :
    readOutputs (eval gates wires) (shiftRefs inputs gates.length) = readOutputs wires inputs :=
  readOutputs_shift gates wires inputs

def maskedAddPairs (select : ℕ) (xs ys : List ℕ) : List (ℕ × ℕ) :=
  (compileMask select xs).outputs.zip (shiftRefs ys (compileMask select xs).gates.length)

def compileMaskedAdd (f t select : ℕ) (xs ys mi : List ℕ) : CompiledWord :=
  let mask := compileMask select xs
  let add := compileModAdd (f+mask.gates.length) (t+mask.gates.length)
    (maskedAddPairs select xs ys) (shiftRefs mi mask.gates.length)
  ⟨mask.gates ++ add.gates, add.outputs⟩

theorem maskedAddPairs_length (select : ℕ) (xs ys : List ℕ) (hy : ys.length = xs.length) :
    (maskedAddPairs select xs ys).length = xs.length := by simp [maskedAddPairs, hy]

theorem compileMaskedAdd_lengths (f t select : ℕ) (xs ys mi : List ℕ)
    (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileMaskedAdd f t select xs ys mi).gates.length = 15*xs.length ∧
    (compileMaskedAdd f t select xs ys mi).outputs.length = xs.length := by
  have hl : (shiftRefs mi (compileMask select xs).gates.length).length =
      (maskedAddPairs select xs ys).length := by simp [maskedAddPairs_length select xs ys hy, hm]
  simp only [compileMaskedAdd, List.length_append]
  rw [compileModAdd_length _ _ _ _ hl, compileModAdd_outputs_length _ _ _ _ hl,
    maskedAddPairs_length select xs ys hy, compileMask_length]
  constructor <;> omega

theorem compileMaskedAdd_value {width : ℕ} (f t select modulus : ℕ)
    (xs ys mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    readOutputs (eval (compileMaskedAdd f t select xs ys mi).gates wires)
      (compileMaskedAdd f t select xs ys mi).outputs =
      (PrimeModularGates.modAddWord modulus
        (PrimeModularGates.maskWord (wires.getD select false) x).value y).value.val := by
  have hxl : xs.length = width := by simpa only [readOutputs, List.length_map, x.property] using congrArg List.length hx
  have hyl : ys.length = xs.length := by simpa only [readOutputs, List.length_map, y.property, hxl] using congrArg List.length hy
  have hmask := compileMask_matches_maskWord select xs wires x hx
  rw [runCompiled_value] at hmask
  have h := compileModAdd_matches_modAddWord (f+(compileMask select xs).gates.length)
    (t+(compileMask select xs).gates.length) modulus (maskedAddPairs select xs ys)
    (shiftRefs mi (compileMask select xs).gates.length) (eval (compileMask select xs).gates wires)
    (PrimeModularGates.maskWord (wires.getD select false) x).value y
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [maskedAddPairs, readZip_left _ _ _ (by simp [hyl])]; exact hmask)
    (by rw [maskedAddPairs, readZip_right _ _ _ (by simp [hyl]), read_shiftRefs]; exact hy)
    (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at h
  simpa only [compileMaskedAdd, eval_append] using h

def mulDouble (f t : ℕ) (xs mi : List ℕ) : CompiledWord := compileModAdd f t (xs.zip xs) mi

/-- LSB-first multiplication compilation. False/true wires and modulus bits
are input references. The empty multiplier reuses the false wire. Construction
and input preparation are excluded from counted netlist execution. -/
def compileMul (f t : ℕ) (xs mi : List ℕ) : List ℕ → CompiledWord
  | [] => ⟨[], List.replicate xs.length f⟩
  | bit :: bits =>
    let d := mulDouble f t xs mi
    let tail := compileMul (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length)
    let offset := d.gates.length + tail.gates.length
    let finish := compileMaskedAdd (f+offset) (t+offset) (bit+offset)
      (shiftRefs xs offset) tail.outputs (shiftRefs mi offset)
    ⟨d.gates ++ tail.gates ++ finish.gates, finish.outputs⟩
termination_by bits => bits.length

theorem mulDouble_lengths (f t : ℕ) (xs mi : List ℕ) (hm : mi.length = xs.length) :
    (mulDouble f t xs mi).gates.length = 14*xs.length ∧
    (mulDouble f t xs mi).outputs.length = xs.length := by
  constructor
  · simpa [mulDouble] using compileModAdd_length f t (xs.zip xs) mi (by simpa using hm)
  · simpa [mulDouble] using compileModAdd_outputs_length f t (xs.zip xs) mi (by simpa using hm)

theorem compileMul_lengths (f t : ℕ) (xs mi bits : List ℕ) (hm : mi.length = xs.length) :
    (compileMul f t xs mi bits).gates.length = 29*xs.length*bits.length ∧
    (compileMul f t xs mi bits).outputs.length = xs.length := by
  cases bits with
  | nil => simp [compileMul]
  | cons bit bits =>
    let d := mulDouble f t xs mi
    let tail := compileMul (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length)
    have hd : d.gates.length = 14*xs.length ∧ d.outputs.length = xs.length :=
      mulDouble_lengths f t xs mi hm
    have hr := compileMul_lengths (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length) (by simpa [d, hd.2] using hm)
    have htail : tail.outputs.length = xs.length := hr.2.trans hd.2
    have hf := compileMaskedAdd_lengths (f+(d.gates.length+tail.gates.length))
      (t+(d.gates.length+tail.gates.length)) (bit+(d.gates.length+tail.gates.length))
      (shiftRefs xs (d.gates.length+tail.gates.length)) tail.outputs
      (shiftRefs mi (d.gates.length+tail.gates.length))
      (by simpa using htail) (by simpa using hm)
    rw [compileMul]
    change (d.gates ++ tail.gates ++ _).length = _ ∧ _
    rw [List.length_append, List.length_append, hf.1, hf.2]
    simp only [shiftRefs_length, List.length_cons]
    have htgate : tail.gates.length = 29*xs.length*bits.length := by
      simpa only [shiftRefs_length, hd.2] using hr.1
    rw [htgate, hd.1]
    constructor
    · ring
    · trivial
termination_by bits.length

theorem read_shiftRefs_two (first second : List Gate) (wires : List Bool) (inputs : List ℕ) :
    readOutputs (eval second (eval first wires)) (shiftRefs inputs (first.length+second.length)) =
      readOutputs wires inputs := by
  simpa only [eval_append, List.length_append] using read_shiftRefs (first++second) wires inputs

theorem compileMul_value {width : ℕ} (f t modulus : ℕ) (xs mi bits : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    readOutputs (eval (compileMul f t xs mi bits).gates wires) (compileMul f t xs mi bits).outputs =
      (PrimeModularGates.modMulBits modulus x (readOutputs wires bits)).value.val := by
  have hxl : xs.length = width := by simpa only [readOutputs, List.length_map, x.property] using congrArg List.length hx
  cases bits with
  | nil =>
    simp only [compileMul, eval, readOutputs, List.map_nil, List.map_replicate, hf, hxl,
      PrimeModularGates.modMulBits, PrimeModularGates.ofNatWord, encode_zero_replicate]
  | cons bit bits =>
    let d := mulDouble f t xs mi
    let dw := eval d.gates wires
    let tail := compileMul (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length)
    let tw := eval tail.gates dw
    let doubled := (PrimeModularGates.modAddWord modulus x x).value
    have hd : readOutputs dw d.outputs = doubled.val := by
      have h := compileModAdd_matches_modAddWord f t modulus (xs.zip xs) mi wires x x hf ht
        (by rw [readZip_left _ _ _ (by omega)]; exact hx)
        (by rw [readZip_right _ _ _ (by omega)]; exact hx) hm
      rw [runCompiled_value] at h
      exact h
    have hr := compileMul_value (f+d.gates.length) (t+d.gates.length) modulus d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length) dw doubled
      (by dsimp [dw]; rw [eval_getD_old]; exact hf)
      (by dsimp [dw]; rw [eval_getD_old]; exact ht) hd
      (by dsimp [dw]; rw [read_shiftRefs]; exact hm)
    have hb : readOutputs dw (shiftRefs bits d.gates.length) = readOutputs wires bits := read_shiftRefs _ _ _
    rw [hb] at hr
    have hfinish := compileMaskedAdd_value (f+(d.gates.length+tail.gates.length))
      (t+(d.gates.length+tail.gates.length)) (bit+(d.gates.length+tail.gates.length)) modulus
      (shiftRefs xs (d.gates.length+tail.gates.length)) tail.outputs
      (shiftRefs mi (d.gates.length+tail.gates.length)) tw x
      (PrimeModularGates.modMulBits modulus doubled (readOutputs wires bits)).value
      (by dsimp [tw, dw]; simp only [← Nat.add_assoc, eval_getD_old, hf])
      (by dsimp [tw, dw]; simp only [← Nat.add_assoc, eval_getD_old, ht])
      (by rw [show tw = eval tail.gates (eval d.gates wires) from rfl, read_shiftRefs_two]; exact hx)
      hr
      (by rw [show tw = eval tail.gates (eval d.gates wires) from rfl, read_shiftRefs_two]; exact hm)
    rw [compileMul]
    change readOutputs (eval (_ ++ _ ++ _) wires) _ = _
    simp only [eval_append]
    rw [hfinish]
    simp only [tw, dw, ← Nat.add_assoc, eval_getD_old, readOutputs_cons,
      PrimeModularGates.modMulBits, doubled]
termination_by bits.length

theorem shiftRefs_valid (inputs : List ℕ) (n offset : ℕ)
    (h : ∀ i ∈ inputs, i < n) : ∀ i ∈ shiftRefs inputs offset, i < n+offset := by
  intro i hi
  obtain ⟨j, hj, rfl⟩ := List.mem_map.mp hi
  have hb := h j hj
  omega

theorem compileMaskedAdd_valid (f t select n : ℕ) (xs ys mi : List ℕ)
    (hyl : ys.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hs : select < n)
    (hx : ∀ i ∈ xs, i < n) (hy : ∀ i ∈ ys, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileMaskedAdd f t select xs ys mi).gates ∧
      ∀ i ∈ (compileMaskedAdd f t select xs ys mi).outputs,
        i < n + (compileMaskedAdd f t select xs ys mi).gates.length := by
  have hmask := compileMask_valid select n xs hs hx
  have hp := zip_reference_bounds (compileMask select xs).outputs
    (shiftRefs ys (compileMask select xs).gates.length) (n+(compileMask select xs).gates.length)
    (by simp [hyl]) hmask.2 (shiftRefs_valid ys n _ hy)
  have ha := compileModAdd_valid (f+(compileMask select xs).gates.length)
    (t+(compileMask select xs).gates.length) (n+(compileMask select xs).gates.length)
    (maskedAddPairs select xs ys) (shiftRefs mi (compileMask select xs).gates.length)
    (by simp [maskedAddPairs_length select xs ys hyl, hml]) (by omega) (by omega) hp
    (shiftRefs_valid mi n _ hm)
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hmask.1, ha.1⟩
  · intro i hi
    have h := ha.2 i hi
    simpa only [compileMaskedAdd, List.length_append, Nat.add_assoc] using h

theorem compileMul_valid (f t n : ℕ) (xs mi bits : List ℕ)
    (hml : mi.length = xs.length) (hf : f < n) (ht : t < n)
    (hx : ∀ i ∈ xs, i < n) (hm : ∀ i ∈ mi, i < n) (hb : ∀ i ∈ bits, i < n) :
    WellFormed n (compileMul f t xs mi bits).gates ∧
      ∀ i ∈ (compileMul f t xs mi bits).outputs,
        i < n + (compileMul f t xs mi bits).gates.length := by
  cases bits with
  | nil => simp [compileMul, WellFormed, hf]
  | cons bit bits =>
    let d := mulDouble f t xs mi
    let tail := compileMul (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length)
    have hdlen : d.gates.length = 14*xs.length ∧ d.outputs.length = xs.length := mulDouble_lengths f t xs mi hml
    have hd : WellFormed n d.gates ∧ ∀ i ∈ d.outputs, i < n+d.gates.length :=
      compileModAdd_valid f t n (xs.zip xs) mi (by simpa using hml) hf ht
        (zip_reference_bounds xs xs n rfl hx hx) hm
    have hbits : ∀ i ∈ bits, i < n := fun i hi => hb i (List.mem_cons_of_mem bit hi)
    have hr := compileMul_valid (f+d.gates.length) (t+d.gates.length) (n+d.gates.length)
      d.outputs (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length)
      (by simpa [hdlen.2] using hml) (by omega) (by omega) hd.2
      (shiftRefs_valid mi n _ hm) (shiftRefs_valid bits n _ hbits)
    have hrl := (compileMul_lengths (f+d.gates.length) (t+d.gates.length) d.outputs
      (shiftRefs mi d.gates.length) (shiftRefs bits d.gates.length) (by simpa [hdlen.2] using hml)).2
    have htail : tail.outputs.length = xs.length := hrl.trans hdlen.2
    have hbhead := hb bit List.mem_cons_self
    have hfinish := compileMaskedAdd_valid (f+(d.gates.length+tail.gates.length))
      (t+(d.gates.length+tail.gates.length)) (bit+(d.gates.length+tail.gates.length))
      (n+(d.gates.length+tail.gates.length)) (shiftRefs xs (d.gates.length+tail.gates.length))
      tail.outputs (shiftRefs mi (d.gates.length+tail.gates.length))
      (by simpa using htail) (by simpa using hml) (by omega) (by omega) (by omega)
      (shiftRefs_valid xs n _ hx) (by simpa only [Nat.add_assoc] using hr.2)
      (shiftRefs_valid mi n _ hm)
    rw [compileMul]
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨(wellFormed_append _ _ _).mpr ⟨hd.1, hr.1⟩,
        by simpa only [List.length_append, Nat.add_assoc] using hfinish.1⟩
    · intro i hi
      have h := hfinish.2 i hi
      simpa only [List.length_append, Nat.add_assoc] using h
termination_by bits.length

theorem compileMul_steps_le (f t : ℕ) (xs mi bits : List ℕ) (wires : List Bool)
    (hm : mi.length = xs.length) :
    (runCompiled (compileMul f t xs mi bits) wires).steps ≤
      2 + (29*xs.length*bits.length)*(2*wires.length+2*(29*xs.length*bits.length)+5) +
        xs.length*(wires.length+29*xs.length*bits.length+3) := by
  have h := runCompiled_steps_le (compileMul f t xs mi bits) wires
  rwa [(compileMul_lengths f t xs mi bits hm).1, (compileMul_lengths f t xs mi bits hm).2] at h

theorem compileMul_nat {width : ℕ} (f t modulus : ℕ) (xs mi bits : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val)
    (hPositive : 0 < modulus) (hCapacity : 2*modulus ≤ 2^width)
    (hReduced : PrimeModularGates.wordNat x < modulus) :
    PrimeModularGates.decode (runCompiled (compileMul f t xs mi bits) wires).value =
      (PrimeModularGates.wordNat x * PrimeModularGates.decode (readOutputs wires bits)) % modulus := by
  rw [runCompiled_value, compileMul_value f t modulus xs mi bits wires x hf ht hx hm]
  exact PrimeModularGates.modMulBits_nat x _ hPositive hCapacity hReduced

theorem compileMul_reduced {width : ℕ} (f t modulus : ℕ) (xs mi bits : List ℕ)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val)
    (hPositive : 0 < modulus) (hCapacity : 2*modulus ≤ 2^width)
    (hReduced : PrimeModularGates.wordNat x < modulus) :
    PrimeModularGates.decode (runCompiled (compileMul f t xs mi bits) wires).value < modulus := by
  rw [compileMul_nat f t modulus xs mi bits wires x hf ht hx hm hPositive hCapacity hReduced]
  exact Nat.mod_lt _ hPositive

-- Modulus three: 2*2=1, 2*3=0, and the empty multiplier is zero.
example : (runCompiled (compileMul 0 1 [2,3,4] [7,8,9] [5,6])
    [false,true,false,true,false,false,true,true,true,false]).value = [true,false,false] := by
  simp only [compileMul, shiftRefs, List.map_cons, List.map_nil]
  decide
example : (runCompiled (compileMul 0 1 [2,3,4] [7,8,9] [5,6])
    [false,true,false,true,false,true,true,true,true,false]).value = [false,false,false] := by
  simp only [compileMul, shiftRefs, List.map_cons, List.map_nil]
  decide
example : (runCompiled (compileMul 0 1 [2,3,4] [7,8,9] [])
    [false,true,false,true,false,false,true,true,true,false]).value = [false,false,false] := by
  simp only [compileMul]
  decide
example : (runCompiled (compileMul 0 1 [] [] [1,0]) [false,true]).value = [] := by
  simp only [compileMul, shiftRefs, List.map_cons, List.map_nil]
  decide

/-! ### Public exponentiation and Fermat-inverse netlists -/

def powerFactor (select : ℕ) (xs ones : List ℕ) : CompiledWord := compileWordMux select (xs.zip ones)

def compileChosenMul (f t select : ℕ) (xs ones ys mi : List ℕ) : CompiledWord :=
  let factor := powerFactor select xs ones
  let product := compileMul (f+factor.gates.length) (t+factor.gates.length)
    factor.outputs (shiftRefs mi factor.gates.length) (shiftRefs ys factor.gates.length)
  ⟨factor.gates ++ product.gates, product.outputs⟩

theorem powerFactor_lengths (select : ℕ) (xs ones : List ℕ) (ho : ones.length = xs.length) :
    (powerFactor select xs ones).gates.length = 3*xs.length ∧
    (powerFactor select xs ones).outputs.length = xs.length := by simp [powerFactor, ho]

theorem compileChosenMul_lengths (f t select : ℕ) (xs ones ys mi : List ℕ)
    (ho : ones.length = xs.length) (hy : ys.length = xs.length) (hm : mi.length = xs.length) :
    (compileChosenMul f t select xs ones ys mi).gates.length = 29*xs.length*xs.length+3*xs.length ∧
    (compileChosenMul f t select xs ones ys mi).outputs.length = xs.length := by
  have hf := powerFactor_lengths select xs ones ho
  have hp := compileMul_lengths (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length) (powerFactor select xs ones).outputs
    (shiftRefs mi (powerFactor select xs ones).gates.length) (shiftRefs ys (powerFactor select xs ones).gates.length)
    (by simp [hf.2, hm])
  simp only [compileChosenMul, List.length_append]
  rw [hp.1, hp.2, hf.1, hf.2, shiftRefs_length, hy]
  constructor <;> omega

theorem compileChosenMul_value {width : ℕ} (f t select modulus : ℕ)
    (xs ones ys mi : List ℕ) (wires : List Bool) (x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    readOutputs (eval (compileChosenMul f t select xs ones ys mi).gates wires)
      (compileChosenMul f t select xs ones ys mi).outputs =
      (PrimeModularGates.modMulWords modulus
        (PrimeModularGates.muxWord (wires.getD select false) x (PrimeModularGates.ofNatWord width 1)).value y).value.val := by
  have hxl : xs.length = width := by simpa only [readOutputs, List.length_map, x.property] using congrArg List.length hx
  have hol : ones.length = xs.length := by
    simpa only [readOutputs, List.length_map, (PrimeModularGates.ofNatWord width 1).property, hxl] using congrArg List.length ho
  have hfactor : readOutputs (eval (powerFactor select xs ones).gates wires) (powerFactor select xs ones).outputs =
      (PrimeModularGates.muxWord (wires.getD select false) x (PrimeModularGates.ofNatWord width 1)).value.val := by
    rw [powerFactor, compileWordMux_zip_value _ _ _ _ (by omega), hx, ho, PrimeModularGates.muxWord_value]
    split <;> rfl
  have h := compileMul_value (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length) modulus (powerFactor select xs ones).outputs
    (shiftRefs mi (powerFactor select xs ones).gates.length) (shiftRefs ys (powerFactor select xs ones).gates.length)
    (eval (powerFactor select xs ones).gates wires)
    (PrimeModularGates.muxWord (wires.getD select false) x (PrimeModularGates.ofNatWord width 1)).value
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hfactor
    (by rw [read_shiftRefs]; exact hm)
  rw [read_shiftRefs, hy] at h
  simpa only [compileChosenMul, eval_append, PrimeModularGates.modMulWords] using h

/-- Public exponent bits determine constant-selector wiring. Both square and
product circuits are emitted for every bit, including zero bits. -/
def compilePow (f t : ℕ) (xs ones mi : List ℕ) : List Bool → CompiledWord
  | [] => ⟨[], ones⟩
  | bit :: bits =>
    let square := compileMul f t xs mi xs
    let tail := compilePow (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) bits
    let offset := square.gates.length+tail.gates.length
    let finish := compileChosenMul (f+offset) (t+offset) ((if bit then t else f)+offset)
      (shiftRefs xs offset) (shiftRefs ones offset) tail.outputs (shiftRefs mi offset)
    ⟨square.gates ++ tail.gates ++ finish.gates, finish.outputs⟩

theorem compilePow_lengths (f t : ℕ) (xs ones mi : List ℕ) (bits : List Bool)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    (compilePow f t xs ones mi bits).gates.length = (58*xs.length*xs.length+3*xs.length)*bits.length ∧
    (compilePow f t xs ones mi bits).outputs.length = xs.length := by
  induction bits generalizing f t xs ones mi with
  | nil => simp [compilePow, ho]
  | cons bit bits ih =>
    let square := compileMul f t xs mi xs
    let tail := compilePow (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) bits
    have hs : square.gates.length = 29*xs.length*xs.length ∧ square.outputs.length = xs.length :=
      compileMul_lengths f t xs mi xs hm
    have hr := ih (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length)
      (by simp [hs.2, ho]) (by simp [hs.2, hm])
    have htail : tail.outputs.length = xs.length := hr.2.trans hs.2
    have hfinish := compileChosenMul_lengths (f+(square.gates.length+tail.gates.length))
      (t+(square.gates.length+tail.gates.length)) ((if bit then t else f)+(square.gates.length+tail.gates.length))
      (shiftRefs xs (square.gates.length+tail.gates.length)) (shiftRefs ones (square.gates.length+tail.gates.length))
      tail.outputs (shiftRefs mi (square.gates.length+tail.gates.length))
      (by simpa using ho) (by simpa using htail) (by simpa using hm)
    rw [compilePow]
    change (square.gates ++ tail.gates ++ _).length = _ ∧ _
    rw [List.length_append, List.length_append, hfinish.1, hfinish.2]
    simp only [shiftRefs_length, List.length_cons]
    have htgate : tail.gates.length = (58*xs.length*xs.length+3*xs.length)*bits.length := by
      simpa only [hs.2] using hr.1
    rw [htgate, hs.1]
    constructor
    · ring
    · trivial

theorem compilePow_value {width : ℕ} (f t modulus : ℕ) (xs ones mi : List ℕ) (bits : List Bool)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width modulus).val) :
    readOutputs (eval (compilePow f t xs ones mi bits).gates wires) (compilePow f t xs ones mi bits).outputs =
      (PrimeModularGates.powWordBits modulus x bits).value.val := by
  induction bits generalizing f t xs ones mi wires x with
  | nil => exact ho
  | cons bit bits ih =>
    let square := compileMul f t xs mi xs
    let sw := eval square.gates wires
    let tail := compilePow (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) bits
    let tw := eval tail.gates sw
    let squared := (PrimeModularGates.modMulWords modulus x x).value
    have hs : readOutputs sw square.outputs = squared.val := by
      have h := compileMul_value f t modulus xs mi xs wires x hf ht hx hm
      rw [hx] at h
      exact h
    have hr := ih (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) sw squared
      (by dsimp [sw]; rw [eval_getD_old]; exact hf)
      (by dsimp [sw]; rw [eval_getD_old]; exact ht) hs
      (by dsimp [sw]; rw [read_shiftRefs]; exact ho)
      (by dsimp [sw]; rw [read_shiftRefs]; exact hm)
    have hfinish := compileChosenMul_value (f+(square.gates.length+tail.gates.length))
      (t+(square.gates.length+tail.gates.length)) ((if bit then t else f)+(square.gates.length+tail.gates.length)) modulus
      (shiftRefs xs (square.gates.length+tail.gates.length)) (shiftRefs ones (square.gates.length+tail.gates.length))
      tail.outputs (shiftRefs mi (square.gates.length+tail.gates.length)) tw x
      (PrimeModularGates.powWordBits modulus squared bits).value
      (by dsimp [tw, sw]; simp only [← Nat.add_assoc, eval_getD_old, hf])
      (by dsimp [tw, sw]; simp only [← Nat.add_assoc, eval_getD_old, ht])
      (by rw [show tw = eval tail.gates (eval square.gates wires) from rfl, read_shiftRefs_two]; exact hx)
      hr
      (by rw [show tw = eval tail.gates (eval square.gates wires) from rfl, read_shiftRefs_two]; exact ho)
      (by rw [show tw = eval tail.gates (eval square.gates wires) from rfl, read_shiftRefs_two]; exact hm)
    rw [compilePow]
    change readOutputs (eval (_ ++ _ ++ _) wires) _ = _
    simp only [eval_append]
    rw [hfinish]
    simp only [tw, sw, ← Nat.add_assoc, eval_getD_old, PrimeModularGates.powWordBits, squared]
    cases bit <;> simp only [Bool.false_eq_true, ↓reduceIte, hf, ht]

theorem compileChosenMul_valid (f t select n : ℕ) (xs ones ys mi : List ℕ)
    (hol : ones.length = xs.length) (_hyl : ys.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hs : select < n)
    (hx : ∀ i ∈ xs, i < n) (ho : ∀ i ∈ ones, i < n)
    (hy : ∀ i ∈ ys, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileChosenMul f t select xs ones ys mi).gates ∧
      ∀ i ∈ (compileChosenMul f t select xs ones ys mi).outputs,
        i < n + (compileChosenMul f t select xs ones ys mi).gates.length := by
  have hfactor := compileWordMux_wellFormed select n (xs.zip ones) hs
    (zip_reference_bounds xs ones n hol.symm hx ho)
  have hout := compileWordMux_outputs_in_range select n (xs.zip ones)
  have hmul := compileMul_valid (f+(powerFactor select xs ones).gates.length)
    (t+(powerFactor select xs ones).gates.length) (n+(powerFactor select xs ones).gates.length)
    (powerFactor select xs ones).outputs (shiftRefs mi (powerFactor select xs ones).gates.length)
    (shiftRefs ys (powerFactor select xs ones).gates.length)
    (by simp [(powerFactor_lengths select xs ones hol).2, hml])
    (by omega) (by omega) hout (shiftRefs_valid mi n _ hm) (shiftRefs_valid ys n _ hy)
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hfactor, hmul.1⟩
  · intro i hi
    have h := hmul.2 i hi
    simpa only [compileChosenMul, List.length_append, Nat.add_assoc] using h

theorem compilePow_valid (f t n : ℕ) (xs ones mi : List ℕ) (bits : List Bool)
    (hol : ones.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n)
    (hx : ∀ i ∈ xs, i < n) (ho : ∀ i ∈ ones, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compilePow f t xs ones mi bits).gates ∧
      ∀ i ∈ (compilePow f t xs ones mi bits).outputs,
        i < n + (compilePow f t xs ones mi bits).gates.length := by
  induction bits generalizing f t n xs ones mi with
  | nil => exact ⟨trivial, ho⟩
  | cons bit bits ih =>
    let square := compileMul f t xs mi xs
    let tail := compilePow (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) bits
    have hslen : square.gates.length = 29*xs.length*xs.length ∧ square.outputs.length = xs.length :=
      compileMul_lengths f t xs mi xs hml
    have hs : WellFormed n square.gates ∧ ∀ i ∈ square.outputs, i < n+square.gates.length :=
      compileMul_valid f t n xs mi xs hml hf ht hx hm hx
    have hr := ih (f+square.gates.length) (t+square.gates.length) (n+square.gates.length)
      square.outputs (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length)
      (by simp [hslen.2, hol]) (by simp [hslen.2, hml]) (by omega) (by omega) hs.2
      (shiftRefs_valid ones n _ ho) (shiftRefs_valid mi n _ hm)
    have hrl := (compilePow_lengths (f+square.gates.length) (t+square.gates.length) square.outputs
      (shiftRefs ones square.gates.length) (shiftRefs mi square.gates.length) bits
      (by simp [hslen.2, hol]) (by simp [hslen.2, hml])).2
    have htail : tail.outputs.length = xs.length := hrl.trans hslen.2
    have hselector : (if bit then t else f) < n := by cases bit <;> simp [hf, ht]
    have hfinish := compileChosenMul_valid (f+(square.gates.length+tail.gates.length))
      (t+(square.gates.length+tail.gates.length)) ((if bit then t else f)+(square.gates.length+tail.gates.length))
      (n+(square.gates.length+tail.gates.length)) (shiftRefs xs (square.gates.length+tail.gates.length))
      (shiftRefs ones (square.gates.length+tail.gates.length)) tail.outputs (shiftRefs mi (square.gates.length+tail.gates.length))
      (by simpa using hol) (by simpa using htail) (by simpa using hml) (by omega) (by omega) (by omega)
      (shiftRefs_valid xs n _ hx) (shiftRefs_valid ones n _ ho)
      (by simpa only [Nat.add_assoc] using hr.2) (shiftRefs_valid mi n _ hm)
    rw [compilePow]
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨(wellFormed_append _ _ _).mpr ⟨hs.1, hr.1⟩,
        by simpa only [List.length_append, Nat.add_assoc] using hfinish.1⟩
    · intro i hi
      have h := hfinish.2 i hi
      simpa only [List.length_append, Nat.add_assoc] using h

theorem compilePow_steps_le (f t : ℕ) (xs ones mi : List ℕ) (bits : List Bool) (wires : List Bool)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    let g := (58*xs.length*xs.length+3*xs.length)*bits.length
    (runCompiled (compilePow f t xs ones mi bits) wires).steps ≤
      2 + g*(2*wires.length+2*g+5) + xs.length*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compilePow f t xs ones mi bits) wires
  rwa [(compilePow_lengths f t xs ones mi bits ho hm).1,
    (compilePow_lengths f t xs ones mi bits ho hm).2] at h

theorem compilePow_field {width N : ℕ} [NeZero N] (f t : ℕ) (xs ones mi : List ℕ) (bits : List Bool)
    (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 1 < N) (hCapacity : 2*N ≤ 2^width) (hReduced : PrimeModularGates.wordNat x < N) :
    (PrimeModularGates.decode (runCompiled (compilePow f t xs ones mi bits) wires).value : ZMod N) =
      PrimeModularGates.wordValueMod N x ^ PrimeModularGates.decode bits := by
  rw [runCompiled_value, compilePow_value f t N xs ones mi bits wires x hf ht hx ho hm]
  exact PrimeModularGates.powWordBits_value x bits hN hCapacity hReduced

def compileInverse (f t N : ℕ) (xs ones mi : List ℕ) : CompiledWord :=
  compilePow f t xs ones mi (PrimeModularGates.encode (Nat.size (N-2)) (N-2))

theorem compileInverse_value {width N : ℕ} [NeZero N] [Fact N.Prime] (f t : ℕ)
    (xs ones mi : List ℕ) (wires : List Bool) (x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : PrimeModularGates.wordNat x < N)
    (hNonzero : PrimeModularGates.wordValueMod N x ≠ 0) :
    (PrimeModularGates.decode (runCompiled (compileInverse f t N xs ones mi) wires).value : ZMod N) =
      (PrimeModularGates.wordValueMod N x)⁻¹ := by
  rw [compileInverse, runCompiled_value, compilePow_value f t N xs ones mi _ wires x hf ht hx ho hm]
  exact PrimeModularGates.fermatInverseWord_value x hCapacity hReduced hNonzero

theorem compileInverse_lengths (f t N : ℕ) (xs ones mi : List ℕ)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    (compileInverse f t N xs ones mi).gates.length = (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2) ∧
    (compileInverse f t N xs ones mi).outputs.length = xs.length := by
  simpa only [compileInverse, PrimeModularGates.encode_length] using
    compilePow_lengths f t xs ones mi (PrimeModularGates.encode (Nat.size (N-2)) (N-2)) ho hm

theorem compileInverse_valid (f t N n : ℕ) (xs ones mi : List ℕ)
    (hol : ones.length = xs.length) (hml : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hx : ∀ i ∈ xs, i < n)
    (ho : ∀ i ∈ ones, i < n) (hm : ∀ i ∈ mi, i < n) :
    WellFormed n (compileInverse f t N xs ones mi).gates ∧
      ∀ i ∈ (compileInverse f t N xs ones mi).outputs,
        i < n+(compileInverse f t N xs ones mi).gates.length :=
  compilePow_valid f t n xs ones mi _ hol hml hf ht hx ho hm

theorem compileInverse_steps_le (f t N : ℕ) (xs ones mi : List ℕ) (wires : List Bool)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    let g := (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)
    (runCompiled (compileInverse f t N xs ones mi) wires).steps ≤
      2 + g*(2*wires.length+2*g+5) + xs.length*(wires.length+g+3) := by
  simpa only [compileInverse, PrimeModularGates.encode_length] using
    compilePow_steps_le f t xs ones mi (PrimeModularGates.encode (Nat.size (N-2)) (N-2)) wires ho hm

example : (runCompiled (compilePow 0 1 [2,3,4] [1,0,0] [5,6,7] [])
    [false,true,false,true,false,true,true,false]).value = [true,false,false] := by decide

/-! ### Four-way word-read netlist compilation -/

def read4Lower (lo : ℕ) (cells : Fin 4 → List ℕ) : CompiledWord :=
  compileWordMux lo ((cells 1).zip (cells 0))
def read4Upper (lo : ℕ) (cells : Fin 4 → List ℕ) : CompiledWord :=
  let lower := read4Lower lo cells
  compileWordMux (lo+lower.gates.length)
    ((shiftRefs (cells 3) lower.gates.length).zip (shiftRefs (cells 2) lower.gates.length))
def read4Final (lo hi : ℕ) (cells : Fin 4 → List ℕ) : CompiledWord :=
  let lower := read4Lower lo cells
  let upper := read4Upper lo cells
  compileWordMux (hi+lower.gates.length+upper.gates.length)
    (upper.outputs.zip (shiftRefs lower.outputs upper.gates.length))
/-- Four-way word read. Both two-bit address wires remain in the original
input store; every stage shifts preserved references by prior gate counts. -/
def compileRead4 (lo hi : ℕ) (cells : Fin 4 → List ℕ) : CompiledWord :=
  let lower := read4Lower lo cells
  let upper := read4Upper lo cells
  let finish := read4Final lo hi cells
  ⟨lower.gates ++ upper.gates ++ finish.gates, finish.outputs⟩

theorem read4Stage_lengths (lo hi width : ℕ) (cells : Fin 4 → List ℕ)
    (hc : ∀ i, (cells i).length = width) :
    (read4Lower lo cells).gates.length = 3*width ∧ (read4Lower lo cells).outputs.length = width ∧
    (read4Upper lo cells).gates.length = 3*width ∧ (read4Upper lo cells).outputs.length = width ∧
    (read4Final lo hi cells).gates.length = 3*width ∧ (read4Final lo hi cells).outputs.length = width := by
  simp [read4Lower, read4Upper, read4Final, hc]

theorem compileRead4_lengths (lo hi width : ℕ) (cells : Fin 4 → List ℕ)
    (hc : ∀ i, (cells i).length = width) :
    (compileRead4 lo hi cells).gates.length = 9*width ∧
    (compileRead4 lo hi cells).outputs.length = width := by
  have h := read4Stage_lengths lo hi width cells hc
  simp only [compileRead4, List.length_append, h.1, h.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2]
  constructor
  · omega
  · trivial

theorem compileRead4_value (lo hi width : ℕ) (cells : Fin 4 → List ℕ) (wires : List Bool)
    (hc : ∀ i, (cells i).length = width) :
    readOutputs (eval (compileRead4 lo hi cells).gates wires) (compileRead4 lo hi cells).outputs =
      readOutputs wires (cells (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))) := by
  have hl : readOutputs (eval (read4Lower lo cells).gates wires) (read4Lower lo cells).outputs =
      if wires.getD lo false then readOutputs wires (cells 1) else readOutputs wires (cells 0) := by
    exact compileWordMux_zip_value lo (cells 1) (cells 0) wires (by rw [hc, hc])
  have hu : readOutputs (eval (read4Upper lo cells).gates (eval (read4Lower lo cells).gates wires))
      (read4Upper lo cells).outputs =
      if wires.getD lo false then readOutputs wires (cells 3) else readOutputs wires (cells 2) := by
    rw [read4Upper, compileWordMux_zip_value _ _ _ _ (by simp [hc]), eval_getD_old,
      read_shiftRefs, read_shiftRefs]
  have hlen := read4Stage_lengths lo hi width cells hc
  simp only [compileRead4, eval_append, read4Final]
  rw [compileWordMux_zip_value _ _ _ _ (by simp [hlen.2.1, hlen.2.2.2.1]),
    eval_getD_old, eval_getD_old, hu, read_shiftRefs, hl]
  cases hLo : wires.getD lo false <;> cases hHi : wires.getD hi false <;>
    simp [PrimeModularGates.wordIndex2]

theorem compileRead4_matches_readFourWords {width : ℕ} (lo hi : ℕ)
    (refs : Fin 4 → List ℕ) (wires : List Bool) (cells : Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ i, readOutputs wires (refs i) = (cells i).val) :
    (runCompiled (compileRead4 lo hi refs) wires).value =
      (PrimeModularGates.readFourWords (wires.getD lo false) (wires.getD hi false) cells).value.val := by
  have hlen : ∀ i, (refs i).length = width := by
    intro i
    simpa only [readOutputs, List.length_map, (cells i).property] using congrArg List.length (hc i)
  rw [runCompiled_value, compileRead4_value lo hi width refs wires hlen,
    PrimeModularGates.readFourWords_value, hc]

theorem compileRead4_valid (lo hi width n : ℕ) (cells : Fin 4 → List ℕ)
    (hc : ∀ i, (cells i).length = width) (hlo : lo < n) (hhi : hi < n)
    (href : ∀ r, ∀ i ∈ cells r, i < n) :
    WellFormed n (compileRead4 lo hi cells).gates ∧
      ∀ i ∈ (compileRead4 lo hi cells).outputs, i < n+(compileRead4 lo hi cells).gates.length := by
  have hlen := read4Stage_lengths lo hi width cells hc
  have hl : WellFormed n (read4Lower lo cells).gates :=
    compileWordMux_wellFormed lo n _ hlo (zip_reference_bounds _ _ _ (by rw [hc, hc]) (href 1) (href 0))
  have hloOut : ∀ i ∈ (read4Lower lo cells).outputs, i < n+(read4Lower lo cells).gates.length :=
    compileWordMux_outputs_in_range lo n _
  have hu : WellFormed (n+(read4Lower lo cells).gates.length) (read4Upper lo cells).gates := by
    apply compileWordMux_wellFormed
    · omega
    · exact zip_reference_bounds _ _ _ (by simp [hc])
        (shiftRefs_valid (cells 3) n _ (href 3)) (shiftRefs_valid (cells 2) n _ (href 2))
  have huOut : ∀ i ∈ (read4Upper lo cells).outputs,
      i < n+(read4Lower lo cells).gates.length+(read4Upper lo cells).gates.length :=
    compileWordMux_outputs_in_range _ _ _
  have hf : WellFormed (n+(read4Lower lo cells).gates.length+(read4Upper lo cells).gates.length)
      (read4Final lo hi cells).gates := by
    apply compileWordMux_wellFormed
    · omega
    · exact zip_reference_bounds _ _ _ (by simp [hlen.2.1, hlen.2.2.2.1]) huOut
        (shiftRefs_valid _ _ _ hloOut)
  have hfOut : ∀ i ∈ (read4Final lo hi cells).outputs,
      i < n+(read4Lower lo cells).gates.length+(read4Upper lo cells).gates.length+(read4Final lo hi cells).gates.length :=
    compileWordMux_outputs_in_range _ _ _
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨(wellFormed_append _ _ _).mpr ⟨hl, hu⟩,
      by simpa only [List.length_append, Nat.add_assoc] using hf⟩
  · intro i hi
    have h := hfOut i hi
    simpa only [compileRead4, List.length_append, Nat.add_assoc] using h

theorem compileRead4_steps_le (lo hi width : ℕ) (cells : Fin 4 → List ℕ) (wires : List Bool)
    (hc : ∀ i, (cells i).length = width) :
    (runCompiled (compileRead4 lo hi cells) wires).steps ≤
      2+19*wires.length*width+171*width^2+48*width := by
  have h := runCompiled_steps_le (compileRead4 lo hi cells) wires
  rw [(compileRead4_lengths lo hi width cells hc).1, (compileRead4_lengths lo hi width cells hc).2] at h
  nlinarith

-- Distinct two-bit cells encode their own addresses.
example : (runCompiled (compileRead4 0 1 ![[2,2],[3,2],[2,3],[3,3]])
    [false,false,false,true]).value = [false,false] := by decide
example : (runCompiled (compileRead4 0 1 ![[2,2],[3,2],[2,3],[3,3]])
    [true,false,false,true]).value = [true,false] := by decide
example : (runCompiled (compileRead4 0 1 ![[2,2],[3,2],[2,3],[3,3]])
    [false,true,false,true]).value = [false,true] := by decide
example : (runCompiled (compileRead4 0 1 ![[2,2],[3,2],[2,3],[3,3]])
    [true,true,false,true]).value = [true,true] := by decide
example : (runCompiled (compileRead4 0 1 (fun _ => [])) [false,true]).value = [] := by decide

/-! ### Sixteen-cell word-store read compilation -/

structure CompiledRows (n : ℕ) where
  gates : List Gate
  outputs : Fin n → List ℕ

/-- Read a common column in all rows, preserving every selected output. -/
def compileRows (lo hi : ℕ) : {n : ℕ} → (Fin n → Fin 4 → List ℕ) → CompiledRows n
  | 0, _ => ⟨[], Fin.elim0⟩
  | n+1, cells =>
    let tail := compileRows lo hi (fun i : Fin n => cells i.succ)
    let head := compileRead4 (lo+tail.gates.length) (hi+tail.gates.length)
      (fun c => shiftRefs (cells 0 c) tail.gates.length)
    ⟨tail.gates ++ head.gates, Fin.cases head.outputs (fun i => shiftRefs (tail.outputs i) head.gates.length)⟩

theorem compileRows_lengths {n : ℕ} (lo hi width : ℕ) (cells : Fin n → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (compileRows lo hi cells).gates.length = 9*width*n ∧
      ∀ r, ((compileRows lo hi cells).outputs r).length = width := by
  induction n with
  | zero => simp [compileRows]
  | succ n ih =>
    have ht := ih (fun i => cells i.succ) (fun i c => hc i.succ c)
    have hh := compileRead4_lengths (lo+(compileRows lo hi (fun i : Fin n => cells i.succ)).gates.length)
      (hi+(compileRows lo hi (fun i : Fin n => cells i.succ)).gates.length) width
      (fun c => shiftRefs (cells 0 c) (compileRows lo hi (fun i : Fin n => cells i.succ)).gates.length)
      (by intro c; simp [hc])
    constructor
    · simp only [compileRows, List.length_append]
      rw [hh.1, ht.1]
      ring
    · intro r
      cases r using Fin.cases with
      | zero => exact hh.2
      | succ r => simpa only [compileRows, Fin.cases_succ, shiftRefs_length] using ht.2 r

theorem compileRows_value {n : ℕ} (lo hi width : ℕ) (cells : Fin n → Fin 4 → List ℕ)
    (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) (r : Fin n) :
    readOutputs (eval (compileRows lo hi cells).gates wires) ((compileRows lo hi cells).outputs r) =
      readOutputs wires (cells r (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))) := by
  induction n with
  | zero => exact Fin.elim0 r
  | succ n ih =>
    cases r using Fin.cases with
    | zero =>
      simp only [compileRows, eval_append, Fin.cases_zero]
      rw [compileRead4_value _ _ width _ _ (by intro c; simp [hc]),
        eval_getD_old, eval_getD_old, read_shiftRefs]
    | succ r =>
      simp only [compileRows, eval_append, Fin.cases_succ]
      rw [read_shiftRefs]
      exact ih (fun i => cells i.succ) (fun i c => hc i.succ c) r

theorem compileRows_valid {n : ℕ} (lo hi width size : ℕ) (cells : Fin n → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (hlo : lo < size) (hhi : hi < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) :
    WellFormed size (compileRows lo hi cells).gates ∧
      ∀ r, ∀ i ∈ (compileRows lo hi cells).outputs r,
        i < size+(compileRows lo hi cells).gates.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileRows lo hi (fun i : Fin n => cells i.succ)
    have ht := ih (fun i => cells i.succ) (fun i c => hc i.succ c) (fun i c => href i.succ c)
    have hh := compileRead4_valid (lo+tail.gates.length) (hi+tail.gates.length) width (size+tail.gates.length)
      (fun c => shiftRefs (cells 0 c) tail.gates.length) (by intro c; simp [hc]) (by omega) (by omega)
      (fun c => shiftRefs_valid (cells 0 c) size _ (href 0 c))
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨ht.1, hh.1⟩
    · intro r
      cases r using Fin.cases with
      | zero =>
        intro i hi
        have h := hh.2 i hi
        simpa only [compileRows, List.length_append, Nat.add_assoc] using h
      | succ r =>
        have h := shiftRefs_valid (tail.outputs r) (size+tail.gates.length)
          (compileRead4 (lo+tail.gates.length) (hi+tail.gates.length)
            (fun c => shiftRefs (cells 0 c) tail.gates.length)).gates.length (ht.2 r)
        simpa only [compileRows, Fin.cases_succ, List.length_append, Nat.add_assoc] using h

/-- Read a sixteen-cell store through four column selectors and one row
selector. Input materialization and netlist construction are not charged. -/
def compileReadStore (rowLo rowHi colLo colHi : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let rows := compileRows colLo colHi cells
  let final := compileRead4 (rowLo+rows.gates.length) (rowHi+rows.gates.length) rows.outputs
  ⟨rows.gates ++ final.gates, final.outputs⟩

theorem compileReadStore_lengths (rowLo rowHi colLo colHi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (compileReadStore rowLo rowHi colLo colHi cells).gates.length = 45*width ∧
    (compileReadStore rowLo rowHi colLo colHi cells).outputs.length = width := by
  have hr := compileRows_lengths colLo colHi width cells hc
  have hf := compileRead4_lengths (rowLo+(compileRows colLo colHi cells).gates.length)
    (rowHi+(compileRows colLo colHi cells).gates.length) width (compileRows colLo colHi cells).outputs hr.2
  simp only [compileReadStore, List.length_append]
  rw [hf.1, hf.2, hr.1]
  constructor
  · omega
  · trivial

theorem compileReadStore_value (rowLo rowHi colLo colHi width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) :
    readOutputs (eval (compileReadStore rowLo rowHi colLo colHi cells).gates wires)
      (compileReadStore rowLo rowHi colLo colHi cells).outputs =
      readOutputs wires (cells
        (PrimeModularGates.wordIndex2 (wires.getD rowLo false) (wires.getD rowHi false))
        (PrimeModularGates.wordIndex2 (wires.getD colLo false) (wires.getD colHi false))) := by
  simp only [compileReadStore, eval_append]
  rw [compileRead4_value _ _ width _ _ (compileRows_lengths colLo colHi width cells hc).2,
    eval_getD_old, eval_getD_old, compileRows_value colLo colHi width cells wires hc]

theorem compileReadStore_matches_readWordStore4 {width : ℕ} (rowLo rowHi colLo colHi : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val) :
    (runCompiled (compileReadStore rowLo rowHi colLo colHi refs) wires).value =
      (PrimeModularGates.readWordStore4 (wires.getD rowLo false) (wires.getD rowHi false)
        (wires.getD colLo false) (wires.getD colHi false) cells).value.val := by
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  rw [runCompiled_value, compileReadStore_value rowLo rowHi colLo colHi width refs wires hlen,
    PrimeModularGates.readWordStore4_value, hc]

theorem compileReadStore_valid (rowLo rowHi colLo colHi width size : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (hc : ∀ r c, (cells r c).length = width)
    (hrlo : rowLo < size) (hrhi : rowHi < size) (hclo : colLo < size) (hchi : colHi < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) :
    WellFormed size (compileReadStore rowLo rowHi colLo colHi cells).gates ∧
      ∀ i ∈ (compileReadStore rowLo rowHi colLo colHi cells).outputs,
        i < size+(compileReadStore rowLo rowHi colLo colHi cells).gates.length := by
  have hr := compileRows_valid colLo colHi width size cells hc hclo hchi href
  have hf := compileRead4_valid (rowLo+(compileRows colLo colHi cells).gates.length)
    (rowHi+(compileRows colLo colHi cells).gates.length) width (size+(compileRows colLo colHi cells).gates.length)
    (compileRows colLo colHi cells).outputs (compileRows_lengths colLo colHi width cells hc).2
    (by omega) (by omega) hr.2
  simp only [compileReadStore]
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hr.1, hf.1⟩
  · intro i hi
    have h := hf.2 i hi
    simpa only [compileReadStore, List.length_append, Nat.add_assoc] using h

theorem compileReadStore_steps_le (rowLo rowHi colLo colHi width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) :
    (runCompiled (compileReadStore rowLo rowHi colLo colHi cells) wires).steps ≤
      2+91*wires.length*width+4095*width^2+228*width := by
  have h := runCompiled_steps_le (compileReadStore rowLo rowHi colLo colHi cells) wires
  rw [(compileReadStore_lengths rowLo rowHi colLo colHi width cells hc).1,
    (compileReadStore_lengths rowLo rowHi colLo colHi width cells hc).2] at h
  nlinarith

example : (runCompiled (compileReadStore 0 1 2 3 (fun _ _ => []))
    [false,true,true,false]).value = [] := by decide

/-! ### Two-bit write-address decoder netlist -/

/-- Shared complemented address bits, followed by four AND outputs. -/
def compileDecode2 (lo hi truth : ℕ) : CompiledWord :=
  ⟨[⟨.xor,lo,truth⟩, ⟨.xor,hi+1,truth+1⟩,
    ⟨.and,1,0⟩, ⟨.and,lo+3,1⟩, ⟨.and,3,hi+4⟩, ⟨.and,lo+5,hi+5⟩], [3,2,1,0]⟩

def decoderOutput : Fin 4 → ℕ := ![3,2,1,0]

@[simp] theorem compileDecode2_length (lo hi truth : ℕ) :
    (compileDecode2 lo hi truth).gates.length = 6 := rfl

@[simp] theorem compileDecode2_outputs_length (lo hi truth : ℕ) :
    (compileDecode2 lo hi truth).outputs.length = 4 := rfl

theorem compileDecode2_value (lo hi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (i : Fin 4) :
    (eval (compileDecode2 lo hi truth).gates wires).getD (decoderOutput i) false =
      (PrimeModularGates.decodeAddress2 (wires.getD lo false) (wires.getD hi false)).value i := by
  have ht' : wires[truth]?.getD false = true := ht
  fin_cases i <;> simp [compileDecode2, decoderOutput, eval, evalGate, Op.apply,
    PrimeModularGates.decodeAddress2, PrimeModularGates.emitXor, PrimeModularGates.emitAnd, List.getD, ht']

theorem compileDecode2_selected (lo hi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (i : Fin 4) :
    (eval (compileDecode2 lo hi truth).gates wires).getD (decoderOutput i) false = true ↔
      i = PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false) := by
  rw [compileDecode2_value lo hi truth wires ht i, PrimeModularGates.decodeAddress2_value]
  simp

theorem compileDecode2_unique (lo hi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    ∃! i : Fin 4, (eval (compileDecode2 lo hi truth).gates wires).getD (decoderOutput i) false = true := by
  simp only [compileDecode2_selected lo hi truth wires ht]
  exact existsUnique_eq

theorem compileDecode2_gathered (lo hi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (runCompiled (compileDecode2 lo hi truth) wires).value =
      List.ofFn (PrimeModularGates.decodeAddress2 (wires.getD lo false) (wires.getD hi false)).value := by
  rw [runCompiled_value]
  have hlist : (compileDecode2 lo hi truth).outputs = List.ofFn decoderOutput := by
    change [3,2,1,0] = List.ofFn decoderOutput
    decide
  rw [readOutputs, hlist, List.map_ofFn]
  congr 1
  funext i
  exact compileDecode2_value lo hi truth wires ht i

theorem compileDecode2_valid (lo hi truth n : ℕ) (hlo : lo < n) (hhi : hi < n) (ht : truth < n) :
    WellFormed n (compileDecode2 lo hi truth).gates ∧
      ∀ i ∈ (compileDecode2 lo hi truth).outputs, i < n+(compileDecode2 lo hi truth).gates.length := by
  simp [compileDecode2, WellFormed]
  omega

theorem decoderOutput_valid (lo hi truth n : ℕ) (i : Fin 4) :
    decoderOutput i < n+(compileDecode2 lo hi truth).gates.length := by
  fin_cases i <;> simp [decoderOutput]

theorem compileDecode2_steps_le (lo hi truth : ℕ) (wires : List Bool) :
    (runCompiled (compileDecode2 lo hi truth) wires).steps ≤ 16*wires.length+140 := by
  have h := runCompiled_steps_le (compileDecode2 lo hi truth) wires
  rw [compileDecode2_length, compileDecode2_outputs_length] at h
  omega

example : (runCompiled (compileDecode2 0 1 2) [false,false,true]).value = [true,false,false,false] := by decide
example : (runCompiled (compileDecode2 0 1 2) [true,false,true]).value = [false,true,false,false] := by decide
example : (runCompiled (compileDecode2 0 1 2) [false,true,true]).value = [false,false,true,false] := by decide
example : (runCompiled (compileDecode2 0 1 2) [true,true,true]).value = [false,false,false,true] := by decide
example : (runCompiled (compileDecode2 0 0 0) [true]).value = [false,false,false,true] := by decide

/-! ### Selected word-update netlists -/

/-- One selector AND followed by a word mux. -/
def compileCellWrite (row col : ℕ) (newWord oldWord : List ℕ) : CompiledWord :=
  let selected := [⟨Op.and, row, col⟩]
  let mux := compileWordMux 0 ((shiftRefs newWord 1).zip (shiftRefs oldWord 1))
  ⟨selected ++ mux.gates, mux.outputs⟩

theorem compileCellWrite_lengths (row col : ℕ) (newWord oldWord : List ℕ)
    (hl : oldWord.length = newWord.length) :
    (compileCellWrite row col newWord oldWord).gates.length = 3*newWord.length+1 ∧
    (compileCellWrite row col newWord oldWord).outputs.length = newWord.length := by
  simp [compileCellWrite, hl]

theorem compileCellWrite_value (row col : ℕ) (newWord oldWord : List ℕ) (wires : List Bool)
    (hl : oldWord.length = newWord.length) :
    readOutputs (eval (compileCellWrite row col newWord oldWord).gates wires)
      (compileCellWrite row col newWord oldWord).outputs =
      if wires.getD row false && wires.getD col false then readOutputs wires newWord else readOutputs wires oldWord := by
  simp only [compileCellWrite, eval_append]
  rw [compileWordMux_zip_value _ _ _ _ (by simp [hl])]
  have hn := read_shiftRefs [⟨Op.and,row,col⟩] wires newWord
  have ho := read_shiftRefs [⟨Op.and,row,col⟩] wires oldWord
  simp only [List.length_cons, List.length_nil, Nat.zero_add] at hn ho
  rw [hn, ho]
  simp only [eval, evalGate, Op.apply, List.getD_cons_zero]

theorem compileCellWrite_valid (row col size : ℕ) (newWord oldWord : List ℕ)
    (hl : oldWord.length = newWord.length) (hr : row < size) (hc : col < size)
    (hn : ∀ i ∈ newWord, i < size) (ho : ∀ i ∈ oldWord, i < size) :
    WellFormed size (compileCellWrite row col newWord oldWord).gates ∧
      ∀ i ∈ (compileCellWrite row col newWord oldWord).outputs,
        i < size+(compileCellWrite row col newWord oldWord).gates.length := by
  have hp := zip_reference_bounds (shiftRefs newWord 1) (shiftRefs oldWord 1) (size+1)
    (by simp [hl]) (shiftRefs_valid newWord size 1 hn) (shiftRefs_valid oldWord size 1 ho)
  have hm := compileWordMux_wellFormed 0 (size+1) _ (by omega) hp
  have hout := compileWordMux_outputs_in_range 0 (size+1) ((shiftRefs newWord 1).zip (shiftRefs oldWord 1))
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨⟨hr,hc,trivial⟩, hm⟩
  · intro i hi
    have h := hout i hi
    simpa only [compileCellWrite, List.length_append, List.length_cons, List.length_nil, Nat.add_assoc, Nat.zero_add] using h

/-- Simultaneous next-state words: every update reads original input words. -/
def compileWrites (newWord : List ℕ) : {n : ℕ} → (Fin n → ℕ × ℕ) → (Fin n → List ℕ) → CompiledRows n
  | 0, _, _ => ⟨[], Fin.elim0⟩
  | n+1, selectors, cells =>
    let tail := compileWrites newWord (fun i : Fin n => selectors i.succ) (fun i => cells i.succ)
    let head := compileCellWrite ((selectors 0).1+tail.gates.length) ((selectors 0).2+tail.gates.length)
      (shiftRefs newWord tail.gates.length) (shiftRefs (cells 0) tail.gates.length)
    ⟨tail.gates ++ head.gates, Fin.cases head.outputs (fun i => shiftRefs (tail.outputs i) head.gates.length)⟩

theorem compileWrites_lengths {n : ℕ} (newWord : List ℕ) (selectors : Fin n → ℕ × ℕ) (cells : Fin n → List ℕ)
    (hc : ∀ i, (cells i).length = newWord.length) :
    (compileWrites newWord selectors cells).gates.length = (3*newWord.length+1)*n ∧
      ∀ i, ((compileWrites newWord selectors cells).outputs i).length = newWord.length := by
  induction n with
  | zero => simp [compileWrites]
  | succ n ih =>
    let tail := compileWrites newWord (fun i : Fin n => selectors i.succ) (fun i => cells i.succ)
    have ht := ih (fun i => selectors i.succ) (fun i => cells i.succ) (fun i => hc i.succ)
    have hh := compileCellWrite_lengths ((selectors 0).1+tail.gates.length) ((selectors 0).2+tail.gates.length)
      (shiftRefs newWord tail.gates.length) (shiftRefs (cells 0) tail.gates.length) (by simp [hc])
    constructor
    · simp only [compileWrites, List.length_append]
      rw [hh.1, ht.1, shiftRefs_length]
      ring
    · intro i
      cases i using Fin.cases with
      | zero => simpa only [compileWrites, Fin.cases_zero, shiftRefs_length] using hh.2
      | succ i => simpa only [compileWrites, Fin.cases_succ, shiftRefs_length] using ht.2 i

theorem compileWrites_value {n : ℕ} (newWord : List ℕ) (selectors : Fin n → ℕ × ℕ) (cells : Fin n → List ℕ)
    (wires : List Bool) (hc : ∀ i, (cells i).length = newWord.length) (i : Fin n) :
    readOutputs (eval (compileWrites newWord selectors cells).gates wires)
      ((compileWrites newWord selectors cells).outputs i) =
      if wires.getD (selectors i).1 false && wires.getD (selectors i).2 false
      then readOutputs wires newWord else readOutputs wires (cells i) := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    cases i using Fin.cases with
    | zero =>
      simp only [compileWrites, eval_append, Fin.cases_zero]
      rw [compileCellWrite_value _ _ _ _ _ (by simp [hc]),
        eval_getD_old, eval_getD_old, read_shiftRefs, read_shiftRefs]
    | succ i =>
      simp only [compileWrites, eval_append, Fin.cases_succ]
      rw [read_shiftRefs]
      exact ih (fun i => selectors i.succ) (fun i => cells i.succ) (fun i => hc i.succ) i

theorem compileWrites_valid {n : ℕ} (newWord : List ℕ) (selectors : Fin n → ℕ × ℕ) (cells : Fin n → List ℕ)
    (size : ℕ) (hc : ∀ i, (cells i).length = newWord.length)
    (hs : ∀ i, (selectors i).1 < size ∧ (selectors i).2 < size)
    (hn : ∀ i ∈ newWord, i < size) (href : ∀ r, ∀ i ∈ cells r, i < size) :
    WellFormed size (compileWrites newWord selectors cells).gates ∧
      ∀ r, ∀ i ∈ (compileWrites newWord selectors cells).outputs r,
        i < size+(compileWrites newWord selectors cells).gates.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileWrites newWord (fun i : Fin n => selectors i.succ) (fun i => cells i.succ)
    have ht := ih (fun i => selectors i.succ) (fun i => cells i.succ) (fun i => hc i.succ)
      (fun i => hs i.succ) (fun i => href i.succ)
    have hs0 := hs 0
    let head := compileCellWrite ((selectors 0).1+tail.gates.length) ((selectors 0).2+tail.gates.length)
      (shiftRefs newWord tail.gates.length) (shiftRefs (cells 0) tail.gates.length)
    have hh := compileCellWrite_valid ((selectors 0).1+tail.gates.length) ((selectors 0).2+tail.gates.length)
      (size+tail.gates.length) (shiftRefs newWord tail.gates.length) (shiftRefs (cells 0) tail.gates.length)
      (by simp [hc]) (by omega) (by omega) (shiftRefs_valid newWord size _ hn) (shiftRefs_valid (cells 0) size _ (href 0))
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨ht.1,hh.1⟩
    · intro r
      cases r using Fin.cases with
      | zero =>
        intro i hi
        have h := hh.2 i hi
        simpa only [compileWrites, List.length_append, Nat.add_assoc] using h
      | succ r =>
        have h := shiftRefs_valid (tail.outputs r) (size+tail.gates.length) head.gates.length (ht.2 r)
        simpa only [compileWrites, Fin.cases_succ, List.length_append, Nat.add_assoc] using h

def flattenRows {n : ℕ} (program : CompiledRows n) : CompiledWord :=
  ⟨program.gates, (List.ofFn program.outputs).flatten⟩

theorem flattenRows_outputs_length {n : ℕ} (program : CompiledRows n) (width : ℕ)
    (hw : ∀ i, (program.outputs i).length = width) :
    (flattenRows program).outputs.length = n*width := by
  simp [flattenRows, List.length_flatten, List.map_ofFn, Function.comp_def, hw]

theorem compileWrites_steps_le {n : ℕ} (newWord : List ℕ) (selectors : Fin n → ℕ × ℕ) (cells : Fin n → List ℕ)
    (wires : List Bool) (hc : ∀ i, (cells i).length = newWord.length) :
    let g := (3*newWord.length+1)*n
    (runCompiled (flattenRows (compileWrites newWord selectors cells)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(n*newWord.length)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileWrites newWord selectors cells)) wires
  rw [flattenRows_outputs_length _ _ (compileWrites_lengths newWord selectors cells hc).2] at h
  simpa only [flattenRows, (compileWrites_lengths newWord selectors cells hc).1] using h

theorem flattenRows_value {n : ℕ} (program : CompiledRows n) (wires : List Bool) :
    (runCompiled (flattenRows program) wires).value =
      (List.ofFn (fun i => readOutputs (eval program.gates wires) (program.outputs i))).flatten := by
  rw [runCompiled_value]
  simp [flattenRows, readOutputs, List.map_flatten, List.map_ofFn, Function.comp_def]

example : (runCompiled (compileCellWrite 0 1 [2,3] [4,5])
    [true,true,true,false,false,true]).value = [true,false] := by decide
example : (runCompiled (compileCellWrite 0 1 [2,3] [4,5])
    [true,false,true,false,false,true]).value = [false,true] := by decide
example : (runCompiled (compileCellWrite 0 1 [2,3] [2,3])
    [false,true,true,false]).value = [true,false] := by decide
example : (runCompiled (flattenRows (compileWrites [2,3] ![(0,1),(0,3)] ![[4,5],[6,7]]))
    [true,true,true,false,false,true,true,true]).value = [true,false,true,true] := by decide
example : (runCompiled (compileCellWrite 0 1 [] []) [true,true]).value = [] := by decide

/-! ### Sixteen-cell selected store-write compilation -/

def storeIndex (r c : Fin 4) : Fin 16 := ⟨4*r.val+c.val, by omega⟩
def storeRow (i : Fin 16) : Fin 4 := ⟨i.val/4, by omega⟩
def storeCol (i : Fin 16) : Fin 4 := ⟨i.val%4, by omega⟩
@[simp] theorem storeRow_index (r c : Fin 4) : storeRow (storeIndex r c) = r := by
  apply Fin.ext
  dsimp [storeRow, storeIndex]
  omega
@[simp] theorem storeCol_index (r c : Fin 4) : storeCol (storeIndex r c) = c := by
  apply Fin.ext
  dsimp [storeCol, storeIndex]
  omega

def writeDecoders (rlo rhi clo chi truth : ℕ) : List Gate :=
  (compileDecode2 rlo rhi truth).gates ++ (compileDecode2 (clo+6) (chi+6) (truth+6)).gates
@[simp] theorem writeDecoders_length (rlo rhi clo chi truth : ℕ) :
    (writeDecoders rlo rhi clo chi truth).length = 12 := rfl

def writeSelectors (i : Fin 16) : ℕ × ℕ :=
  (decoderOutput (storeRow i)+6, decoderOutput (storeCol i))

theorem writeDecoders_row (rlo rhi clo chi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r : Fin 4) :
    (eval (writeDecoders rlo rhi clo chi truth) wires).getD (decoderOutput r+6) false =
      (PrimeModularGates.decodeAddress2 (wires.getD rlo false) (wires.getD rhi false)).value r := by
  rw [writeDecoders, eval_append]
  have h := eval_getD_old (compileDecode2 (clo+6) (chi+6) (truth+6)).gates
    (eval (compileDecode2 rlo rhi truth).gates wires) (decoderOutput r)
  simp only [compileDecode2_length] at h
  rw [h, compileDecode2_value rlo rhi truth wires ht r]

theorem writeDecoders_col (rlo rhi clo chi truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (c : Fin 4) :
    (eval (writeDecoders rlo rhi clo chi truth) wires).getD (decoderOutput c) false =
      (PrimeModularGates.decodeAddress2 (wires.getD clo false) (wires.getD chi false)).value c := by
  have hs (i : ℕ) : (eval (compileDecode2 rlo rhi truth).gates wires).getD (i+6) false = wires.getD i false := by
    simpa only [compileDecode2_length] using eval_getD_old (compileDecode2 rlo rhi truth).gates wires i
  rw [writeDecoders, eval_append, compileDecode2_value _ _ _ _ (by rw [hs]; exact ht), hs, hs]

/-- Shared row/column decoders feed sixteen simultaneous next-state words.
Input storage, construction and allocation are outside the execution model. -/
def compileWriteStore (rlo rhi clo chi truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) : CompiledRows 16 :=
  let decoders := writeDecoders rlo rhi clo chi truth
  let updates := compileWrites (shiftRefs newWord decoders.length) writeSelectors
    (fun i => shiftRefs (cells (storeRow i) (storeCol i)) decoders.length)
  ⟨decoders ++ updates.gates, updates.outputs⟩

theorem compileWriteStore_lengths (rlo rhi clo chi truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) (hc : ∀ r c, (cells r c).length = newWord.length) :
    (compileWriteStore rlo rhi clo chi truth cells newWord).gates.length = 48*newWord.length+28 ∧
      ∀ i, ((compileWriteStore rlo rhi clo chi truth cells newWord).outputs i).length = newWord.length := by
  have hu := compileWrites_lengths (shiftRefs newWord (writeDecoders rlo rhi clo chi truth).length) writeSelectors
    (fun i => shiftRefs (cells (storeRow i) (storeCol i)) (writeDecoders rlo rhi clo chi truth).length)
    (by intro i; simp [hc])
  simp only [compileWriteStore, List.length_append]
  rw [hu.1]
  simp only [shiftRefs_length, writeDecoders_length] at hu ⊢
  constructor
  · omega
  · exact hu.2

theorem compileWriteStore_value (rlo rhi clo chi truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = newWord.length)
    (ht : wires.getD truth false = true) (r c : Fin 4) :
    readOutputs (eval (compileWriteStore rlo rhi clo chi truth cells newWord).gates wires)
      ((compileWriteStore rlo rhi clo chi truth cells newWord).outputs (storeIndex r c)) =
      if r = PrimeModularGates.wordIndex2 (wires.getD rlo false) (wires.getD rhi false) ∧
         c = PrimeModularGates.wordIndex2 (wires.getD clo false) (wires.getD chi false)
      then readOutputs wires newWord else readOutputs wires (cells r c) := by
  simp only [compileWriteStore, eval_append]
  rw [compileWrites_value _ _ _ _ (by intro i; simp [hc])]
  simp only [writeSelectors, storeRow_index, storeCol_index]
  rw [writeDecoders_row _ _ _ _ _ wires ht, writeDecoders_col _ _ _ _ _ wires ht,
    read_shiftRefs, read_shiftRefs, PrimeModularGates.decodeAddress2_value, PrimeModularGates.decodeAddress2_value]
  simp

theorem writeDecoders_valid (rlo rhi clo chi truth size : ℕ)
    (hrlo : rlo < size) (hrhi : rhi < size) (hclo : clo < size) (hchi : chi < size) (ht : truth < size) :
    WellFormed size (writeDecoders rlo rhi clo chi truth) := by
  have hr := (compileDecode2_valid rlo rhi truth size hrlo hrhi ht).1
  have hc := (compileDecode2_valid (clo+6) (chi+6) (truth+6) (size+6) (by omega) (by omega) (by omega)).1
  exact (wellFormed_append _ _ _).mpr ⟨hr,hc⟩

theorem compileWriteStore_valid (rlo rhi clo chi truth size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) (hc : ∀ r c, (cells r c).length = newWord.length)
    (hrlo : rlo < size) (hrhi : rhi < size) (hclo : clo < size) (hchi : chi < size) (ht : truth < size)
    (hn : ∀ i ∈ newWord, i < size) (href : ∀ r c, ∀ i ∈ cells r c, i < size) :
    WellFormed size (compileWriteStore rlo rhi clo chi truth cells newWord).gates ∧
      ∀ r, ∀ i ∈ (compileWriteStore rlo rhi clo chi truth cells newWord).outputs r,
        i < size+(compileWriteStore rlo rhi clo chi truth cells newWord).gates.length := by
  have hd := writeDecoders_valid rlo rhi clo chi truth size hrlo hrhi hclo hchi ht
  have hs : ∀ i : Fin 16, (writeSelectors i).1 < size+(writeDecoders rlo rhi clo chi truth).length ∧
      (writeSelectors i).2 < size+(writeDecoders rlo rhi clo chi truth).length := by
    intro i
    have hr := decoderOutput_valid rlo rhi truth size (storeRow i)
    have hc := decoderOutput_valid (clo+6) (chi+6) (truth+6) (size+6) (storeCol i)
    simp only [compileDecode2_length] at hr hc
    simp only [writeSelectors, writeDecoders_length]
    omega
  have hu := compileWrites_valid (shiftRefs newWord (writeDecoders rlo rhi clo chi truth).length) writeSelectors
    (fun i => shiftRefs (cells (storeRow i) (storeCol i)) (writeDecoders rlo rhi clo chi truth).length)
    (size+(writeDecoders rlo rhi clo chi truth).length) (by intro i; simp [hc]) hs
    (shiftRefs_valid newWord size _ hn) (fun i => shiftRefs_valid _ size _ (href (storeRow i) (storeCol i)))
  simp only [writeDecoders_length] at hu
  simp only [compileWriteStore, writeDecoders_length]
  constructor
  · rw [wellFormed_append]
    constructor
    · exact hd
    · simp only [writeDecoders_length]
      with_reducible exact hu.1
  · intro r i hi
    have h := hu.2 r i hi
    simpa only [List.length_append, writeDecoders_length, Nat.add_assoc] using h

theorem compileWriteStore_matches_writeWordStore4 {width : ℕ} (rlo rhi clo chi truth : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (newRefs : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) (newWord : PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hn : readOutputs wires newRefs = newWord.val) (ht : wires.getD truth false = true) (r c : Fin 4) :
    readOutputs (eval (compileWriteStore rlo rhi clo chi truth refs newRefs).gates wires)
      ((compileWriteStore rlo rhi clo chi truth refs newRefs).outputs (storeIndex r c)) =
      ((PrimeModularGates.writeWordStore4 (wires.getD rlo false) (wires.getD rhi false)
        (wires.getD clo false) (wires.getD chi false) cells newWord).value r c).val := by
  have hnew : newRefs.length = width := by simpa only [readOutputs, List.length_map, newWord.property] using congrArg List.length hn
  have hlen : ∀ r c, (refs r c).length = newRefs.length := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property, hnew] using congrArg List.length (hc r c)
  rw [compileWriteStore_value rlo rhi clo chi truth refs newRefs wires hlen ht,
    PrimeModularGates.writeWordStore4_value, hn, hc]
  split <;> rfl

theorem compileWriteStore_preserves_other (rlo rhi clo chi truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = newWord.length)
    (ht : wires.getD truth false = true) (r c : Fin 4)
    (hOther : ¬(r = PrimeModularGates.wordIndex2 (wires.getD rlo false) (wires.getD rhi false) ∧
      c = PrimeModularGates.wordIndex2 (wires.getD clo false) (wires.getD chi false))) :
    readOutputs (eval (compileWriteStore rlo rhi clo chi truth cells newWord).gates wires)
      ((compileWriteStore rlo rhi clo chi truth cells newWord).outputs (storeIndex r c)) =
      readOutputs wires (cells r c) := by
  rw [compileWriteStore_value rlo rhi clo chi truth cells newWord wires hc ht r c, ite_eq_right hOther]

theorem compileWriteStore_steps_le (rlo rhi clo chi truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newWord : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = newWord.length) :
    let g := 48*newWord.length+28
    (runCompiled (flattenRows (compileWriteStore rlo rhi clo chi truth cells newWord)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(16*newWord.length)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileWriteStore rlo rhi clo chi truth cells newWord)) wires
  rw [flattenRows_outputs_length _ _ (compileWriteStore_lengths rlo rhi clo chi truth cells newWord hc).2] at h
  simpa only [flattenRows, (compileWriteStore_lengths rlo rhi clo chi truth cells newWord hc).1] using h

/-! ### First-nonzero priority netlist -/

/-- Inputs are zero flags; outputs are the four one-hot selections and empty flag. -/
def compilePriorityMask (truth : ℕ) (z : Fin 4 → ℕ) : CompiledWord :=
  ⟨[⟨.xor,z 0,truth⟩, ⟨.xor,z 1+1,truth+1⟩,
    ⟨.xor,z 2+2,truth+2⟩, ⟨.xor,z 3+3,truth+3⟩,
    ⟨.and,z 0+4,z 1+4⟩, ⟨.and,0,z 2+5⟩,
    ⟨.and,z 0+6,4⟩, ⟨.and,2,4⟩, ⟨.and,2,4⟩, ⟨.and,3,z 3+9⟩], [9,3,2,1,0]⟩

def priorityMaskOutput : Fin 4 → ℕ := ![9,3,2,1]

/-- Output order is low address bit, high address bit, empty flag. -/
def compilePriorityAddress (truth : ℕ) (z : Fin 4 → ℕ) : CompiledWord :=
  ⟨(compilePriorityMask truth z).gates ++ [⟨.or,3,1⟩,⟨.or,3,2⟩], [1,0,2]⟩

@[simp] theorem compilePriorityMask_length (truth : ℕ) (z : Fin 4 → ℕ) :
    (compilePriorityMask truth z).gates.length = 10 := rfl

@[simp] theorem compilePriorityAddress_length (truth : ℕ) (z : Fin 4 → ℕ) :
    (compilePriorityAddress truth z).gates.length = 12 := rfl

theorem compilePriorityMask_value (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (i : Fin 4) :
    (eval (compilePriorityMask truth z).gates wires).getD (priorityMaskOutput i) false =
      (PrimeModularGates.priorityNonzero4 (fun j => wires.getD (z j) false)).value.1 i := by
  have ht' : wires[truth]?.getD false = true := ht
  fin_cases i <;> simp [compilePriorityMask, priorityMaskOutput, eval, evalGate, Op.apply,
    PrimeModularGates.priorityNonzero4, PrimeModularGates.emitXor, PrimeModularGates.emitAnd, List.getD, ht']

theorem compilePriorityMask_empty (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool) :
    (eval (compilePriorityMask truth z).gates wires).getD 0 false = true ↔
      ∀ i, wires.getD (z i) false = true := by
  simp [compilePriorityMask, eval, evalGate, Op.apply, List.getD, Fin.forall_fin_succ, and_assoc]

theorem compilePriorityMask_selected (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (i : Fin 4) :
    (eval (compilePriorityMask truth z).gates wires).getD (priorityMaskOutput i) false = true ↔
      wires.getD (z i) false = false ∧ ∀ j : Fin 4, j < i → wires.getD (z j) false = true := by
  rw [compilePriorityMask_value truth z wires ht i, PrimeModularGates.priorityNonzero4_selected]

theorem compilePriorityAddress_value (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    let out := eval (compilePriorityAddress truth z).gates wires
    ((out.getD 1 false, out.getD 0 false), out.getD 2 false) =
      (PrimeModularGates.priorityAddress4 (fun j => wires.getD (z j) false)).value := by
  have ht' : wires[truth]?.getD false = true := ht
  simp [compilePriorityAddress, compilePriorityMask, eval, evalGate, Op.apply,
    PrimeModularGates.priorityAddress4, PrimeModularGates.priorityNonzero4,
    PrimeModularGates.emitXor, PrimeModularGates.emitAnd, PrimeModularGates.emitOr, List.getD, ht']

theorem compilePriorityAddress_selected (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true)
    (he : (eval (compilePriorityAddress truth z).gates wires).getD 2 false = false) :
    let out := eval (compilePriorityAddress truth z).gates wires
    let i := PrimeModularGates.wordIndex2 (out.getD 1 false) (out.getD 0 false)
    wires.getD (z i) false = false ∧ ∀ j : Fin 4, j < i → wires.getD (z j) false = true := by
  have hv := compilePriorityAddress_value truth z wires ht
  have hlo := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hv
  have hhi := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hv
  have hempty := congrArg (fun p : (Bool × Bool) × Bool => p.2) hv
  dsimp only at hlo hhi hempty ⊢
  rw [hlo, hhi]
  exact (PrimeModularGates.priorityNonzero4_selected _ _).mp
    (PrimeModularGates.priorityAddress4_selected _ (hempty.symm.trans he))

theorem compilePriorityAddress_empty (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (eval (compilePriorityAddress truth z).gates wires).getD 2 false = true ↔
      ∀ i, wires.getD (z i) false = true := by
  have h := congrArg (fun p : (Bool × Bool) × Bool => p.2)
    (compilePriorityAddress_value truth z wires ht)
  dsimp only at h
  rw [h]
  exact PrimeModularGates.priorityNonzero4_empty (fun j => wires.getD (z j) false)

theorem compilePriorityMask_valid (truth n : ℕ) (z : Fin 4 → ℕ)
    (ht : truth < n) (hz : ∀ i, z i < n) :
    WellFormed n (compilePriorityMask truth z).gates ∧
      ∀ i ∈ (compilePriorityMask truth z).outputs, i < n+10 := by
  have h0 := hz 0; have h1 := hz 1; have h2 := hz 2; have h3 := hz 3
  simp [compilePriorityMask, WellFormed]
  omega

theorem compilePriorityAddress_valid (truth n : ℕ) (z : Fin 4 → ℕ)
    (ht : truth < n) (hz : ∀ i, z i < n) :
    WellFormed n (compilePriorityAddress truth z).gates ∧
      ∀ i ∈ (compilePriorityAddress truth z).outputs, i < n+12 := by
  have h0 := hz 0; have h1 := hz 1; have h2 := hz 2; have h3 := hz 3
  simp [compilePriorityAddress, compilePriorityMask, WellFormed]
  omega

theorem compilePriorityMask_steps_le (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool) :
    (runCompiled (compilePriorityMask truth z) wires).steps ≤ 25*wires.length+317 := by
  have h := runCompiled_steps_le (compilePriorityMask truth z) wires
  simp only [compilePriorityMask_length] at h
  have ho : (compilePriorityMask truth z).outputs.length = 5 := rfl
  rw [ho] at h
  nlinarith

theorem compilePriorityAddress_steps_le (truth : ℕ) (z : Fin 4 → ℕ) (wires : List Bool) :
    (runCompiled (compilePriorityAddress truth z) wires).steps ≤ 27*wires.length+395 := by
  have h := runCompiled_steps_le (compilePriorityAddress truth z) wires
  simp only [compilePriorityAddress_length] at h
  have ho : (compilePriorityAddress truth z).outputs.length = 3 := rfl
  rw [ho] at h
  nlinarith

example : ∀ a b c d : Bool,
    (runCompiled (compilePriorityAddress 4 (fun i => i.val)) [a,b,c,d,true]).value =
      if !a then [false,false,false] else if !b then [true,false,false]
      else if !c then [false,true,false] else if !d then [true,true,false]
      else [false,false,true] := by decide

/-! ### Complete pivot selection -/

/-- Zero-test each word, preserving one scalar output reference per row. -/
def compileZeros (f t : ℕ) : {n : ℕ} → (Fin n → List ℕ) → List Gate × (Fin n → ℕ)
  | 0, _ => ([], Fin.elim0)
  | n+1, words =>
    let tail := compileZeros f t (fun i : Fin n => words i.succ)
    let head := compileZero (f+tail.1.length) (t+tail.1.length) (shiftRefs (words 0) tail.1.length)
    (tail.1 ++ head.gates, Fin.cases 0 (fun i => tail.2 i + head.gates.length))

theorem compileZero_scalar (f t : ℕ) (inputs : List ℕ) (wires : List Bool)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    (eval (compileZero f t inputs).gates wires).getD 0 false =
      (PrimeModularGates.zeroBits (readOutputs wires inputs)).value := by
  have h := compileZero_value f t inputs wires hf ht
  rw [runCompiled_value] at h
  simpa only [compileZero, readOutputs, List.map_cons, List.map_nil, List.cons.injEq, and_true] using h

theorem compileZeros_length {n : ℕ} (f t width : ℕ) (words : Fin n → List ℕ)
    (hw : ∀ r, (words r).length = width) :
    (compileZeros f t words).1.length = (width+1)*n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [compileZeros, List.length_append, compileZero_length, shiftRefs_length, hw]
    rw [ih (fun i => words i.succ) (fun i => hw i.succ)]
    ring

theorem compileZeros_value {n : ℕ} (f t : ℕ) (words : Fin n → List ℕ) (wires : List Bool)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) (r : Fin n) :
    (eval (compileZeros f t words).1 wires).getD ((compileZeros f t words).2 r) false =
      (PrimeModularGates.zeroBits (readOutputs wires (words r))).value := by
  induction n with
  | zero => exact Fin.elim0 r
  | succ n ih =>
    cases r using Fin.cases with
    | zero =>
      simp only [compileZeros, eval_append, Fin.cases_zero]
      rw [compileZero_scalar _ _ _ _ (by rw [eval_getD_old]; exact hf)
        (by rw [eval_getD_old]; exact ht), read_shiftRefs]
    | succ r =>
      simp only [compileZeros, eval_append, Fin.cases_succ]
      rw [eval_getD_old]
      exact ih (fun i => words i.succ) r

theorem compileZeros_valid {n : ℕ} (f t size : ℕ) (words : Fin n → List ℕ)
    (hf : f < size) (ht : t < size) (hw : ∀ r, ∀ i ∈ words r, i < size) :
    WellFormed size (compileZeros f t words).1 ∧
      ∀ r, (compileZeros f t words).2 r < size+(compileZeros f t words).1.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileZeros f t (fun i : Fin n => words i.succ)
    have htail := ih (fun i => words i.succ) (fun i => hw i.succ)
    have hhead := compileZero_valid (f+tail.1.length) (t+tail.1.length) (size+tail.1.length)
      (shiftRefs (words 0) tail.1.length) (by omega) (by omega) (shiftRefs_valid _ size _ (hw 0))
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨htail.1, hhead.1⟩
    · intro r
      cases r using Fin.cases with
      | zero => simp [compileZeros, compileZero_length]
      | succ r =>
        have h := htail.2 r
        simp only [compileZeros, Fin.cases_succ, List.length_append]
        omega

/-- Read the addressed column, zero-test all four entries, and encode its first pivot. -/
def compilePivot (f t lo hi : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let rows := compileRows lo hi cells
  let zeros := compileZeros (f+rows.gates.length) (t+rows.gates.length) rows.outputs
  let priority := compilePriorityAddress (t+rows.gates.length+zeros.1.length) zeros.2
  ⟨rows.gates ++ zeros.1 ++ priority.gates, priority.outputs⟩

theorem compilePivot_length (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (compilePivot f t lo hi cells).gates.length = 40*width+16 := by
  have hr := compileRows_lengths lo hi width cells hc
  have hz := compileZeros_length (f+(compileRows lo hi cells).gates.length)
    (t+(compileRows lo hi cells).gates.length) width (compileRows lo hi cells).outputs hr.2
  simp only [compilePivot, List.length_append, compilePriorityAddress_length]
  rw [hz, hr.1]
  ring

theorem compilePivot_value (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (wires : List Bool) (hc : ∀ r c, (cells r c).length = width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    let out := eval (compilePivot f t lo hi cells).gates wires
    ((out.getD 1 false, out.getD 0 false), out.getD 2 false) =
      (PrimeModularGates.priorityAddress4 (fun r =>
        (PrimeModularGates.zeroBits (readOutputs wires (cells r
          (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))))).value)).value := by
  let rows := compileRows lo hi cells
  let zeros := compileZeros (f+rows.gates.length) (t+rows.gates.length) rows.outputs
  let w1 := eval rows.gates wires
  let w2 := eval zeros.1 w1
  have hf1 : w1.getD (f+rows.gates.length) false = false := by
    rw [eval_getD_old]; exact hf
  have ht1 : w1.getD (t+rows.gates.length) false = true := by
    rw [eval_getD_old]; exact ht
  have ht2 : w2.getD (t+rows.gates.length+zeros.1.length) false = true := by
    rw [eval_getD_old]; exact ht1
  have hz (r : Fin 4) : w2.getD (zeros.2 r) false =
      (PrimeModularGates.zeroBits (readOutputs wires (cells r
        (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))))).value := by
    rw [compileZeros_value _ _ _ _ hf1 ht1, compileRows_value lo hi width cells wires hc]
  have hp := compilePriorityAddress_value (t+rows.gates.length+zeros.1.length) zeros.2 w2 ht2
  simp only [hz] at hp
  simp only [compilePivot, eval_append]
  with_reducible exact hp

theorem compilePivot_valid (f t lo hi width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width)
    (hf : f < size) (ht : t < size) (hlo : lo < size) (hhi : hi < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) :
    WellFormed size (compilePivot f t lo hi cells).gates ∧
      ∀ i ∈ (compilePivot f t lo hi cells).outputs,
        i < size+(compilePivot f t lo hi cells).gates.length := by
  let rows := compileRows lo hi cells
  let zeros := compileZeros (f+rows.gates.length) (t+rows.gates.length) rows.outputs
  have hr := compileRows_valid lo hi width size cells hc hlo hhi href
  have hz := compileZeros_valid (f+rows.gates.length) (t+rows.gates.length)
    (size+rows.gates.length) rows.outputs (by omega) (by omega) hr.2
  have hp := compilePriorityAddress_valid (t+rows.gates.length+zeros.1.length)
    (size+rows.gates.length+zeros.1.length) zeros.2 (by omega) hz.2
  constructor
  · simp only [compilePivot, wellFormed_append, List.length_append]
    exact ⟨⟨hr.1, hz.1⟩, by simpa only [Nat.add_assoc] using hp.1⟩
  · intro i hi
    have h := hp.2 i hi
    simpa only [compilePivot, List.length_append, compilePriorityAddress_length, Nat.add_assoc] using h

theorem compilePivot_matches_pivotAddressWordStore4 {width : ℕ} (f t lo hi : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    let out := eval (compilePivot f t lo hi refs).gates wires
    ((out.getD 1 false, out.getD 0 false), out.getD 2 false) =
      (PrimeModularGates.pivotAddressWordStore4 (wires.getD lo false) (wires.getD hi false) cells).value := by
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  dsimp only
  rw [compilePivot_value f t lo hi width refs wires hlen hf ht]
  simp only [hc, PrimeModularGates.pivotAddressWordStore4,
    PrimeModularGates.readFourWords_value, PrimeModularGates.zeroWord]

theorem compilePivot_steps_le (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) :
    let g := 40*width+16
    (runCompiled (compilePivot f t lo hi cells) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+3*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compilePivot f t lo hi cells) wires
  rw [compilePivot_length f t lo hi width cells hc] at h
  exact h

theorem compilePivot_empty {width : ℕ} (f t lo hi : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    (eval (compilePivot f t lo hi refs).gates wires).getD 2 false = true ↔
      ∀ r, PrimeModularGates.wordNat (cells r
        (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))) = 0 := by
  have h := congrArg (fun p : (Bool × Bool) × Bool => p.2)
    (compilePivot_matches_pivotAddressWordStore4 f t lo hi refs wires cells hc hf ht)
  dsimp only at h
  rw [h, PrimeModularGates.pivotAddressWordStore4_empty]

theorem compilePivot_first {width : ℕ} (f t lo hi : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (he : (eval (compilePivot f t lo hi refs).gates wires).getD 2 false = false) :
    let out := eval (compilePivot f t lo hi refs).gates wires
    let r := PrimeModularGates.wordIndex2 (out.getD 1 false) (out.getD 0 false)
    let c := PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false)
    PrimeModularGates.wordNat (cells r c) ≠ 0 ∧
      ∀ j : Fin 4, j < r → PrimeModularGates.wordNat (cells j c) = 0 := by
  have hv := compilePivot_matches_pivotAddressWordStore4 f t lo hi refs wires cells hc hf ht
  have hlo := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hv
  have hhi := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hv
  have hempty := congrArg (fun p : (Bool × Bool) × Bool => p.2) hv
  dsimp only at hlo hhi hempty ⊢
  rw [hlo, hhi]
  exact PrimeModularGates.pivotAddressWordStore4_first _ _ cells (hempty.symm.trans he)

/-! ### Pivot-value retrieval with preserved selection outputs -/

def pivotReadStage (f t lo hi : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let p := compilePivot f t lo hi cells
  compileReadStore 1 0 (lo+p.gates.length) (hi+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length)

/-- Outputs are the pivot word followed by low/high row address bits and the empty flag.
The read is unconditional, including when the column is empty. -/
def compileReadPivot (f t lo hi : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let p := compilePivot f t lo hi cells
  let r := pivotReadStage f t lo hi cells
  ⟨p.gates ++ r.gates, r.outputs ++ shiftRefs [1,0,2] r.gates.length⟩

theorem pivotReadStage_lengths (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (pivotReadStage f t lo hi cells).gates.length = 45*width ∧
      (pivotReadStage f t lo hi cells).outputs.length = width := by
  apply compileReadStore_lengths
  intro r c
  simp only [shiftRefs_length, hc]

theorem compileReadPivot_lengths (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (compileReadPivot f t lo hi cells).gates.length = 85*width+16 ∧
      (compileReadPivot f t lo hi cells).outputs.length = width+3 := by
  have hr := pivotReadStage_lengths f t lo hi width cells hc
  simp only [compileReadPivot, List.length_append, shiftRefs_length,
    List.length_cons, List.length_nil, hr.1, hr.2, compilePivot_length f t lo hi width cells hc]
  constructor
  · omega
  · trivial

theorem pivotReadStage_value (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) :
    let pw := eval (compilePivot f t lo hi cells).gates wires
    readOutputs (eval (pivotReadStage f t lo hi cells).gates pw)
      (pivotReadStage f t lo hi cells).outputs =
      readOutputs wires (cells (PrimeModularGates.wordIndex2 (pw.getD 1 false) (pw.getD 0 false))
        (PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false))) := by
  dsimp only
  rw [pivotReadStage, compileReadStore_value _ _ _ _ width _ _ (by intro r c; simp [hc]),
    eval_getD_old, eval_getD_old, read_shiftRefs]

theorem compileReadPivot_value {width : ℕ} (f t lo hi : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    (runCompiled (compileReadPivot f t lo hi refs) wires).value =
      let a := (PrimeModularGates.pivotAddressWordStore4 (wires.getD lo false) (wires.getD hi false) cells).value
      (PrimeModularGates.readPivotWordStore4 (wires.getD lo false) (wires.getD hi false) cells).value.1.val ++
        [a.1.1, a.1.2, a.2] := by
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hp := compilePivot_matches_pivotAddressWordStore4 f t lo hi refs wires cells hc hf ht
  have hlo := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hp
  have hhi := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hp
  have he := congrArg (fun p : (Bool × Bool) × Bool => p.2) hp
  dsimp only at hlo hhi he ⊢
  rw [runCompiled_value]
  simp only [compileReadPivot, eval_append, readOutputs, List.map_append]
  change readOutputs _ (pivotReadStage f t lo hi refs).outputs ++ readOutputs _ (shiftRefs [1,0,2] _) = _
  rw [pivotReadStage_value f t lo hi width refs wires hlen, read_shiftRefs]
  simp only [readOutputs, List.map_cons, List.map_nil, hlo, hhi, he,
    PrimeModularGates.readPivotWordStore4, PrimeModularGates.readWordStore4_value]
  rw [← hc]
  rfl

theorem compileReadPivot_valid (f t lo hi width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width)
    (hf : f < size) (ht : t < size) (hlo : lo < size) (hhi : hi < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) :
    WellFormed size (compileReadPivot f t lo hi cells).gates ∧
      ∀ i ∈ (compileReadPivot f t lo hi cells).outputs,
        i < size+(compileReadPivot f t lo hi cells).gates.length := by
  let p := compilePivot f t lo hi cells
  let r := pivotReadStage f t lo hi cells
  have hp := compilePivot_valid f t lo hi width size cells hc hf ht hlo hhi href
  have hl : p.gates.length = 40*width+16 := compilePivot_length f t lo hi width cells hc
  have hr := compileReadStore_valid 1 0 (lo+p.gates.length) (hi+p.gates.length) width (size+p.gates.length)
    (fun a b => shiftRefs (cells a b) p.gates.length) (by intro a b; simp [hc])
    (by omega) (by omega) (by omega) (by omega) (fun a b => shiftRefs_valid _ size _ (href a b))
  have hs := shiftRefs_valid [1,0,2] (size+p.gates.length) r.gates.length (by simp; omega)
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hp.1, hr.1⟩
  · intro i hi
    simp only [compileReadPivot, List.mem_append] at hi
    rcases hi with hi | hi
    · have h := hr.2 i hi
      simpa only [compileReadPivot, pivotReadStage, p, r, List.length_append, Nat.add_assoc] using h
    · have h := hs i hi
      simpa only [compileReadPivot, pivotReadStage, p, r, List.length_append, Nat.add_assoc] using h

theorem compileReadPivot_steps_le (f t lo hi width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (wires : List Bool) (hc : ∀ r c, (cells r c).length = width) :
    let g := 85*width+16
    (runCompiled (compileReadPivot f t lo hi cells) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(width+3)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileReadPivot f t lo hi cells) wires
  rw [(compileReadPivot_lengths f t lo hi width cells hc).1,
    (compileReadPivot_lengths f t lo hi width cells hc).2] at h
  exact h

/-! ### Guarded elimination scalar arithmetic -/

def scalarProduct (f t N : ℕ) (pivot entry ones mi : List ℕ) : CompiledWord :=
  let inv := compileInverse f t N pivot ones mi
  compileMul (f+inv.gates.length) (t+inv.gates.length)
    (shiftRefs entry inv.gates.length) (shiftRefs mi inv.gates.length) inv.outputs

def scalarGuard (f t N empty : ℕ) (pivot entry ones mi : List ℕ) : CompiledWord :=
  let inv := compileInverse f t N pivot ones mi
  let product := scalarProduct f t N pivot entry ones mi
  compileWordMux (empty+inv.gates.length+product.gates.length)
    (product.outputs.map (fun i => (f+inv.gates.length+product.gates.length, i)))

/-- Compute entry times the pivot inverse, then force zero on an empty column.
Inversion and multiplication execute even when empty is true. -/
def compileScalarCore (f t N empty : ℕ) (pivot entry ones mi : List ℕ) : CompiledWord :=
  let inv := compileInverse f t N pivot ones mi
  let product := scalarProduct f t N pivot entry ones mi
  let guard := scalarGuard f t N empty pivot entry ones mi
  ⟨inv.gates ++ product.gates ++ guard.gates,
    guard.outputs ++ [empty+inv.gates.length+product.gates.length+guard.gates.length]⟩

theorem scalarProduct_lengths (f t N : ℕ) (pivot entry ones mi : List ℕ)
    (he : entry.length = pivot.length) (ho : ones.length = pivot.length) (hm : mi.length = pivot.length) :
    (scalarProduct f t N pivot entry ones mi).gates.length = 29*pivot.length*pivot.length ∧
      (scalarProduct f t N pivot entry ones mi).outputs.length = pivot.length := by
  have h := compileMul_lengths (f+(compileInverse f t N pivot ones mi).gates.length)
    (t+(compileInverse f t N pivot ones mi).gates.length)
    (shiftRefs entry (compileInverse f t N pivot ones mi).gates.length)
    (shiftRefs mi (compileInverse f t N pivot ones mi).gates.length)
    (compileInverse f t N pivot ones mi).outputs (by simp [he, hm])
  simpa only [scalarProduct, shiftRefs_length, he, (compileInverse_lengths f t N pivot ones mi ho hm).2] using h

theorem scalarGuard_lengths (f t N empty : ℕ) (pivot entry ones mi : List ℕ)
    (he : entry.length = pivot.length) (ho : ones.length = pivot.length) (hm : mi.length = pivot.length) :
    (scalarGuard f t N empty pivot entry ones mi).gates.length = 3*pivot.length ∧
      (scalarGuard f t N empty pivot entry ones mi).outputs.length = pivot.length := by
  simp only [scalarGuard, compileWordMux_length, compileWordMux_outputs_length, List.length_map,
    (scalarProduct_lengths f t N pivot entry ones mi he ho hm).2, and_self]

theorem compileScalarCore_lengths (f t N empty : ℕ) (pivot entry ones mi : List ℕ)
    (he : entry.length = pivot.length) (ho : ones.length = pivot.length) (hm : mi.length = pivot.length) :
    (compileScalarCore f t N empty pivot entry ones mi).gates.length =
      (58*pivot.length*pivot.length+3*pivot.length)*Nat.size (N-2)+29*pivot.length*pivot.length+3*pivot.length ∧
    (compileScalarCore f t N empty pivot entry ones mi).outputs.length = pivot.length+1 := by
  simp only [compileScalarCore, List.length_append,
    (compileInverse_lengths f t N pivot ones mi ho hm).1,
    (scalarProduct_lengths f t N pivot entry ones mi he ho hm).1,
    (scalarGuard_lengths f t N empty pivot entry ones mi he ho hm).1,
    (scalarGuard_lengths f t N empty pivot entry ones mi he ho hm).2,
    List.length_cons, List.length_nil, and_self]

theorem compileInverse_word {width : ℕ} (f t N : ℕ) (pivot ones mi : List ℕ)
    (wires : List Bool) (p : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hp : readOutputs wires pivot = p.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    readOutputs (eval (compileInverse f t N pivot ones mi).gates wires)
      (compileInverse f t N pivot ones mi).outputs = (PrimeModularGates.fermatInverseWord N p).value.val :=
  compilePow_value f t N pivot ones mi _ wires p hf ht hp ho hm

theorem scalarProduct_value {width : ℕ} (f t N : ℕ) (pivot entry ones mi : List ℕ)
    (wires : List Bool) (p x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hp : readOutputs wires pivot = p.val) (hx : readOutputs wires entry = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    readOutputs (eval (scalarProduct f t N pivot entry ones mi).gates
      (eval (compileInverse f t N pivot ones mi).gates wires))
      (scalarProduct f t N pivot entry ones mi).outputs =
      (PrimeModularGates.modMulWords N x (PrimeModularGates.fermatInverseWord N p).value).value.val := by
  rw [scalarProduct, compileMul_value _ _ N _ _ _ _ x
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hx) (by rw [read_shiftRefs]; exact hm),
    compileInverse_word f t N pivot ones mi wires p hf ht hp ho hm]
  rfl

theorem scalarGuard_value {width : ℕ} (f t N empty : ℕ) (pivot entry ones mi : List ℕ)
    (wires : List Bool) (p x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hp : readOutputs wires pivot = p.val) (hx : readOutputs wires entry = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    readOutputs (eval (scalarGuard f t N empty pivot entry ones mi).gates
      (eval (scalarProduct f t N pivot entry ones mi).gates
        (eval (compileInverse f t N pivot ones mi).gates wires)))
      (scalarGuard f t N empty pivot entry ones mi).outputs =
      (PrimeModularGates.muxWord (wires.getD empty false) (PrimeModularGates.ofNatWord width 0)
        (PrimeModularGates.modMulWords N x (PrimeModularGates.fermatInverseWord N p).value).value).value.val := by
  have hv := scalarProduct_value f t N pivot entry ones mi wires p x hf ht hp hx ho hm
  have hl : (scalarProduct f t N pivot entry ones mi).outputs.length = width := by
    simpa only [readOutputs, List.length_map, (PrimeModularGates.modMulWords N x (PrimeModularGates.fermatInverseWord N p).value).value.property] using congrArg List.length hv
  rw [scalarGuard, compileWordMux_value]
  simp only [List.map_map, Function.comp_def, eval_getD_old, hf]
  rw [PrimeModularGates.muxWord_value]
  cases he : wires.getD empty false
  · simpa only [he, Bool.false_eq_true, ↓reduceIte, readOutputs] using hv
  · simp only [↓reduceIte, List.map_const', hl, PrimeModularGates.ofNatWord, encode_zero_replicate]

theorem compileScalarCore_value {width : ℕ} (f t N empty : ℕ) (pivot entry ones mi : List ℕ)
    (wires : List Bool) (p x : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hp : readOutputs wires pivot = p.val) (hx : readOutputs wires entry = x.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileScalarCore f t N empty pivot entry ones mi) wires).value =
      (PrimeModularGates.muxWord (wires.getD empty false) (PrimeModularGates.ofNatWord width 0)
        (PrimeModularGates.modMulWords N x (PrimeModularGates.fermatInverseWord N p).value).value).value.val ++
      [wires.getD empty false] := by
  rw [runCompiled_value]
  simp only [compileScalarCore, eval_append, readOutputs, List.map_append, List.map_cons, List.map_nil, eval_getD_old]
  change readOutputs _ (scalarGuard f t N empty pivot entry ones mi).outputs ++ _ = _
  rw [scalarGuard_value f t N empty pivot entry ones mi wires p x hf ht hp hx ho hm]

theorem compileScalarCore_valid (f t N empty size : ℕ) (pivot entry ones mi : List ℕ)
    (he : entry.length = pivot.length) (ho : ones.length = pivot.length) (hm : mi.length = pivot.length)
    (hf : f < size) (ht : t < size) (hempty : empty < size)
    (hp : ∀ i ∈ pivot, i < size) (hx : ∀ i ∈ entry, i < size)
    (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileScalarCore f t N empty pivot entry ones mi).gates ∧
      ∀ i ∈ (compileScalarCore f t N empty pivot entry ones mi).outputs,
        i < size+(compileScalarCore f t N empty pivot entry ones mi).gates.length := by
  let inv := compileInverse f t N pivot ones mi
  let product := scalarProduct f t N pivot entry ones mi
  let guard := scalarGuard f t N empty pivot entry ones mi
  have hi := compileInverse_valid f t N size pivot ones mi ho hm hf ht hp hone hmod
  have hm' := compileMul_valid (f+inv.gates.length) (t+inv.gates.length) (size+inv.gates.length)
    (shiftRefs entry inv.gates.length) (shiftRefs mi inv.gates.length) inv.outputs
    (by simp [he, hm]) (by omega) (by omega)
    (shiftRefs_valid _ size _ hx) (shiftRefs_valid _ size _ hmod) hi.2
  have hg := compileWordMux_wellFormed (empty+inv.gates.length+product.gates.length)
    (size+inv.gates.length+product.gates.length)
    (product.outputs.map (fun i => (f+inv.gates.length+product.gates.length,i))) (by omega) (by
      intro pair hpair
      obtain ⟨i, hi', rfl⟩ := List.mem_map.mp hpair
      have h := hm'.2 i hi'
      constructor
      · omega
      · exact h)
  constructor
  · simp only [compileScalarCore, wellFormed_append, List.length_append]
    exact ⟨⟨hi.1, hm'.1⟩, by simpa only [scalarGuard, inv, product, Nat.add_assoc] using hg⟩
  · intro i hi'
    simp only [compileScalarCore, List.mem_append, List.mem_cons, List.not_mem_nil, or_false] at hi'
    rcases hi' with hi' | rfl
    · have h := compileWordMux_outputs_in_range (empty+inv.gates.length+product.gates.length)
        (size+inv.gates.length+product.gates.length)
        (product.outputs.map (fun i => (f+inv.gates.length+product.gates.length,i))) i hi'
      simpa only [compileScalarCore, scalarGuard, List.length_append, Nat.add_assoc] using h
    · simp only [compileScalarCore, List.length_append]
      omega

theorem compileScalarCore_steps_le (f t N empty : ℕ) (pivot entry ones mi : List ℕ) (wires : List Bool)
    (he : entry.length = pivot.length) (ho : ones.length = pivot.length) (hm : mi.length = pivot.length) :
    let w := pivot.length
    let g := (58*w*w+3*w)*Nat.size (N-2)+29*w*w+3*w
    (runCompiled (compileScalarCore f t N empty pivot entry ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(w+1)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileScalarCore f t N empty pivot entry ones mi) wires
  rw [(compileScalarCore_lengths f t N empty pivot entry ones mi he ho hm).1,
    (compileScalarCore_lengths f t N empty pivot entry ones mi he ho hm).2] at h
  exact h

/-- The destination entry is read after the pivot read, from preserved original inputs. -/
def scalarEntry (f t rl rh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let p := compileReadPivot f t cl ch cells
  compileReadStore (rl+p.gates.length) (rh+p.gates.length) (cl+p.gates.length) (ch+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length)

def scalarArithmetic (f t N rl rh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) : CompiledWord :=
  let p := compileReadPivot f t cl ch cells
  let e := scalarEntry f t rl rh cl ch cells
  let offset := p.gates.length+e.gates.length
  compileScalarCore (f+offset) (t+offset) N
    (2+(pivotReadStage f t cl ch cells).gates.length+e.gates.length)
    (shiftRefs (pivotReadStage f t cl ch cells).outputs e.gates.length) e.outputs
    (shiftRefs ones offset) (shiftRefs mi offset)

def compileEliminationScalar (f t N rl rh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) : CompiledWord :=
  let p := compileReadPivot f t cl ch cells
  let e := scalarEntry f t rl rh cl ch cells
  let a := scalarArithmetic f t N rl rh cl ch cells ones mi
  ⟨p.gates ++ e.gates ++ a.gates, a.outputs⟩

theorem scalarEntry_lengths (f t rl rh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (scalarEntry f t rl rh cl ch cells).gates.length = 45*width ∧
      (scalarEntry f t rl rh cl ch cells).outputs.length = width := by
  apply compileReadStore_lengths
  intro r c
  simp only [shiftRefs_length, hc]

theorem compileEliminationScalar_lengths (f t N rl rh cl ch width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileEliminationScalar f t N rl rh cl ch cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+29*width*width+133*width+16 ∧
    (compileEliminationScalar f t N rl rh cl ch cells ones mi).outputs.length = width+1 := by
  let p := compileReadPivot f t cl ch cells
  let e := scalarEntry f t rl rh cl ch cells
  have hp := compileReadPivot_lengths f t cl ch width cells hc
  have he := scalarEntry_lengths f t rl rh cl ch width cells hc
  have hr := pivotReadStage_lengths f t cl ch width cells hc
  have ha := compileScalarCore_lengths (f+(p.gates.length+e.gates.length)) (t+(p.gates.length+e.gates.length)) N
    (2+(pivotReadStage f t cl ch cells).gates.length+e.gates.length)
    (shiftRefs (pivotReadStage f t cl ch cells).outputs e.gates.length) e.outputs
    (shiftRefs ones (p.gates.length+e.gates.length)) (shiftRefs mi (p.gates.length+e.gates.length))
    (by simpa only [shiftRefs_length, hr.2] using he.2)
    (by simp only [shiftRefs_length, hr.2, ho]) (by simp only [shiftRefs_length, hr.2, hm])
  simp only [shiftRefs_length, hr.2] at ha
  simp only [compileEliminationScalar, scalarArithmetic, List.length_append]
  rw [ha.1, ha.2, hp.1, he.1]
  constructor
  · ring
  · trivial

theorem readPivot_payload {width : ℕ} (f t cl ch : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    readOutputs (eval (compileReadPivot f t cl ch refs).gates wires)
      (pivotReadStage f t cl ch refs).outputs =
      (PrimeModularGates.readPivotWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value.1.val ∧
    (eval (compileReadPivot f t cl ch refs).gates wires).getD
      (2+(pivotReadStage f t cl ch refs).gates.length) false =
      (PrimeModularGates.readPivotWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value.2 := by
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hp := compilePivot_matches_pivotAddressWordStore4 f t cl ch refs wires cells hc hf ht
  have hlo := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hp
  have hhi := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hp
  have he := congrArg (fun p : (Bool × Bool) × Bool => p.2) hp
  dsimp only at hlo hhi he
  simp only [compileReadPivot, eval_append]
  constructor
  · rw [pivotReadStage_value f t cl ch width refs wires hlen, hlo, hhi, hc]
    simp only [PrimeModularGates.readPivotWordStore4, PrimeModularGates.readWordStore4_value]
  · rw [eval_getD_old, he]
    rfl

theorem compileEliminationScalar_value {width : ℕ} (f t N rl rh cl ch : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileEliminationScalar f t N rl rh cl ch refs ones mi) wires).value =
      let result := (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD rl false)
        (wires.getD rh false) (wires.getD cl false) (wires.getD ch false) cells).value
      result.1.val ++ [result.2] := by
  let p := compileReadPivot f t cl ch refs
  let e := scalarEntry f t rl rh cl ch refs
  let w1 := eval p.gates wires
  let w2 := eval e.gates w1
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hp := readPivot_payload f t cl ch refs wires cells hc hf ht
  have hx : readOutputs w2 e.outputs = (PrimeModularGates.readWordStore4 (wires.getD rl false)
      (wires.getD rh false) (wires.getD cl false) (wires.getD ch false) cells).value.val := by
    dsimp only [w2, w1, e, scalarEntry]
    rw [compileReadStore_value _ _ _ _ width _ _ (by intro r c; simp [hlen]),
      eval_getD_old, eval_getD_old, eval_getD_old, eval_getD_old, read_shiftRefs, hc,
      PrimeModularGates.readWordStore4_value]
  have hs (i : ℕ) : w2.getD (i+(p.gates.length+e.gates.length)) false = wires.getD i false := by
    simp only [w2, w1, ← Nat.add_assoc, eval_getD_old]
  have h := compileScalarCore_value (f+(p.gates.length+e.gates.length))
    (t+(p.gates.length+e.gates.length)) N (2+(pivotReadStage f t cl ch refs).gates.length+e.gates.length)
    (shiftRefs (pivotReadStage f t cl ch refs).outputs e.gates.length) e.outputs
    (shiftRefs ones (p.gates.length+e.gates.length)) (shiftRefs mi (p.gates.length+e.gates.length)) w2
    (PrimeModularGates.readPivotWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value.1
    (PrimeModularGates.readWordStore4 (wires.getD rl false) (wires.getD rh false)
      (wires.getD cl false) (wires.getD ch false) cells).value
    (by rw [hs]; exact hf) (by rw [hs]; exact ht)
    (by rw [read_shiftRefs]; exact hp.1) hx
    (by rw [read_shiftRefs_two]; exact ho) (by rw [read_shiftRefs_two]; exact hm)
  have he : w2.getD (2+(pivotReadStage f t cl ch refs).gates.length+e.gates.length) false =
      (PrimeModularGates.readPivotWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value.2 := by
    rw [eval_getD_old]; exact hp.2
  rw [he] at h
  rw [runCompiled_value] at h ⊢
  simp only [compileEliminationScalar, scalarArithmetic, eval_append, PrimeModularGates.eliminationScalarWordStore4]
  with_reducible exact h

theorem compileEliminationScalar_valid (f t N rl rh cl ch width size : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (hrl : rl < size) (hrh : rh < size)
    (hcl : cl < size) (hch : ch < size) (href : ∀ r c, ∀ i ∈ cells r c, i < size)
    (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileEliminationScalar f t N rl rh cl ch cells ones mi).gates ∧
      ∀ i ∈ (compileEliminationScalar f t N rl rh cl ch cells ones mi).outputs,
        i < size+(compileEliminationScalar f t N rl rh cl ch cells ones mi).gates.length := by
  let p := compileReadPivot f t cl ch cells
  let e := scalarEntry f t rl rh cl ch cells
  have hp := compileReadPivot_valid f t cl ch width size cells hc hf ht hcl hch href
  have he := compileReadStore_valid (rl+p.gates.length) (rh+p.gates.length)
    (cl+p.gates.length) (ch+p.gates.length) width (size+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length) (by intro r c; simp [hc])
    (by omega) (by omega) (by omega) (by omega) (fun r c => shiftRefs_valid _ size _ (href r c))
  have hword : ∀ i ∈ (pivotReadStage f t cl ch cells).outputs, i < size+p.gates.length := by
    intro i hi
    apply hp.2 i
    exact List.mem_append_left _ hi
  have hflag : 2+(pivotReadStage f t cl ch cells).gates.length < size+p.gates.length := by
    apply hp.2
    simp only [compileReadPivot, List.mem_append, shiftRefs, List.map_cons, List.map_nil,
      List.mem_cons, List.not_mem_nil]
    tauto
  have hr := (pivotReadStage_lengths f t cl ch width cells hc).2
  have hel := (scalarEntry_lengths f t rl rh cl ch width cells hc).2
  have ha := compileScalarCore_valid (f+(p.gates.length+e.gates.length))
    (t+(p.gates.length+e.gates.length)) N (2+(pivotReadStage f t cl ch cells).gates.length+e.gates.length)
    (size+(p.gates.length+e.gates.length))
    (shiftRefs (pivotReadStage f t cl ch cells).outputs e.gates.length) e.outputs
    (shiftRefs ones (p.gates.length+e.gates.length)) (shiftRefs mi (p.gates.length+e.gates.length))
    (by simpa only [shiftRefs_length, hr] using hel)
    (by simp only [shiftRefs_length, hr, ho]) (by simp only [shiftRefs_length, hr, hm])
    (by omega) (by omega) (by omega)
    (by simpa only [Nat.add_assoc] using shiftRefs_valid _ (size+p.gates.length) e.gates.length hword)
    (by simpa only [e, scalarEntry, Nat.add_assoc] using he.2)
    (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
  constructor
  · simp only [compileEliminationScalar, wellFormed_append, List.length_append]
    exact ⟨⟨hp.1, he.1⟩, ha.1⟩
  · intro i hi
    have h := ha.2 i hi
    simpa only [compileEliminationScalar, scalarArithmetic, List.length_append, Nat.add_assoc] using h

theorem compileEliminationScalar_steps_le (f t N rl rh cl ch width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    let g := (58*width*width+3*width)*Nat.size (N-2)+29*width*width+133*width+16
    (runCompiled (compileEliminationScalar f t N rl rh cl ch cells ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(width+1)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileEliminationScalar f t N rl rh cl ch cells ones mi) wires
  rw [(compileEliminationScalar_lengths f t N rl rh cl ch width cells ones mi hc ho hm).1,
    (compileEliminationScalar_lengths f t N rl rh cl ch width cells ones mi hc ho hm).2] at h
  exact h

theorem compileEliminationScalar_field {width N : ℕ} [NeZero N] [Fact N.Prime]
    (f t rl rh cl ch : ℕ) (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N)
    (hNonempty : (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD rl false)
      (wires.getD rh false) (wires.getD cl false) (wires.getD ch false) cells).value.2 = false) :
    (PrimeModularGates.decode ((runCompiled (compileEliminationScalar f t N rl rh cl ch refs ones mi) wires).value.take width) : ZMod N) =
      PrimeModularGates.wordValueMod N (cells
        (PrimeModularGates.wordIndex2 (wires.getD rl false) (wires.getD rh false))
        (PrimeModularGates.wordIndex2 (wires.getD cl false) (wires.getD ch false))) /
      PrimeModularGates.wordValueMod N (PrimeModularGates.readPivotWordStore4
        (wires.getD cl false) (wires.getD ch false) cells).value.1 := by
  let result := (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD rl false)
    (wires.getD rh false) (wires.getD cl false) (wires.getD ch false) cells).value
  have htake : (result.1.val ++ [result.2]).take width = result.1.val := by
    simpa only [result.1.property] using List.take_left (l₁ := result.1.val) (l₂ := [result.2])
  rw [compileEliminationScalar_value f t N rl rh cl ch refs ones mi wires cells hc hf ht ho hm, htake]
  exact PrimeModularGates.eliminationScalarWordStore4_value _ _ _ _ cells hCapacity hReduced hNonempty

/-! ### Scaled row differences -/

def scaledDifferenceSub (f t : ℕ) (k x y mi : List ℕ) : CompiledWord :=
  let p := compileMul f t k mi y
  compileModSub (f+p.gates.length) (t+p.gates.length)
    (shiftRefs x p.gates.length) p.outputs (shiftRefs mi p.gates.length)

/-- Compute one coordinate x-k*y from original input wires. -/
def compileScaledDifference (f t : ℕ) (k x y mi : List ℕ) : CompiledWord :=
  let p := compileMul f t k mi y
  let d := scaledDifferenceSub f t k x y mi
  ⟨p.gates ++ d.gates, d.outputs⟩

theorem compileScaledDifference_lengths (f t : ℕ) (k x y mi : List ℕ)
    (hx : x.length = k.length) (hy : y.length = k.length) (hm : mi.length = k.length) :
    (compileScaledDifference f t k x y mi).gates.length = 29*k.length*k.length+24*k.length+1 ∧
      (compileScaledDifference f t k x y mi).outputs.length = k.length := by
  have hp := compileMul_lengths f t k mi y hm
  have hdl := compileModSub_length (f+(compileMul f t k mi y).gates.length)
    (t+(compileMul f t k mi y).gates.length)
    (shiftRefs x (compileMul f t k mi y).gates.length) (compileMul f t k mi y).outputs
    (shiftRefs mi (compileMul f t k mi y).gates.length)
    (by simp only [shiftRefs_length, hp.2, hx]) (by simp only [shiftRefs_length, hm, hx])
  have hdo := compileModSub_outputs_length (f+(compileMul f t k mi y).gates.length)
    (t+(compileMul f t k mi y).gates.length)
    (shiftRefs x (compileMul f t k mi y).gates.length) (compileMul f t k mi y).outputs
    (shiftRefs mi (compileMul f t k mi y).gates.length)
    (by simp only [shiftRefs_length, hp.2, hx]) (by simp only [shiftRefs_length, hm, hx])
  simp only [compileScaledDifference, scaledDifferenceSub, List.length_append]
  rw [hdl, hdo, hp.1]
  simp only [shiftRefs_length, hx, hy]
  constructor
  · omega
  · trivial

theorem compileScaledDifference_value {width : ℕ} (f t N : ℕ) (kr xr yr mi : List ℕ)
    (wires : List Bool) (k x y : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hk : readOutputs wires kr = k.val) (hx : readOutputs wires xr = x.val)
    (hy : readOutputs wires yr = y.val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    readOutputs (eval (compileScaledDifference f t kr xr yr mi).gates wires)
      (compileScaledDifference f t kr xr yr mi).outputs =
      (PrimeModularGates.modSubWord N x (PrimeModularGates.modMulWords N k y).value).value.val := by
  have hp := compileMul_value f t N kr mi yr wires k hf ht hk hm
  rw [hy] at hp
  have hd := compileModSub_matches_modSubWord (f+(compileMul f t kr mi yr).gates.length)
    (t+(compileMul f t kr mi yr).gates.length) N
    (shiftRefs xr (compileMul f t kr mi yr).gates.length) (compileMul f t kr mi yr).outputs
    (shiftRefs mi (compileMul f t kr mi yr).gates.length) (eval (compileMul f t kr mi yr).gates wires)
    x (PrimeModularGates.modMulWords N k y).value
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact hx) hp (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at hd
  simpa only [compileScaledDifference, scaledDifferenceSub, eval_append] using hd

theorem compileScaledDifference_valid (f t size : ℕ) (k x y mi : List ℕ)
    (hxl : x.length = k.length) (_hyl : y.length = k.length) (hml : mi.length = k.length)
    (hf : f < size) (ht : t < size)
    (hk : ∀ i ∈ k, i < size) (hx : ∀ i ∈ x, i < size) (hy : ∀ i ∈ y, i < size)
    (hm : ∀ i ∈ mi, i < size) :
    WellFormed size (compileScaledDifference f t k x y mi).gates ∧
      ∀ i ∈ (compileScaledDifference f t k x y mi).outputs,
        i < size+(compileScaledDifference f t k x y mi).gates.length := by
  let p := compileMul f t k mi y
  have hp := compileMul_valid f t size k mi y hml hf ht hk hm hy
  have hpl := (compileMul_lengths f t k mi y hml).2
  have hd := compileModSub_valid (f+p.gates.length) (t+p.gates.length) (size+p.gates.length)
    (shiftRefs x p.gates.length) p.outputs (shiftRefs mi p.gates.length)
    (by simpa only [shiftRefs_length, hxl] using hpl) (by simp [hml, hxl]) (by omega) (by omega)
    (shiftRefs_valid _ size _ hx) hp.2 (shiftRefs_valid _ size _ hm)
  constructor
  · exact (wellFormed_append _ _ _).mpr ⟨hp.1, hd.1⟩
  · intro i hi
    have h := hd.2 i hi
    simpa only [compileScaledDifference, scaledDifferenceSub, p, List.length_append, Nat.add_assoc] using h

/-- Emit coordinate differences tail first and preserve all resulting words. -/
def compileScaledRows (f t : ℕ) (k mi : List ℕ) :
    {n : ℕ} → (Fin n → List ℕ) → (Fin n → List ℕ) → CompiledRows n
  | 0, _, _ => ⟨[], Fin.elim0⟩
  | n+1, x, y =>
    let tail := compileScaledRows f t k mi (fun i : Fin n => x i.succ) (fun i : Fin n => y i.succ)
    let head := compileScaledDifference (f+tail.gates.length) (t+tail.gates.length)
      (shiftRefs k tail.gates.length) (shiftRefs (x 0) tail.gates.length)
      (shiftRefs (y 0) tail.gates.length) (shiftRefs mi tail.gates.length)
    ⟨tail.gates ++ head.gates, Fin.cases head.outputs (fun i => shiftRefs (tail.outputs i) head.gates.length)⟩

theorem compileScaledRows_lengths {n : ℕ} (f t : ℕ) (k mi : List ℕ) (x y : Fin n → List ℕ)
    (hx : ∀ r, (x r).length = k.length) (hy : ∀ r, (y r).length = k.length) (hm : mi.length = k.length) :
    (compileScaledRows f t k mi x y).gates.length = (29*k.length*k.length+24*k.length+1)*n ∧
      ∀ r, ((compileScaledRows f t k mi x y).outputs r).length = k.length := by
  induction n with
  | zero => simp [compileScaledRows]
  | succ n ih =>
    let tail := compileScaledRows f t k mi (fun i : Fin n => x i.succ) (fun i : Fin n => y i.succ)
    have htail := ih (fun i => x i.succ) (fun i => y i.succ) (fun i => hx i.succ) (fun i => hy i.succ)
    have hhead := compileScaledDifference_lengths (f+tail.gates.length) (t+tail.gates.length)
      (shiftRefs k tail.gates.length) (shiftRefs (x 0) tail.gates.length)
      (shiftRefs (y 0) tail.gates.length) (shiftRefs mi tail.gates.length)
      (by simp [hx]) (by simp [hy]) (by simp [hm])
    simp only [shiftRefs_length] at hhead
    constructor
    · simp only [compileScaledRows, List.length_append]
      rw [hhead.1, htail.1]
      ring
    · intro r
      cases r using Fin.cases with
      | zero => exact hhead.2
      | succ r => simpa only [compileScaledRows, Fin.cases_succ, shiftRefs_length] using htail.2 r

theorem compileScaledRows_value {n width : ℕ} (f t N : ℕ) (kr mi : List ℕ) (xr yr : Fin n → List ℕ)
    (wires : List Bool) (k : PrimeModularGates.Word width) (x y : Fin n → PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hk : readOutputs wires kr = k.val) (hx : ∀ r, readOutputs wires (xr r) = (x r).val)
    (hy : ∀ r, readOutputs wires (yr r) = (y r).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r : Fin n) :
    readOutputs (eval (compileScaledRows f t kr mi xr yr).gates wires)
      ((compileScaledRows f t kr mi xr yr).outputs r) =
      (PrimeModularGates.modSubWord N (x r) (PrimeModularGates.modMulWords N k (y r)).value).value.val := by
  induction n with
  | zero => exact Fin.elim0 r
  | succ n ih =>
    cases r using Fin.cases with
    | zero =>
      simp only [compileScaledRows, eval_append, Fin.cases_zero]
      rw [compileScaledDifference_value _ _ N _ _ _ _ _ k (x 0) (y 0)
        (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
        (by rw [read_shiftRefs]; exact hk) (by rw [read_shiftRefs]; exact hx 0)
        (by rw [read_shiftRefs]; exact hy 0) (by rw [read_shiftRefs]; exact hm)]
    | succ r =>
      simp only [compileScaledRows, eval_append, Fin.cases_succ]
      rw [read_shiftRefs]
      exact ih (fun i => xr i.succ) (fun i => yr i.succ) (fun i => x i.succ) (fun i => y i.succ)
        (fun i => hx i.succ) (fun i => hy i.succ) r

theorem compileScaledRows_valid {n : ℕ} (f t size : ℕ) (k mi : List ℕ) (x y : Fin n → List ℕ)
    (hxl : ∀ r, (x r).length = k.length) (hyl : ∀ r, (y r).length = k.length) (hml : mi.length = k.length)
    (hf : f < size) (ht : t < size) (hk : ∀ i ∈ k, i < size) (hm : ∀ i ∈ mi, i < size)
    (hx : ∀ r, ∀ i ∈ x r, i < size) (hy : ∀ r, ∀ i ∈ y r, i < size) :
    WellFormed size (compileScaledRows f t k mi x y).gates ∧
      ∀ r, ∀ i ∈ (compileScaledRows f t k mi x y).outputs r,
        i < size+(compileScaledRows f t k mi x y).gates.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileScaledRows f t k mi (fun i : Fin n => x i.succ) (fun i : Fin n => y i.succ)
    have htail := ih (fun i => x i.succ) (fun i => y i.succ) (fun i => hxl i.succ) (fun i => hyl i.succ)
      (fun i => hx i.succ) (fun i => hy i.succ)
    have hhead := compileScaledDifference_valid (f+tail.gates.length) (t+tail.gates.length) (size+tail.gates.length)
      (shiftRefs k tail.gates.length) (shiftRefs (x 0) tail.gates.length)
      (shiftRefs (y 0) tail.gates.length) (shiftRefs mi tail.gates.length)
      (by simp [hxl]) (by simp [hyl]) (by simp [hml]) (by omega) (by omega)
      (shiftRefs_valid _ size _ hk) (shiftRefs_valid _ size _ (hx 0))
      (shiftRefs_valid _ size _ (hy 0)) (shiftRefs_valid _ size _ hm)
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨htail.1, hhead.1⟩
    · intro r
      cases r using Fin.cases with
      | zero =>
        intro i hi
        have h := hhead.2 i hi
        simpa only [compileScaledRows, List.length_append, Nat.add_assoc] using h
      | succ r =>
        have h := shiftRefs_valid (tail.outputs r) (size+tail.gates.length)
          (compileScaledDifference (f+tail.gates.length) (t+tail.gates.length)
            (shiftRefs k tail.gates.length) (shiftRefs (x 0) tail.gates.length)
            (shiftRefs (y 0) tail.gates.length) (shiftRefs mi tail.gates.length)).gates.length (htail.2 r)
        simpa only [compileScaledRows, Fin.cases_succ, List.length_append, Nat.add_assoc] using h

theorem compileScaledRows_matches_scaledRowWords {width : ℕ} (f t N : ℕ) (kr mi : List ℕ)
    (xr yr : Fin 4 → List ℕ) (wires : List Bool)
    (k : PrimeModularGates.Word width) (x y : Fin 4 → PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hk : readOutputs wires kr = k.val) (hx : ∀ r, readOutputs wires (xr r) = (x r).val)
    (hy : ∀ r, readOutputs wires (yr r) = (y r).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r : Fin 4) :
    readOutputs (eval (compileScaledRows f t kr mi xr yr).gates wires)
      ((compileScaledRows f t kr mi xr yr).outputs r) =
      ((PrimeModularGates.scaledRowWords N k x y).value r).val :=
  compileScaledRows_value f t N kr mi xr yr wires k x y hf ht hk hx hy hm r

theorem compileScaledRows_field {width N : ℕ} [NeZero N] (f t : ℕ) (kr mi : List ℕ)
    (xr yr : Fin 4 → List ℕ) (wires : List Bool)
    (k : PrimeModularGates.Word width) (x y : Fin 4 → PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hk : readOutputs wires kr = k.val) (hx : ∀ r, readOutputs wires (xr r) = (x r).val)
    (hy : ∀ r, readOutputs wires (yr r) = (y r).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hkr : PrimeModularGates.wordNat k < N)
    (hxr : ∀ r, PrimeModularGates.wordNat (x r) < N) (r : Fin 4) :
    (PrimeModularGates.decode (readOutputs (eval (compileScaledRows f t kr mi xr yr).gates wires)
      ((compileScaledRows f t kr mi xr yr).outputs r)) : ZMod N) =
      PrimeModularGates.wordValueMod N (x r) -
        PrimeModularGates.wordValueMod N k * PrimeModularGates.wordValueMod N (y r) := by
  rw [compileScaledRows_matches_scaledRowWords f t N kr mi xr yr wires k x y hf ht hk hx hy hm r]
  exact PrimeModularGates.scaledRowWords_value k x y hCapacity hkr hxr r

theorem compileScaledRows_four_length (f t : ℕ) (k mi : List ℕ) (x y : Fin 4 → List ℕ)
    (hx : ∀ r, (x r).length = k.length) (hy : ∀ r, (y r).length = k.length) (hm : mi.length = k.length) :
    (compileScaledRows f t k mi x y).gates.length = 116*k.length*k.length+96*k.length+4 := by
  rw [(compileScaledRows_lengths f t k mi x y hx hy hm).1]
  ring

theorem compileScaledRows_steps_le {n : ℕ} (f t : ℕ) (k mi : List ℕ) (x y : Fin n → List ℕ)
    (wires : List Bool) (hx : ∀ r, (x r).length = k.length) (hy : ∀ r, (y r).length = k.length)
    (hm : mi.length = k.length) :
    let w := k.length
    let g := (29*w*w+24*w+1)*n
    (runCompiled (flattenRows (compileScaledRows f t k mi x y)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(n*w)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileScaledRows f t k mi x y)) wires
  rw [flattenRows_outputs_length _ _ (compileScaledRows_lengths f t k mi x y hx hy hm).2] at h
  simpa only [flattenRows, (compileScaledRows_lengths f t k mi x y hx hy hm).1] using h

/-! ### Row-clearing enables -/

/-- Inputs follow two decoders: destination at decoderOutput+6, pivot at decoderOutput.
One shared valid bit and three gates per row implement the exclusion predicate. -/
def clearGuardTail (truth empty : ℕ) : List Gate :=
  [⟨.xor,empty,truth⟩,
   ⟨.xor,4,truth+1⟩, ⟨.and,11,0⟩, ⟨.and,0,2⟩,
   ⟨.xor,6,truth+4⟩, ⟨.and,13,0⟩, ⟨.and,0,5⟩,
   ⟨.xor,8,truth+7⟩, ⟨.and,15,0⟩, ⟨.and,0,8⟩,
   ⟨.xor,10,truth+10⟩, ⟨.and,17,0⟩, ⟨.and,0,11⟩]

def clearGuardOutput : Fin 4 → ℕ := ![9,6,3,0]

def compileClearGuard (dl dh pl ph empty truth : ℕ) : CompiledWord :=
  ⟨writeDecoders dl dh pl ph truth ++ clearGuardTail (truth+12) (empty+12), [9,6,3,0]⟩

@[simp] theorem compileClearGuard_length (dl dh pl ph empty truth : ℕ) :
    (compileClearGuard dl dh pl ph empty truth).gates.length = 25 := rfl

@[simp] theorem compileClearGuard_outputs_length (dl dh pl ph empty truth : ℕ) :
    (compileClearGuard dl dh pl ph empty truth).outputs.length = 4 := rfl

theorem clearGuardTail_value (truth empty : ℕ) (wires : List Bool) (r : Fin 4) :
    (eval (clearGuardTail truth empty) wires).getD (clearGuardOutput r) false =
      ((wires.getD (decoderOutput r+6) false && (wires.getD (decoderOutput r) false ^^ wires.getD truth false)) &&
        (wires.getD empty false ^^ wires.getD truth false)) := by
  fin_cases r <;> simp [clearGuardTail, clearGuardOutput, decoderOutput, eval, evalGate, Op.apply, List.getD]

theorem compileClearGuard_value (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r : Fin 4) :
    (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD (clearGuardOutput r) false =
      (PrimeModularGates.clearRowEnable (wires.getD dl false) (wires.getD dh false)
        (wires.getD pl false) (wires.getD ph false) (wires.getD empty false)).value r := by
  have hs (i : ℕ) : (eval (writeDecoders dl dh pl ph truth) wires).getD (i+12) false = wires.getD i false := by
    simpa only [writeDecoders_length] using eval_getD_old (writeDecoders dl dh pl ph truth) wires i
  rw [compileClearGuard, eval_append, clearGuardTail_value, writeDecoders_row _ _ _ _ _ wires ht,
    writeDecoders_col _ _ _ _ _ wires ht, hs, hs, ht]
  rfl

theorem compileClearGuard_selected (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r : Fin 4) :
    (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD (clearGuardOutput r) false = true ↔
      r = PrimeModularGates.wordIndex2 (wires.getD dl false) (wires.getD dh false) ∧
      r ≠ PrimeModularGates.wordIndex2 (wires.getD pl false) (wires.getD ph false) ∧
      wires.getD empty false = false := by
  rw [compileClearGuard_value dl dh pl ph empty truth wires ht r, PrimeModularGates.clearRowEnable_value]

theorem compileClearGuard_empty (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (he : wires.getD empty false = true) (r : Fin 4) :
    (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD (clearGuardOutput r) false = false := by
  apply Bool.eq_false_iff.mpr
  intro hon
  have h := (compileClearGuard_selected dl dh pl ph empty truth wires ht r).mp hon
  have hh : true = false := he.symm.trans h.2.2
  cases hh

theorem compileClearGuard_preserves_pivot (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD
      (clearGuardOutput (PrimeModularGates.wordIndex2 (wires.getD pl false) (wires.getD ph false))) false = false := by
  apply Bool.eq_false_iff.mpr
  intro hon
  exact ((compileClearGuard_selected dl dh pl ph empty truth wires ht _).mp hon).2.1 rfl

theorem compileClearGuard_at_most_one (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r s : Fin 4)
    (hr : (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD (clearGuardOutput r) false = true)
    (hs : (eval (compileClearGuard dl dh pl ph empty truth).gates wires).getD (clearGuardOutput s) false = true) :
    r = s := by
  have hr' := (compileClearGuard_selected dl dh pl ph empty truth wires ht r).mp hr
  have hs' := (compileClearGuard_selected dl dh pl ph empty truth wires ht s).mp hs
  exact hr'.1.trans hs'.1.symm

theorem compileClearGuard_valid (dl dh pl ph empty truth size : ℕ)
    (hdl : dl < size) (hdh : dh < size) (hpl : pl < size) (hph : ph < size)
    (he : empty < size) (ht : truth < size) :
    WellFormed size (compileClearGuard dl dh pl ph empty truth).gates ∧
      ∀ i ∈ (compileClearGuard dl dh pl ph empty truth).outputs, i < size+25 := by
  have hd := writeDecoders_valid dl dh pl ph truth size hdl hdh hpl hph ht
  constructor
  · rw [compileClearGuard, wellFormed_append]
    constructor
    · exact hd
    · simp [writeDecoders_length, clearGuardTail, WellFormed]
      omega
  · simp [compileClearGuard]

theorem compileClearGuard_gathered (dl dh pl ph empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) :
    (runCompiled (compileClearGuard dl dh pl ph empty truth) wires).value =
      List.ofFn (fun r => (PrimeModularGates.clearRowEnable (wires.getD dl false) (wires.getD dh false)
        (wires.getD pl false) (wires.getD ph false) (wires.getD empty false)).value r) := by
  have hl : (compileClearGuard dl dh pl ph empty truth).outputs = List.ofFn clearGuardOutput := by
    change [9,6,3,0] = List.ofFn clearGuardOutput
    decide
  rw [runCompiled_value, hl]
  simp only [readOutputs, List.map_ofFn, Function.comp_def]
  congr 1
  funext r
  exact compileClearGuard_value dl dh pl ph empty truth wires ht r

theorem compileClearGuard_steps_le (dl dh pl ph empty truth : ℕ) (wires : List Bool) :
    (runCompiled (compileClearGuard dl dh pl ph empty truth) wires).steps ≤ 54*wires.length+1489 := by
  have h := runCompiled_steps_le (compileClearGuard dl dh pl ph empty truth) wires
  rw [compileClearGuard_length, compileClearGuard_outputs_length] at h
  nlinarith

example : ∀ dl dh pl ph empty : Bool,
    (runCompiled (compileClearGuard 0 1 2 3 4 5) [dl,dh,pl,ph,empty,true]).value =
      List.ofFn (fun r : Fin 4 => decide
        (r = PrimeModularGates.wordIndex2 dl dh ∧ r ≠ PrimeModularGates.wordIndex2 pl ph ∧ empty = false)) := by decide

/-! ### Guarded row replacement -/

/-- Independent word muxes read a common original input state. -/
def compileMuxRows : {n : ℕ} → (Fin n → ℕ) → (Fin n → List ℕ) → (Fin n → List ℕ) → CompiledRows n
  | 0, _, _, _ => ⟨[], Fin.elim0⟩
  | n+1, selectors, yes, no =>
    let tail := compileMuxRows (fun i : Fin n => selectors i.succ) (fun i => yes i.succ) (fun i => no i.succ)
    let head := compileWordMux (selectors 0+tail.gates.length)
      ((shiftRefs (yes 0) tail.gates.length).zip (shiftRefs (no 0) tail.gates.length))
    ⟨tail.gates ++ head.gates, Fin.cases head.outputs (fun i => shiftRefs (tail.outputs i) head.gates.length)⟩

theorem compileMuxRows_lengths {n : ℕ} (selectors : Fin n → ℕ) (yes no : Fin n → List ℕ) (width : ℕ)
    (hy : ∀ i, (yes i).length = width) (hn : ∀ i, (no i).length = width) :
    (compileMuxRows selectors yes no).gates.length = 3*width*n ∧
      ∀ i, ((compileMuxRows selectors yes no).outputs i).length = width := by
  induction n with
  | zero => simp [compileMuxRows]
  | succ n ih =>
    have ht := ih (fun i => selectors i.succ) (fun i => yes i.succ) (fun i => no i.succ)
      (fun i => hy i.succ) (fun i => hn i.succ)
    constructor
    · simp only [compileMuxRows, List.length_append, compileWordMux_length, List.length_zip, shiftRefs_length, hy, hn, Nat.min_self]
      rw [ht.1]
      ring
    · intro i
      cases i using Fin.cases with
      | zero => simp [compileMuxRows, hy, hn]
      | succ i => simpa only [compileMuxRows, Fin.cases_succ, shiftRefs_length] using ht.2 i

theorem compileMuxRows_value {n : ℕ} (selectors : Fin n → ℕ) (yes no : Fin n → List ℕ)
    (wires : List Bool) (hl : ∀ i, (yes i).length = (no i).length) (i : Fin n) :
    readOutputs (eval (compileMuxRows selectors yes no).gates wires) ((compileMuxRows selectors yes no).outputs i) =
      if wires.getD (selectors i) false then readOutputs wires (yes i) else readOutputs wires (no i) := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    cases i using Fin.cases with
    | zero =>
      simp only [compileMuxRows, eval_append, Fin.cases_zero]
      rw [compileWordMux_zip_value _ _ _ _ (by simp [hl]), eval_getD_old, read_shiftRefs, read_shiftRefs]
    | succ i =>
      simp only [compileMuxRows, eval_append, Fin.cases_succ]
      rw [read_shiftRefs]
      exact ih (fun i => selectors i.succ) (fun i => yes i.succ) (fun i => no i.succ) (fun i => hl i.succ) i

theorem compileMuxRows_valid {n : ℕ} (selectors : Fin n → ℕ) (yes no : Fin n → List ℕ) (size : ℕ)
    (hl : ∀ i, (yes i).length = (no i).length) (hs : ∀ i, selectors i < size)
    (hy : ∀ r, ∀ i ∈ yes r, i < size) (hn : ∀ r, ∀ i ∈ no r, i < size) :
    WellFormed size (compileMuxRows selectors yes no).gates ∧
      ∀ r, ∀ i ∈ (compileMuxRows selectors yes no).outputs r, i < size+(compileMuxRows selectors yes no).gates.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileMuxRows (fun i : Fin n => selectors i.succ) (fun i => yes i.succ) (fun i => no i.succ)
    let pairs := (shiftRefs (yes 0) tail.gates.length).zip (shiftRefs (no 0) tail.gates.length)
    have ht := ih (fun i => selectors i.succ) (fun i => yes i.succ) (fun i => no i.succ)
      (fun i => hl i.succ) (fun i => hs i.succ) (fun i => hy i.succ) (fun i => hn i.succ)
    have hh := compileWordMux_wellFormed (selectors 0+tail.gates.length) (size+tail.gates.length) pairs
      (by have h := hs 0; omega) (zip_reference_bounds _ _ _ (by simp [hl])
        (shiftRefs_valid _ size _ (hy 0)) (shiftRefs_valid _ size _ (hn 0)))
    have ho := compileWordMux_outputs_in_range (selectors 0+tail.gates.length) (size+tail.gates.length) pairs
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨ht.1, hh⟩
    · intro r
      cases r using Fin.cases with
      | zero =>
        intro i hi
        have h := ho i hi
        simpa only [compileMuxRows, List.length_append, Nat.add_assoc] using h
      | succ r =>
        have h := shiftRefs_valid (tail.outputs r) (size+tail.gates.length)
          (compileWordMux (selectors 0+tail.gates.length) pairs).gates.length (ht.2 r)
        simpa only [compileMuxRows, Fin.cases_succ, List.length_append, Nat.add_assoc] using h

/-- Replace an enabled row by four supplied words, retaining every other cell. -/
def compileGuardedStore (dl dh pl ph empty truth : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (newRow : Fin 4 → List ℕ) : CompiledRows 16 :=
  let guard := compileClearGuard dl dh pl ph empty truth
  let updates := compileMuxRows (fun i : Fin 16 => clearGuardOutput (storeRow i))
    (fun i => shiftRefs (newRow (storeCol i)) guard.gates.length)
    (fun i => shiftRefs (cells (storeRow i) (storeCol i)) guard.gates.length)
  ⟨guard.gates ++ updates.gates, updates.outputs⟩

theorem compileGuardedStore_lengths (dl dh pl ph empty truth width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (newRow : Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (hn : ∀ c, (newRow c).length = width) :
    (compileGuardedStore dl dh pl ph empty truth cells newRow).gates.length = 48*width+25 ∧
      ∀ i, ((compileGuardedStore dl dh pl ph empty truth cells newRow).outputs i).length = width := by
  have hu := compileMuxRows_lengths (fun i : Fin 16 => clearGuardOutput (storeRow i))
    (fun i => shiftRefs (newRow (storeCol i)) 25) (fun i => shiftRefs (cells (storeRow i) (storeCol i)) 25)
    width (by intro i; simp [hn]) (by intro i; simp [hc])
  simp only [compileGuardedStore, List.length_append, compileClearGuard_length]
  rw [hu.1]
  constructor
  · omega
  · exact hu.2

theorem compileGuardedStore_value (dl dh pl ph empty truth width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (newRow : Fin 4 → List ℕ) (wires : List Bool)
    (hc : ∀ r c, (cells r c).length = width) (hn : ∀ c, (newRow c).length = width)
    (ht : wires.getD truth false = true) (r c : Fin 4) :
    readOutputs (eval (compileGuardedStore dl dh pl ph empty truth cells newRow).gates wires)
      ((compileGuardedStore dl dh pl ph empty truth cells newRow).outputs (storeIndex r c)) =
      if r = PrimeModularGates.wordIndex2 (wires.getD dl false) (wires.getD dh false) ∧
         r ≠ PrimeModularGates.wordIndex2 (wires.getD pl false) (wires.getD ph false) ∧ wires.getD empty false = false
      then readOutputs wires (newRow c) else readOutputs wires (cells r c) := by
  simp only [compileGuardedStore, eval_append]
  rw [compileMuxRows_value _ _ _ _ (by intro i; simp [hc, hn]), storeRow_index, storeCol_index,
    read_shiftRefs, read_shiftRefs]
  simp only [compileClearGuard_selected dl dh pl ph empty truth wires ht r]

theorem compileGuardedStore_valid (dl dh pl ph empty truth width size : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (newRow : Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (hn : ∀ c, (newRow c).length = width)
    (hdl : dl < size) (hdh : dh < size) (hpl : pl < size) (hph : ph < size) (he : empty < size) (ht : truth < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) (hnew : ∀ c, ∀ i ∈ newRow c, i < size) :
    WellFormed size (compileGuardedStore dl dh pl ph empty truth cells newRow).gates ∧
      ∀ r, ∀ i ∈ (compileGuardedStore dl dh pl ph empty truth cells newRow).outputs r,
        i < size+(compileGuardedStore dl dh pl ph empty truth cells newRow).gates.length := by
  have hg := compileClearGuard_valid dl dh pl ph empty truth size hdl hdh hpl hph he ht
  have hs (r : Fin 4) : clearGuardOutput r < size+25 := by
    fin_cases r <;> simp [clearGuardOutput]
  have hu := compileMuxRows_valid (fun i : Fin 16 => clearGuardOutput (storeRow i))
    (fun i => shiftRefs (newRow (storeCol i)) 25) (fun i => shiftRefs (cells (storeRow i) (storeCol i)) 25) (size+25)
    (by intro i; simp [hc, hn]) (fun i => hs (storeRow i))
    (fun i => shiftRefs_valid _ size _ (hnew (storeCol i)))
    (fun i => shiftRefs_valid _ size _ (href (storeRow i) (storeCol i)))
  simp only [compileGuardedStore, compileClearGuard_length]
  constructor
  · rw [wellFormed_append]
    constructor
    · exact hg.1
    · simp only [compileClearGuard_length]
      with_reducible exact hu.1
  · intro r i hi
    have h := hu.2 r i hi
    simpa only [List.length_append, compileClearGuard_length, Nat.add_assoc] using h

theorem compileGuardedStore_steps_le (dl dh pl ph empty truth width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (newRow : Fin 4 → List ℕ) (wires : List Bool)
    (hc : ∀ r c, (cells r c).length = width) (hn : ∀ c, (newRow c).length = width) :
    let g := 48*width+25
    (runCompiled (flattenRows (compileGuardedStore dl dh pl ph empty truth cells newRow)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(16*width)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileGuardedStore dl dh pl ph empty truth cells newRow)) wires
  rw [flattenRows_outputs_length _ _ (compileGuardedStore_lengths dl dh pl ph empty truth width cells newRow hc hn).2] at h
  simpa only [flattenRows, (compileGuardedStore_lengths dl dh pl ph empty truth width cells newRow hc hn).1] using h

theorem compileGuardedStore_preserves (dl dh pl ph empty truth width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (newRow : Fin 4 → List ℕ) (wires : List Bool)
    (hc : ∀ r c, (cells r c).length = width) (hn : ∀ c, (newRow c).length = width)
    (ht : wires.getD truth false = true) (r c : Fin 4)
    (hDisabled : ¬(r = PrimeModularGates.wordIndex2 (wires.getD dl false) (wires.getD dh false) ∧
      r ≠ PrimeModularGates.wordIndex2 (wires.getD pl false) (wires.getD ph false) ∧ wires.getD empty false = false)) :
    readOutputs (eval (compileGuardedStore dl dh pl ph empty truth cells newRow).gates wires)
      ((compileGuardedStore dl dh pl ph empty truth cells newRow).outputs (storeIndex r c)) =
      readOutputs wires (cells r c) := by
  rw [compileGuardedStore_value dl dh pl ph empty truth width cells newRow wires hc hn ht r c, ite_eq_right hDisabled]

theorem compileGuardedStore_matches_muxWord {width : ℕ} (dl dh pl ph empty truth : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (newRefs : Fin 4 → List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) (newRow : Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hn : ∀ c, readOutputs wires (newRefs c) = (newRow c).val)
    (ht : wires.getD truth false = true) (r c : Fin 4) :
    readOutputs (eval (compileGuardedStore dl dh pl ph empty truth refs newRefs).gates wires)
      ((compileGuardedStore dl dh pl ph empty truth refs newRefs).outputs (storeIndex r c)) =
      (PrimeModularGates.muxWord
        ((PrimeModularGates.clearRowEnable (wires.getD dl false) (wires.getD dh false)
          (wires.getD pl false) (wires.getD ph false) (wires.getD empty false)).value r)
        (newRow c) (cells r c)).value.val := by
  have hcl : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hnl : ∀ c, (newRefs c).length = width := by
    intro c
    simpa only [readOutputs, List.length_map, (newRow c).property] using congrArg List.length (hn c)
  rw [compileGuardedStore_value dl dh pl ph empty truth width refs newRefs wires hcl hnl ht r c,
    PrimeModularGates.muxWord_value]
  simp only [PrimeModularGates.clearRowEnable_value]
  split <;> simp only [hc, hn]

/-! ### Complete one-row clearing -/

def clearRowScalar (f t N dl dh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let p := compilePivot f t cl ch cells
  compileEliminationScalar (f+p.gates.length) (t+p.gates.length) N
    (dl+p.gates.length) (dh+p.gates.length) (cl+p.gates.length) (ch+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length)

def clearRowX (f t N dl dh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 4 :=
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let offset := p.gates.length+s.gates.length
  compileRows (dl+offset) (dh+offset) (fun c r => shiftRefs (cells r c) offset)

def clearRowY (f t N dl dh cl ch : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 4 :=
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  compileRows (1+s.gates.length+x.gates.length) (0+s.gates.length+x.gates.length)
    (fun c r => shiftRefs (cells r c) (p.gates.length+s.gates.length+x.gates.length))

def clearRowDifferences (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) : CompiledRows 4 :=
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  let offset := p.gates.length+s.gates.length+x.gates.length+y.gates.length
  compileScaledRows (f+offset) (t+offset) (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length))
    (shiftRefs mi offset) (fun c => shiftRefs (x.outputs c) y.gates.length) y.outputs

def clearRowOutput (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) : CompiledRows 16 :=
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  let d := clearRowDifferences f t N dl dh cl ch width cells ones mi
  let sincePivot := s.gates.length+x.gates.length+y.gates.length+d.gates.length
  let offset := p.gates.length+sincePivot
  compileGuardedStore (dl+offset) (dh+offset) (1+sincePivot) (0+sincePivot) (2+sincePivot) (t+offset)
    (fun r c => shiftRefs (cells r c) offset) d.outputs

def compileClearRow (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) : CompiledRows 16 :=
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  let d := clearRowDifferences f t N dl dh cl ch width cells ones mi
  let u := clearRowOutput f t N dl dh cl ch width cells ones mi
  ⟨p.gates ++ s.gates ++ x.gates ++ y.gates ++ d.gates ++ u.gates, u.outputs⟩

theorem clearRowScalar_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (clearRowScalar f t N dl dh cl ch cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+29*width*width+133*width+16 ∧
    (clearRowScalar f t N dl dh cl ch cells ones mi).outputs.length = width+1 := by
  apply compileEliminationScalar_lengths
  · intro r c; simp only [shiftRefs_length, hc]
  · simp only [shiftRefs_length, ho]
  · simp only [shiftRefs_length, hm]

theorem clearRowX_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) :
    (clearRowX f t N dl dh cl ch cells ones mi).gates.length = 36*width ∧
      ∀ c, ((clearRowX f t N dl dh cl ch cells ones mi).outputs c).length = width := by
  have h := compileRows_lengths
    (dl+((compilePivot f t cl ch cells).gates.length+(clearRowScalar f t N dl dh cl ch cells ones mi).gates.length))
    (dh+((compilePivot f t cl ch cells).gates.length+(clearRowScalar f t N dl dh cl ch cells ones mi).gates.length)) width
    (fun c r => shiftRefs (cells r c) ((compilePivot f t cl ch cells).gates.length+(clearRowScalar f t N dl dh cl ch cells ones mi).gates.length))
    (by intro c r; simp only [shiftRefs_length, hc])
  simpa only [clearRowX, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h

theorem clearRowY_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) :
    (clearRowY f t N dl dh cl ch cells ones mi).gates.length = 36*width ∧
      ∀ c, ((clearRowY f t N dl dh cl ch cells ones mi).outputs c).length = width := by
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  have h := compileRows_lengths (1+s.gates.length+x.gates.length) (0+s.gates.length+x.gates.length) width
    (fun c r => shiftRefs (cells r c) (p.gates.length+s.gates.length+x.gates.length))
    (by intro c r; simp only [shiftRefs_length, hc])
  simpa only [clearRowY, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h

theorem clearRowDifferences_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (clearRowDifferences f t N dl dh cl ch width cells ones mi).gates.length = 116*width*width+96*width+4 ∧
      ∀ c, ((clearRowDifferences f t N dl dh cl ch width cells ones mi).outputs c).length = width := by
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  have hs : s.outputs.length = width+1 := (clearRowScalar_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2
  have hx := (clearRowX_lengths f t N dl dh cl ch width cells ones mi hc).2
  have hy := (clearRowY_lengths f t N dl dh cl ch width cells ones mi hc).2
  have hk : (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length)).length = width := by
    simp only [shiftRefs_length, List.length_take, hs]; omega
  have h := compileScaledRows_lengths (f+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (t+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length))
    (shiftRefs mi (p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (fun c => shiftRefs (x.outputs c) y.gates.length) y.outputs
    (by intro c; simp only [shiftRefs_length, hk]; exact hx c)
    (by intro c; rw [hk]; exact hy c) (by simp only [shiftRefs_length, hk, hm])
  rw [hk] at h
  constructor
  · have h' := h.1
    dsimp only [clearRowDifferences]
    rw [h']
    ring
  · exact h.2

theorem clearRowOutput_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (clearRowOutput f t N dl dh cl ch width cells ones mi).gates.length = 48*width+25 ∧
      ∀ i, ((clearRowOutput f t N dl dh cl ch width cells ones mi).outputs i).length = width := by
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  let d := clearRowDifferences f t N dl dh cl ch width cells ones mi
  let offset := p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)
  let sincePivot := s.gates.length+x.gates.length+y.gates.length+d.gates.length
  have h := compileGuardedStore_lengths (dl+offset) (dh+offset) (1+sincePivot) (0+sincePivot) (2+sincePivot) (t+offset)
    width (fun r c => shiftRefs (cells r c) offset) d.outputs
    (by intro r c; simp only [shiftRefs_length, hc])
    (clearRowDifferences_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2
  simp only [clearRowOutput]
  with_reducible exact h

theorem compileClearRow_lengths (f t N dl dh cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileClearRow f t N dl dh cl ch width cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+145*width*width+389*width+61 ∧
    ∀ i, ((compileClearRow f t N dl dh cl ch width cells ones mi).outputs i).length = width := by
  constructor
  · simp only [compileClearRow, List.length_append, compilePivot_length f t cl ch width cells hc,
      (clearRowScalar_lengths f t N dl dh cl ch width cells ones mi hc ho hm).1,
      (clearRowX_lengths f t N dl dh cl ch width cells ones mi hc).1,
      (clearRowY_lengths f t N dl dh cl ch width cells ones mi hc).1,
      (clearRowDifferences_lengths f t N dl dh cl ch width cells ones mi hc ho hm).1,
      (clearRowOutput_lengths f t N dl dh cl ch width cells ones mi hc ho hm).1]
    ring
  · exact (clearRowOutput_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2

theorem compileEliminationScalar_word {width : ℕ} (f t N rl rh cl ch : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    readOutputs (eval (compileEliminationScalar f t N rl rh cl ch refs ones mi).gates wires)
      ((compileEliminationScalar f t N rl rh cl ch refs ones mi).outputs.take width) =
      (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD rl false) (wires.getD rh false)
        (wires.getD cl false) (wires.getD ch false) cells).value.1.val := by
  have h := compileEliminationScalar_value f t N rl rh cl ch refs ones mi wires cells hc hf ht ho hm
  rw [runCompiled_value] at h
  change (List.map _ ((compileEliminationScalar f t N rl rh cl ch refs ones mi).outputs.take width)) = _
  rw [List.map_take]
  change (readOutputs _ _).take width = _
  rw [h]
  let result := (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD rl false) (wires.getD rh false)
    (wires.getD cl false) (wires.getD ch false) cells).value
  simpa only [result.1.property] using List.take_left (l₁ := result.1.val) (l₂ := [result.2])

theorem compileClearRow_value {width : ℕ} (f t N dl dh cl ch : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r c : Fin 4) :
    readOutputs (eval (compileClearRow f t N dl dh cl ch width refs ones mi).gates wires)
      ((compileClearRow f t N dl dh cl ch width refs ones mi).outputs (storeIndex r c)) =
      ((PrimeModularGates.clearOneRowWordStore4 N (wires.getD dl false) (wires.getD dh false)
        (wires.getD cl false) (wires.getD ch false) cells).value r c).val := by
  let p := compilePivot f t cl ch refs
  let s := clearRowScalar f t N dl dh cl ch refs ones mi
  let x := clearRowX f t N dl dh cl ch refs ones mi
  let y := clearRowY f t N dl dh cl ch refs ones mi
  let d := clearRowDifferences f t N dl dh cl ch width refs ones mi
  let wp := eval p.gates wires
  let ws := eval s.gates wp
  let wx := eval x.gates ws
  let wy := eval y.gates wx
  let wd := eval d.gates wy
  let a := (PrimeModularGates.pivotAddressWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value
  let k := (PrimeModularGates.eliminationScalarWordStore4 N (wires.getD dl false) (wires.getD dh false)
    (wires.getD cl false) (wires.getD ch false) cells).value.1
  let xv := fun c => cells (PrimeModularGates.wordIndex2 (wires.getD dl false) (wires.getD dh false)) c
  let yv := fun c => cells (PrimeModularGates.wordIndex2 a.1.1 a.1.2) c
  let dv := (PrimeModularGates.scaledRowWords N k xv yv).value
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hp := compilePivot_matches_pivotAddressWordStore4 f t cl ch refs wires cells hc hf ht
  have hpl : wp.getD 1 false = a.1.1 := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hp
  have hph : wp.getD 0 false = a.1.2 := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hp
  have hpe : wp.getD 2 false = a.2 := congrArg (fun p : (Bool × Bool) × Bool => p.2) hp
  have hsw (i : ℕ) : ws.getD (i+(p.gates.length+s.gates.length)) false = wires.getD i false := by
    simp only [ws, wp, ← Nat.add_assoc, eval_getD_old]
  have hsr (indices : List ℕ) : readOutputs ws (shiftRefs indices (p.gates.length+s.gates.length)) = readOutputs wires indices :=
    read_shiftRefs_two p.gates s.gates wires indices
  have hxr (indices : List ℕ) : readOutputs wx (shiftRefs indices (p.gates.length+s.gates.length+x.gates.length)) = readOutputs wires indices := by
    simpa only [List.length_append, eval_append] using read_shiftRefs (p.gates++s.gates++x.gates) wires indices
  have hyr (indices : List ℕ) : readOutputs wy (shiftRefs indices (p.gates.length+s.gates.length+x.gates.length+y.gates.length)) = readOutputs wires indices := by
    simpa only [List.length_append, eval_append] using read_shiftRefs (p.gates++s.gates++x.gates++y.gates) wires indices
  have hyw (i : ℕ) : wy.getD (i+(p.gates.length+s.gates.length+x.gates.length+y.gates.length)) false = wires.getD i false := by
    simp only [wy, wx, ws, wp, ← Nat.add_assoc, eval_getD_old]
  have hs : readOutputs ws (s.outputs.take width) = k.val := by
    have h := compileEliminationScalar_word (f+p.gates.length) (t+p.gates.length) N
      (dl+p.gates.length) (dh+p.gates.length) (cl+p.gates.length) (ch+p.gates.length)
      (fun r c => shiftRefs (refs r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length)
      wp cells (by intro r c; rw [read_shiftRefs]; exact hc r c)
      (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
      (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm)
    simp only [wp, eval_getD_old] at h
    exact h
  have hx (c : Fin 4) : readOutputs wx (x.outputs c) = (xv c).val := by
    have h := compileRows_value (dl+(p.gates.length+s.gates.length)) (dh+(p.gates.length+s.gates.length)) width
      (fun c r => shiftRefs (refs r c) (p.gates.length+s.gates.length)) ws
      (by intro c r; simp only [shiftRefs_length, hlen]) c
    rw [hsw, hsw, hsr, hc] at h
    simp only [wx, x, clearRowX]
    with_reducible exact h
  have hxw (i : ℕ) : wx.getD (i+s.gates.length+x.gates.length) false = wp.getD i false := by
    simp only [wx, ws, eval_getD_old]
  have hy (c : Fin 4) : readOutputs wy (y.outputs c) = (yv c).val := by
    have h := compileRows_value (1+s.gates.length+x.gates.length) (0+s.gates.length+x.gates.length) width
      (fun c r => shiftRefs (refs r c) (p.gates.length+s.gates.length+x.gates.length)) wx
      (by intro c r; simp only [shiftRefs_length, hlen]) c
    rw [hxw, hxw, hpl, hph, hxr, hc] at h
    simp only [wy, y, clearRowY]
    with_reducible exact h
  have hd (c : Fin 4) : readOutputs wd (d.outputs c) = (dv c).val := by
    have h := compileScaledRows_matches_scaledRowWords
      (f+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
      (t+(p.gates.length+s.gates.length+x.gates.length+y.gates.length)) N
      (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length))
      (shiftRefs mi (p.gates.length+s.gates.length+x.gates.length+y.gates.length))
      (fun c => shiftRefs (x.outputs c) y.gates.length) y.outputs wy k xv yv
      (by rw [hyw]; exact hf) (by rw [hyw]; exact ht)
      (by rw [read_shiftRefs_two]; exact hs)
      (by intro c; rw [read_shiftRefs]; exact hx c) hy (by rw [hyr]; exact hm) c
    simp only [wd, d, clearRowDifferences]
    with_reducible exact h
  have hwr (indices : List ℕ) : readOutputs wd
      (shiftRefs indices (p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length))) = readOutputs wires indices := by
    simpa only [List.length_append, eval_append, Nat.add_assoc] using read_shiftRefs (p.gates++s.gates++x.gates++y.gates++d.gates) wires indices
  have hww (i : ℕ) : wd.getD (i+(p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length))) false = wires.getD i false := by
    simp only [wd, wy, wx, ws, wp, ← Nat.add_assoc, eval_getD_old]
  have hpw (i : ℕ) : wd.getD (i+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)) false = wp.getD i false := by
    simp only [wd, wy, wx, ws, ← Nat.add_assoc, eval_getD_old]
  have hu := compileGuardedStore_matches_muxWord
    (dl+(p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)))
    (dh+(p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)))
    (1+(s.gates.length+x.gates.length+y.gates.length+d.gates.length))
    (0+(s.gates.length+x.gates.length+y.gates.length+d.gates.length))
    (2+(s.gates.length+x.gates.length+y.gates.length+d.gates.length))
    (t+(p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)))
    (fun r c => shiftRefs (refs r c) (p.gates.length+(s.gates.length+x.gates.length+y.gates.length+d.gates.length)))
    d.outputs wd cells dv (by intro r c; rw [hwr]; exact hc r c) hd (by rw [hww]; exact ht) r c
  rw [hww, hww, hpw, hpw, hpw, hpl, hph, hpe] at hu
  simp only [compileClearRow, eval_append, clearRowOutput]
  simpa only [PrimeModularGates.clearOneRowWordStore4, PrimeModularGates.readFourWords_value] using hu

theorem compileClearRow_valid (f t N dl dh cl ch width size : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (hdl : dl < size) (hdh : dh < size) (hcl : cl < size) (hch : ch < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileClearRow f t N dl dh cl ch width cells ones mi).gates ∧
      ∀ r, ∀ i ∈ (compileClearRow f t N dl dh cl ch width cells ones mi).outputs r,
        i < size+(compileClearRow f t N dl dh cl ch width cells ones mi).gates.length := by
  let p := compilePivot f t cl ch cells
  let s := clearRowScalar f t N dl dh cl ch cells ones mi
  let x := clearRowX f t N dl dh cl ch cells ones mi
  let y := clearRowY f t N dl dh cl ch cells ones mi
  let d := clearRowDifferences f t N dl dh cl ch width cells ones mi
  have hp := compilePivot_valid f t cl ch width size cells hc hf ht hcl hch href
  have hpl : p.gates.length = 40*width+16 := compilePivot_length f t cl ch width cells hc
  have hs := compileEliminationScalar_valid (f+p.gates.length) (t+p.gates.length) N
    (dl+p.gates.length) (dh+p.gates.length) (cl+p.gates.length) (ch+p.gates.length) width (size+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length)
    (by intro r c; simp [hc]) (by simp [ho]) (by simp [hm])
    (by omega) (by omega) (by omega) (by omega) (by omega) (by omega)
    (fun r c => shiftRefs_valid _ size _ (href r c)) (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
  have hsl : s.outputs.length = width+1 := (clearRowScalar_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2
  have hx := compileRows_valid (dl+(p.gates.length+s.gates.length)) (dh+(p.gates.length+s.gates.length))
    width (size+(p.gates.length+s.gates.length))
    (fun c r => shiftRefs (cells r c) (p.gates.length+s.gates.length))
    (by intro c r; simp [hc]) (by omega) (by omega)
    (fun c r => shiftRefs_valid _ size _ (href r c))
  have hxl : ∀ c, (x.outputs c).length = width := (clearRowX_lengths f t N dl dh cl ch width cells ones mi hc).2
  have hy := compileRows_valid (1+s.gates.length+x.gates.length) (0+s.gates.length+x.gates.length)
    width (size+(p.gates.length+s.gates.length+x.gates.length))
    (fun c r => shiftRefs (cells r c) (p.gates.length+s.gates.length+x.gates.length))
    (by intro c r; simp [hc]) (by omega) (by omega)
    (fun c r => shiftRefs_valid _ size _ (href r c))
  have hyl : ∀ c, (y.outputs c).length = width := (clearRowY_lengths f t N dl dh cl ch width cells ones mi hc).2
  have hkl : (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length)).length = width := by
    simp only [shiftRefs_length, List.length_take, hsl]; omega
  have hkr : ∀ i ∈ s.outputs.take width, i < size+(p.gates.length+s.gates.length) := by
    intro i hi
    have h := hs.2 i (List.mem_of_mem_take hi)
    simpa only [s, clearRowScalar, p, Nat.add_assoc] using h
  have hd := compileScaledRows_valid (f+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (t+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (size+(p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (shiftRefs (s.outputs.take width) (x.gates.length+y.gates.length))
    (shiftRefs mi (p.gates.length+s.gates.length+x.gates.length+y.gates.length))
    (fun c => shiftRefs (x.outputs c) y.gates.length) y.outputs
    (by intro c; simp only [shiftRefs_length, hxl, hkl]) (by intro c; rw [hkl]; exact hyl c)
    (by simp only [shiftRefs_length, hkl, hm]) (by omega) (by omega)
    (by simpa only [Nat.add_assoc] using shiftRefs_valid _ (size+(p.gates.length+s.gates.length)) (x.gates.length+y.gates.length) hkr)
    (shiftRefs_valid _ size _ hmod)
    (by
      intro c
      have hh : ∀ i ∈ x.outputs c, i < size+(p.gates.length+s.gates.length+x.gates.length) := by
        simpa only [x, clearRowX, p, s, Nat.add_assoc] using hx.2 c
      have shifted := shiftRefs_valid (x.outputs c) (size+(p.gates.length+s.gates.length+x.gates.length)) y.gates.length hh
      simpa only [Nat.add_assoc] using shifted)
    (by intro c; simpa only [y, clearRowY, p, s, x, Nat.add_assoc] using hy.2 c)
  let sincePivot := s.gates.length+x.gates.length+y.gates.length+d.gates.length
  let offset := p.gates.length+sincePivot
  have hu := compileGuardedStore_valid (dl+offset) (dh+offset) (1+sincePivot) (0+sincePivot) (2+sincePivot) (t+offset)
    width (size+offset) (fun r c => shiftRefs (cells r c) offset) d.outputs
    (by intro r c; simp only [shiftRefs_length, hc])
    (clearRowDifferences_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2
    (by omega) (by omega) (by dsimp only [offset, sincePivot]; omega)
    (by dsimp only [offset, sincePivot]; omega) (by dsimp only [offset, sincePivot]; omega) (by omega)
    (fun r c => shiftRefs_valid _ size _ (href r c))
    (by intro c; simpa only [d, clearRowDifferences, p, s, x, y, offset, sincePivot, Nat.add_assoc] using hd.2 c)
  constructor
  · simp only [compileClearRow, wellFormed_append, List.length_append]
    refine ⟨⟨⟨⟨⟨hp.1, hs.1⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
    · simpa only [clearRowX, Nat.add_assoc] using hx.1
    · simpa only [clearRowY, Nat.add_assoc] using hy.1
    · simpa only [clearRowDifferences, Nat.add_assoc] using hd.1
    · simpa only [clearRowOutput, offset, sincePivot, Nat.add_assoc] using hu.1
  · intro r i hi
    have h := hu.2 r i hi
    simpa only [compileClearRow, clearRowOutput, offset, sincePivot, List.length_append, Nat.add_assoc] using h

theorem compileClearRow_steps_le (f t N dl dh cl ch width : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    let g := (58*width*width+3*width)*Nat.size (N-2)+145*width*width+389*width+61
    (runCompiled (flattenRows (compileClearRow f t N dl dh cl ch width cells ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(16*width)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileClearRow f t N dl dh cl ch width cells ones mi)) wires
  rw [flattenRows_outputs_length _ _ (compileClearRow_lengths f t N dl dh cl ch width cells ones mi hc ho hm).2] at h
  simpa only [flattenRows, (compileClearRow_lengths f t N dl dh cl ch width cells ones mi hc ho hm).1] using h

/-! ### Four original-store row clears -/

section ClearStageCompilation

-- Keep the checked large component abstract while proving its composition.
attribute [local irreducible] compileClearRow

def boolWire (f t : ℕ) (b : Bool) : ℕ := if b then t else f

theorem boolWire_value (f t : ℕ) (b : Bool) (wires : List Bool)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true) :
    wires.getD (boolWire f t b) false = b := by
  cases b
  · exact hf
  · exact ht

theorem boolWire_valid (f t size : ℕ) (b : Bool) (hf : f < size) (ht : t < size) :
    boolWire f t b < size := by cases b <;> simp [boolWire, hf, ht]

structure CompiledRowBatch (n : ℕ) where
  gates : List Gate
  outputs : Fin n → Fin 4 → List ℕ

def compileRowClears (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) :
    {n : ℕ} → (Fin n → Fin 4) → CompiledRowBatch n
  | 0, _ => ⟨[], fun i => Fin.elim0 i⟩
  | n+1, labels =>
    let tail := compileRowClears f t N cl ch width cells ones mi (fun i : Fin n => labels i.succ)
    let head := compileClearRow (f+tail.gates.length) (t+tail.gates.length) N
      (boolWire f t (PrimeModularGates.fixedRowLo (labels 0))+tail.gates.length)
      (boolWire f t (PrimeModularGates.fixedRowHi (labels 0))+tail.gates.length)
      (cl+tail.gates.length) (ch+tail.gates.length) width
      (fun r c => shiftRefs (cells r c) tail.gates.length) (shiftRefs ones tail.gates.length) (shiftRefs mi tail.gates.length)
    ⟨tail.gates ++ head.gates, Fin.cases (fun c => head.outputs (storeIndex (labels 0) c))
      (fun i c => shiftRefs (tail.outputs i c) head.gates.length)⟩

theorem compileRowClears_lengths {n : ℕ} (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (labels : Fin n → Fin 4)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileRowClears f t N cl ch width cells ones mi labels).gates.length =
      ((58*width*width+3*width)*Nat.size (N-2)+145*width*width+389*width+61)*n ∧
    ∀ r c, ((compileRowClears f t N cl ch width cells ones mi labels).outputs r c).length = width := by
  induction n with
  | zero => simp [compileRowClears]
  | succ n ih =>
    let tail := compileRowClears f t N cl ch width cells ones mi (fun i : Fin n => labels i.succ)
    have ht := ih (fun i => labels i.succ)
    have hh := compileClearRow_lengths (f+tail.gates.length) (t+tail.gates.length) N
      (boolWire f t (PrimeModularGates.fixedRowLo (labels 0))+tail.gates.length)
      (boolWire f t (PrimeModularGates.fixedRowHi (labels 0))+tail.gates.length)
      (cl+tail.gates.length) (ch+tail.gates.length) width
      (fun r c => shiftRefs (cells r c) tail.gates.length) (shiftRefs ones tail.gates.length) (shiftRefs mi tail.gates.length)
      (by intro r c; simp [hc]) (by simp [ho]) (by simp [hm])
    constructor
    · simp only [compileRowClears, List.length_append]
      rw [hh.1, ht.1]
      ring
    · intro r c
      cases r using Fin.cases with
      | zero => exact hh.2 (storeIndex (labels 0) c)
      | succ r => simpa only [compileRowClears, Fin.cases_succ, shiftRefs_length] using ht.2 r c

theorem compileRowClears_value {n width : ℕ} (f t N cl ch : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (labels : Fin n → Fin 4) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r : Fin n) (c : Fin 4) :
    readOutputs (eval (compileRowClears f t N cl ch width refs ones mi labels).gates wires)
      ((compileRowClears f t N cl ch width refs ones mi labels).outputs r c) =
      ((PrimeModularGates.clearOneRowWordStore4 N (PrimeModularGates.fixedRowLo (labels r))
        (PrimeModularGates.fixedRowHi (labels r)) (wires.getD cl false) (wires.getD ch false) cells).value (labels r) c).val := by
  induction n with
  | zero => exact Fin.elim0 r
  | succ n ih =>
    cases r using Fin.cases with
    | zero =>
      let tail := compileRowClears f t N cl ch width refs ones mi (fun i : Fin n => labels i.succ)
      have h := compileClearRow_value (f+tail.gates.length) (t+tail.gates.length) N
        (boolWire f t (PrimeModularGates.fixedRowLo (labels 0))+tail.gates.length)
        (boolWire f t (PrimeModularGates.fixedRowHi (labels 0))+tail.gates.length)
        (cl+tail.gates.length) (ch+tail.gates.length)
        (fun r c => shiftRefs (refs r c) tail.gates.length) (shiftRefs ones tail.gates.length) (shiftRefs mi tail.gates.length)
        (eval tail.gates wires) cells (by intro r c; rw [read_shiftRefs]; exact hc r c)
        (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
        (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm) (labels 0) c
      simp only [eval_getD_old, boolWire_value f t _ wires hf ht] at h
      simp only [compileRowClears, eval_append, Fin.cases_zero]
      with_reducible exact h
    | succ r =>
      simp only [compileRowClears, eval_append, Fin.cases_succ]
      rw [read_shiftRefs]
      exact ih (fun i => labels i.succ) r

theorem compileRowClears_valid {n : ℕ} (f t N cl ch width size : ℕ)
    (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (labels : Fin n → Fin 4)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (hcl : cl < size) (hch : ch < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileRowClears f t N cl ch width cells ones mi labels).gates ∧
      ∀ r c, ∀ i ∈ (compileRowClears f t N cl ch width cells ones mi labels).outputs r c,
        i < size+(compileRowClears f t N cl ch width cells ones mi labels).gates.length := by
  induction n with
  | zero => exact ⟨trivial, fun r => Fin.elim0 r⟩
  | succ n ih =>
    let tail := compileRowClears f t N cl ch width cells ones mi (fun i : Fin n => labels i.succ)
    let head := compileClearRow (f+tail.gates.length) (t+tail.gates.length) N
      (boolWire f t (PrimeModularGates.fixedRowLo (labels 0))+tail.gates.length)
      (boolWire f t (PrimeModularGates.fixedRowHi (labels 0))+tail.gates.length)
      (cl+tail.gates.length) (ch+tail.gates.length) width
      (fun r c => shiftRefs (cells r c) tail.gates.length) (shiftRefs ones tail.gates.length) (shiftRefs mi tail.gates.length)
    have htail := ih (fun i => labels i.succ)
    have hlo := boolWire_valid f t size (PrimeModularGates.fixedRowLo (labels 0)) hf ht
    have hhi := boolWire_valid f t size (PrimeModularGates.fixedRowHi (labels 0)) hf ht
    have hhead := compileClearRow_valid (f+tail.gates.length) (t+tail.gates.length) N
      (boolWire f t (PrimeModularGates.fixedRowLo (labels 0))+tail.gates.length)
      (boolWire f t (PrimeModularGates.fixedRowHi (labels 0))+tail.gates.length)
      (cl+tail.gates.length) (ch+tail.gates.length) width (size+tail.gates.length)
      (fun r c => shiftRefs (cells r c) tail.gates.length) (shiftRefs ones tail.gates.length) (shiftRefs mi tail.gates.length)
      (by intro r c; simp [hc]) (by simp [ho]) (by simp [hm]) (by omega) (by omega)
      (by omega) (by omega) (by omega) (by omega)
      (fun r c => shiftRefs_valid _ size _ (href r c)) (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
    constructor
    · exact (wellFormed_append _ _ _).mpr ⟨htail.1, hhead.1⟩
    · intro r c
      cases r using Fin.cases with
      | zero =>
        intro i hi
        have h := hhead.2 (storeIndex (labels 0) c) i hi
        simpa only [compileRowClears, List.length_append, Nat.add_assoc] using h
      | succ r =>
        have h := shiftRefs_valid (tail.outputs r c) (size+tail.gates.length) head.gates.length (htail.2 r c)
        simpa only [compileRowClears, Fin.cases_succ, List.length_append, Nat.add_assoc] using h

def compilePivotZeroMask (lo hi empty truth : ℕ) : CompiledWord :=
  ⟨(compileDecode2 lo hi truth).gates ++
    [⟨.xor,empty+6,truth+6⟩,⟨.and,4,0⟩,⟨.and,4,1⟩,⟨.and,4,2⟩,⟨.and,4,3⟩], [3,2,1,0]⟩

@[simp] theorem compilePivotZeroMask_length (lo hi empty truth : ℕ) :
    (compilePivotZeroMask lo hi empty truth).gates.length = 11 := rfl

theorem compilePivotZeroMask_value (lo hi empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r : Fin 4) :
    (eval (compilePivotZeroMask lo hi empty truth).gates wires).getD (decoderOutput r) false =
      ((PrimeModularGates.decodeAddress2 (wires.getD lo false) (wires.getD hi false)).value r &&
        (wires.getD empty false ^^ true)) := by
  have ht' : wires[truth]?.getD false = true := ht
  fin_cases r <;> simp [compilePivotZeroMask, compileDecode2, decoderOutput, eval, evalGate, Op.apply,
    PrimeModularGates.decodeAddress2, PrimeModularGates.emitAnd, PrimeModularGates.emitXor, List.getD, ht']

theorem compilePivotZeroMask_selected (lo hi empty truth : ℕ) (wires : List Bool)
    (ht : wires.getD truth false = true) (r : Fin 4) :
    (eval (compilePivotZeroMask lo hi empty truth).gates wires).getD (decoderOutput r) false = true ↔
      r = PrimeModularGates.wordIndex2 (wires.getD lo false) (wires.getD hi false) ∧ wires.getD empty false = false := by
  rw [compilePivotZeroMask_value lo hi empty truth wires ht r]
  simp only [Bool.and_eq_true, PrimeModularGates.decodeAddress2_value, Bool.xor_true, Bool.not_eq_true', decide_eq_true_eq]

theorem compilePivotZeroMask_valid (lo hi empty truth size : ℕ)
    (hlo : lo < size) (hhi : hi < size) (he : empty < size) (ht : truth < size) :
    WellFormed size (compilePivotZeroMask lo hi empty truth).gates ∧
      ∀ r, decoderOutput r < size+11 := by
  have hd := (compileDecode2_valid lo hi truth size hlo hhi ht).1
  constructor
  · rw [compilePivotZeroMask, wellFormed_append]
    constructor
    · exact hd
    · simp [compileDecode2_length, WellFormed]
      omega
  · intro r; fin_cases r <;> simp [decoderOutput]

def clearStageRows (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRowBatch 4 :=
  let p := compilePivot f t cl ch cells
  compileRowClears (f+p.gates.length) (t+p.gates.length) N (cl+p.gates.length) (ch+p.gates.length) width
    (fun r c => shiftRefs (cells r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length) id

def clearStageMask (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let p := compilePivot f t cl ch cells
  let rows := clearStageRows f t N cl ch width cells ones mi
  compilePivotZeroMask (1+rows.gates.length) (0+rows.gates.length) (2+rows.gates.length)
    (t+p.gates.length+rows.gates.length)

def clearStageOutput (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 16 :=
  let p := compilePivot f t cl ch cells
  let rows := clearStageRows f t N cl ch width cells ones mi
  let mask := clearStageMask f t N cl ch width cells ones mi
  compileMuxRows (fun i : Fin 16 => decoderOutput (storeRow i))
    (fun _ => List.replicate width (f+p.gates.length+rows.gates.length+mask.gates.length))
    (fun i => shiftRefs (rows.outputs (storeRow i) (storeCol i)) mask.gates.length)

def compileClearStage (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 16 :=
  let p := compilePivot f t cl ch cells
  let rows := clearStageRows f t N cl ch width cells ones mi
  let mask := clearStageMask f t N cl ch width cells ones mi
  let output := clearStageOutput f t N cl ch width cells ones mi
  ⟨p.gates ++ rows.gates ++ mask.gates ++ output.gates, output.outputs⟩

theorem clearStageRows_lengths (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (clearStageRows f t N cl ch width cells ones mi).gates.length =
      ((58*width*width+3*width)*Nat.size (N-2)+145*width*width+389*width+61)*4 ∧
    ∀ r c, ((clearStageRows f t N cl ch width cells ones mi).outputs r c).length = width := by
  let p := compilePivot f t cl ch cells
  have h := compileRowClears_lengths (f+p.gates.length) (t+p.gates.length) N (cl+p.gates.length) (ch+p.gates.length) width
    (fun r c => shiftRefs (cells r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length) (id : Fin 4 → Fin 4)
    (by intro r c; simp [hc]) (by simp [ho]) (by simp [hm])
  simp only [clearStageRows]
  with_reducible exact h

theorem clearStageOutput_lengths (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (clearStageOutput f t N cl ch width cells ones mi).gates.length = 48*width ∧
      ∀ i, ((clearStageOutput f t N cl ch width cells ones mi).outputs i).length = width := by
  let p := compilePivot f t cl ch cells
  let rows := clearStageRows f t N cl ch width cells ones mi
  let mask := clearStageMask f t N cl ch width cells ones mi
  have h := compileMuxRows_lengths (fun i : Fin 16 => decoderOutput (storeRow i))
    (fun _ => List.replicate width (f+p.gates.length+rows.gates.length+mask.gates.length))
    (fun i => shiftRefs (rows.outputs (storeRow i) (storeCol i)) mask.gates.length) width
    (by intro i; simp) (by intro i; simpa only [shiftRefs_length] using (clearStageRows_lengths f t N cl ch width cells ones mi hc ho hm).2 _ _)
  simp only [clearStageOutput]
  have hmul : 3*width*16 = 48*width := by ring
  rw [hmul] at h
  with_reducible exact h

theorem compileClearStage_lengths (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileClearStage f t N cl ch width cells ones mi).gates.length =
      4*((58*width*width+3*width)*Nat.size (N-2))+580*width*width+1644*width+271 ∧
    ∀ i, ((compileClearStage f t N cl ch width cells ones mi).outputs i).length = width := by
  constructor
  · simp only [compileClearStage, List.length_append, compilePivot_length f t cl ch width cells hc,
      (clearStageRows_lengths f t N cl ch width cells ones mi hc ho hm).1,
      clearStageMask, compilePivotZeroMask_length,
      (clearStageOutput_lengths f t N cl ch width cells ones mi hc ho hm).1]
    ring
  · exact (clearStageOutput_lengths f t N cl ch width cells ones mi hc ho hm).2

theorem compileClearStage_value {width : ℕ} (f t N cl ch : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r c : Fin 4) :
    readOutputs (eval (compileClearStage f t N cl ch width refs ones mi).gates wires)
      ((compileClearStage f t N cl ch width refs ones mi).outputs (storeIndex r c)) =
      ((PrimeModularGates.clearStageWordStore4 N (wires.getD cl false) (wires.getD ch false) cells).value r c).val := by
  let p := compilePivot f t cl ch refs
  let rows := clearStageRows f t N cl ch width refs ones mi
  let mask := clearStageMask f t N cl ch width refs ones mi
  let wp := eval p.gates wires
  let wr := eval rows.gates wp
  let wm := eval mask.gates wr
  let a := (PrimeModularGates.pivotAddressWordStore4 (wires.getD cl false) (wires.getD ch false) cells).value
  let rv := fun r c => (PrimeModularGates.clearOneRowWordStore4 N (PrimeModularGates.fixedRowLo r)
    (PrimeModularGates.fixedRowHi r) (wires.getD cl false) (wires.getD ch false) cells).value r c
  have hlen : ∀ r c, (refs r c).length = width := by
    intro r c
    simpa only [readOutputs, List.length_map, (cells r c).property] using congrArg List.length (hc r c)
  have hol : ones.length = width := by
    simpa only [readOutputs, List.length_map, (PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs, List.length_map, (PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hp := compilePivot_matches_pivotAddressWordStore4 f t cl ch refs wires cells hc hf ht
  have hpl : wp.getD 1 false = a.1.1 := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hp
  have hph : wp.getD 0 false = a.1.2 := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hp
  have hpe : wp.getD 2 false = a.2 := congrArg (fun p : (Bool × Bool) × Bool => p.2) hp
  have hr (r c : Fin 4) : readOutputs wr (rows.outputs r c) = (rv r c).val := by
    have h := compileRowClears_value (f+p.gates.length) (t+p.gates.length) N (cl+p.gates.length) (ch+p.gates.length)
      (fun r c => shiftRefs (refs r c) p.gates.length) (shiftRefs ones p.gates.length) (shiftRefs mi p.gates.length) id wp cells
      (by intro r c; rw [read_shiftRefs]; exact hc r c)
      (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
      (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm) r c
    simp only [wp, eval_getD_old, id_eq] at h
    simp only [wr, rows, clearStageRows]
    with_reducible exact h
  have ht' : wr.getD (t+p.gates.length+rows.gates.length) false = true := by
    rw [eval_getD_old, eval_getD_old]; exact ht
  have hmask : wm.getD (decoderOutput r) false = true ↔ r = PrimeModularGates.wordIndex2 a.1.1 a.1.2 ∧ a.2 = false := by
    have h := compilePivotZeroMask_selected (1+rows.gates.length) (0+rows.gates.length) (2+rows.gates.length)
      (t+p.gates.length+rows.gates.length) wr ht' r
    rw [eval_getD_old, eval_getD_old, eval_getD_old, hpl, hph, hpe] at h
    exact h
  have hfalse : wm.getD (f+p.gates.length+rows.gates.length+mask.gates.length) false = false := by
    rw [eval_getD_old, eval_getD_old, eval_getD_old]; exact hf
  have h := compileMuxRows_value (fun i : Fin 16 => decoderOutput (storeRow i))
    (fun _ => List.replicate width (f+p.gates.length+rows.gates.length+mask.gates.length))
    (fun i => shiftRefs (rows.outputs (storeRow i) (storeCol i)) mask.gates.length) wm
    (by intro i; simp only [List.length_replicate, shiftRefs_length]; exact (clearStageRows_lengths f t N cl ch width refs ones mi hlen hol hml).2 _ _ |>.symm)
    (storeIndex r c)
  simp only [storeRow_index, storeCol_index, hmask] at h
  have hpres := read_shiftRefs mask.gates wr (rows.outputs r c)
  rw [hpres, hr] at h
  have hz : readOutputs wm (List.replicate width (f+p.gates.length+rows.gates.length+mask.gates.length)) =
      (PrimeModularGates.ofNatWord width 0).val := by
    simp only [readOutputs, List.map_replicate, hfalse, PrimeModularGates.ofNatWord, encode_zero_replicate]
  rw [hz] at h
  simp only [compileClearStage, clearStageOutput, eval_append]
  rw [PrimeModularGates.clearStageWordStore4_word]
  simp only [a, rv] at h
  split_ifs at h ⊢ with he <;> with_reducible exact h

theorem compileClearStage_valid (f t N cl ch width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (hcl : cl < size) (hch : ch < size)
    (href : ∀ r c, ∀ i ∈ cells r c, i < size) (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileClearStage f t N cl ch width cells ones mi).gates ∧
      ∀ r, ∀ i ∈ (compileClearStage f t N cl ch width cells ones mi).outputs r,
        i < size+(compileClearStage f t N cl ch width cells ones mi).gates.length := by
  let p := compilePivot f t cl ch cells
  let rows := clearStageRows f t N cl ch width cells ones mi
  let mask := clearStageMask f t N cl ch width cells ones mi
  have hp := compilePivot_valid f t cl ch width size cells hc hf ht hcl hch href
  have hpl : p.gates.length = 40*width+16 := compilePivot_length f t cl ch width cells hc
  have hr := compileRowClears_valid (f+p.gates.length) (t+p.gates.length) N (cl+p.gates.length) (ch+p.gates.length)
    width (size+p.gates.length) (fun r c => shiftRefs (cells r c) p.gates.length) (shiftRefs ones p.gates.length)
    (shiftRefs mi p.gates.length) (id : Fin 4 → Fin 4)
    (by intro r c; simp [hc]) (by simp [ho]) (by simp [hm]) (by omega) (by omega) (by omega) (by omega)
    (fun r c => shiftRefs_valid _ size _ (href r c)) (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
  have hmask := compilePivotZeroMask_valid (1+rows.gates.length) (0+rows.gates.length) (2+rows.gates.length)
    (t+p.gates.length+rows.gates.length) (size+p.gates.length+rows.gates.length) (by omega) (by omega) (by omega) (by omega)
  have hml : mask.gates.length = 11 := rfl
  have hout := compileMuxRows_valid (fun i : Fin 16 => decoderOutput (storeRow i))
    (fun _ => List.replicate width (f+p.gates.length+rows.gates.length+mask.gates.length))
    (fun i => shiftRefs (rows.outputs (storeRow i) (storeCol i)) mask.gates.length)
    (size+p.gates.length+rows.gates.length+mask.gates.length)
    (by intro i; simp only [List.length_replicate, shiftRefs_length]; exact ((clearStageRows_lengths f t N cl ch width cells ones mi hc ho hm).2 _ _).symm)
    (by intro i; simpa only [hml] using hmask.2 (storeRow i))
    (by intro r i hi; simp only [List.mem_replicate] at hi; rcases hi with ⟨_, rfl⟩; omega)
    (by
      intro i
      have hh : ∀ j ∈ rows.outputs (storeRow i) (storeCol i), j < size+p.gates.length+rows.gates.length := by
        simpa only [rows, clearStageRows, p] using hr.2 (storeRow i) (storeCol i)
      exact shiftRefs_valid _ _ _ hh)
  constructor
  · simp only [compileClearStage, wellFormed_append, List.length_append]
    refine ⟨⟨⟨hp.1, hr.1⟩, ?_⟩, ?_⟩
    · simpa only [clearStageMask, Nat.add_assoc] using hmask.1
    · simp only [clearStageOutput, Nat.add_assoc]
      simp only [Nat.add_assoc] at hout
      with_reducible exact hout.1
  · intro r i hi
    have h := hout.2 r i hi
    simp only [compileClearStage, clearStageOutput, List.length_append, Nat.add_assoc]
    simp only [Nat.add_assoc] at h
    with_reducible exact h

theorem compileClearStage_steps_le (f t N cl ch width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width)
    (ho : ones.length = width) (hm : mi.length = width) :
    let g := 4*((58*width*width+3*width)*Nat.size (N-2))+580*width*width+1644*width+271
    (runCompiled (flattenRows (compileClearStage f t N cl ch width cells ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(16*width)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileClearStage f t N cl ch width cells ones mi)) wires
  rw [flattenRows_outputs_length _ _ (compileClearStage_lengths f t N cl ch width cells ones mi hc ho hm).2] at h
  simpa only [flattenRows, (compileClearStage_lengths f t N cl ch width cells ones mi hc ho hm).1] using h

theorem compileClearStage_field {width N : ℕ} [NeZero N] [Fact N.Prime] (f t cl ch : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) (r c : Fin 4) :
    (PrimeModularGates.decode (readOutputs (eval (compileClearStage f t N cl ch width refs ones mi).gates wires)
      ((compileClearStage f t N cl ch width refs ones mi).outputs (storeIndex r c))) : ZMod N) =
      PrimeHowell.clearStage (fun r c => PrimeModularGates.wordValueMod N (cells r c))
        (PrimeModularGates.wordIndex2 (wires.getD cl false) (wires.getD ch false)) r c := by
  rw [compileClearStage_value f t N cl ch refs ones mi wires cells hc hf ht ho hm r c]
  exact PrimeModularGates.clearStageWordStore4_value _ _ cells hCapacity hReduced r c

end ClearStageCompilation

section TwoStageCompilation

attribute [local irreducible] compileClearStage

/-- Column one consumes the actual output references of the column-zero circuit. -/
def secondClearStage (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 16 :=
  let first := compileClearStage f t N f f width cells ones mi
  let intermediate := List.Vector.ofFn first.outputs
  compileClearStage (f+first.gates.length) (t+first.gates.length) N
    (t+first.gates.length) (f+first.gates.length) width
    (fun r c => intermediate.get (storeIndex r c))
    (shiftRefs ones first.gates.length) (shiftRefs mi first.gates.length)

/-- Sequential clearing of columns zero and one. No intermediate store is supplied as an oracle. -/
def compileTwoStage (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledRows 16 :=
  let first := compileClearStage f t N f f width cells ones mi
  let second := secondClearStage f t N width cells ones mi
  ⟨first.gates ++ second.gates, second.outputs⟩

theorem secondClearStage_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (secondClearStage f t N width cells ones mi).gates.length =
      4*((58*width*width+3*width)*Nat.size (N-2))+580*width*width+1644*width+271 ∧
    ∀ i, ((secondClearStage f t N width cells ones mi).outputs i).length = width := by
  have h := compileClearStage_lengths f t N f f width cells ones mi hc ho hm
  simp only [secondClearStage, List.Vector.get_ofFn]
  exact compileClearStage_lengths _ _ N _ _ width _ _ _ (fun r c => h.2 (storeIndex r c))
    (by simpa only [shiftRefs_length] using ho) (by simpa only [shiftRefs_length] using hm)

theorem compileTwoStage_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileTwoStage f t N width cells ones mi).gates.length =
      8*((58*width*width+3*width)*Nat.size (N-2))+1160*width*width+3288*width+542 ∧
    ∀ i, ((compileTwoStage f t N width cells ones mi).outputs i).length = width := by
  constructor
  · simp only [compileTwoStage, List.length_append,
      (compileClearStage_lengths f t N f f width cells ones mi hc ho hm).1,
      (secondClearStage_lengths f t N width cells ones mi hc ho hm).1]
    ring
  · exact (secondClearStage_lengths f t N width cells ones mi hc ho hm).2

theorem compileTwoStage_value {width : ℕ} (f t N : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) (r c : Fin 4) :
    readOutputs (eval (compileTwoStage f t N width refs ones mi).gates wires)
      ((compileTwoStage f t N width refs ones mi).outputs (storeIndex r c)) =
      ((PrimeModularGates.twoStageWordStore4 N cells).value r c).val := by
  let first := compileClearStage f t N f f width refs ones mi
  let next := (PrimeModularGates.clearStageWordStore4 N false false cells).value
  have hfirst (r c : Fin 4) : readOutputs (eval first.gates wires) (first.outputs (storeIndex r c)) = (next r c).val := by
    have h := compileClearStage_value f t N f f refs ones mi wires cells hc hf ht ho hm r c
    simpa only [hf] using h
  have h := compileClearStage_value (f+first.gates.length) (t+first.gates.length) N
    (t+first.gates.length) (f+first.gates.length) (fun r c => first.outputs (storeIndex r c))
    (shiftRefs ones first.gates.length) (shiftRefs mi first.gates.length) (eval first.gates wires) next hfirst
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm) r c
  simp only [eval_getD_old, hf, ht] at h
  simp only [compileTwoStage, secondClearStage, List.Vector.get_ofFn, eval_append, PrimeModularGates.twoStageWordStore4]
  exact h

theorem compileTwoStage_valid (f t N width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (href : ∀ r c, ∀ i ∈ cells r c, i < size)
    (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileTwoStage f t N width cells ones mi).gates ∧
      ∀ r, ∀ i ∈ (compileTwoStage f t N width cells ones mi).outputs r,
        i < size+(compileTwoStage f t N width cells ones mi).gates.length := by
  let first := compileClearStage f t N f f width cells ones mi
  have hfirst := compileClearStage_valid f t N f f width size cells ones mi hc ho hm hf ht hf hf href hone hmod
  have hlen := (compileClearStage_lengths f t N f f width cells ones mi hc ho hm).2
  have hsecond := compileClearStage_valid (f+first.gates.length) (t+first.gates.length) N
    (t+first.gates.length) (f+first.gates.length) width (size+first.gates.length)
    (fun r c => first.outputs (storeIndex r c)) (shiftRefs ones first.gates.length) (shiftRefs mi first.gates.length)
    (fun r c => hlen (storeIndex r c)) (by simpa only [shiftRefs_length] using ho)
    (by simpa only [shiftRefs_length] using hm) (by omega) (by omega) (by omega) (by omega)
    (fun r c => hfirst.2 (storeIndex r c)) (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
  constructor
  · simp only [compileTwoStage, secondClearStage, List.Vector.get_ofFn, wellFormed_append]
    exact ⟨hfirst.1, hsecond.1⟩
  · intro r i hi
    simp only [compileTwoStage, secondClearStage, List.Vector.get_ofFn] at hi
    have h := hsecond.2 r i hi
    simpa only [compileTwoStage, secondClearStage, List.Vector.get_ofFn, List.length_append, Nat.add_assoc] using h

theorem compileTwoStage_steps_le (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width)
    (ho : ones.length = width) (hm : mi.length = width) :
    let g := 8*((58*width*width+3*width)*Nat.size (N-2))+1160*width*width+3288*width+542
    (runCompiled (flattenRows (compileTwoStage f t N width cells ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(16*width)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileTwoStage f t N width cells ones mi)) wires
  rw [flattenRows_outputs_length _ _ (compileTwoStage_lengths f t N width cells ones mi hc ho hm).2] at h
  simpa only [flattenRows, (compileTwoStage_lengths f t N width cells ones mi hc ho hm).1] using h

theorem compileTwoStage_field {width N : ℕ} [NeZero N] [Fact N.Prime] (f t : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) (r c : Fin 4) :
    (PrimeModularGates.decode (readOutputs (eval (compileTwoStage f t N width refs ones mi).gates wires)
      ((compileTwoStage f t N width refs ones mi).outputs (storeIndex r c))) : ZMod N) =
      PrimeHowell.twoStage (fun r c => PrimeModularGates.wordValueMod N (cells r c)) r c := by
  rw [compileTwoStage_value f t N refs ones mi wires cells hc hf ht ho hm r c]
  exact congrFun (congrFun (PrimeModularGates.twoStageWordStore4_value cells hCapacity hReduced) r) c

end TwoStageCompilation

section RecoveryCompilation

/-- Read the numerator coordinate from the selected row. -/
def recoveryX (f t : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let p := compilePivot f t t t cells
  compileReadStore 1 0 (f+p.gates.length) (t+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length)

def recoveryY (f t : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) : CompiledWord :=
  let p := compilePivot f t t t cells
  let x := recoveryX f t cells
  compileReadStore (1+x.gates.length) (0+x.gates.length) (t+p.gates.length+x.gates.length)
    (t+p.gates.length+x.gates.length) (fun r c => shiftRefs (cells r c) (p.gates.length+x.gates.length))

def recoveryNeg (f t width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (mi : List ℕ) : CompiledWord :=
  let p := compilePivot f t t t cells
  let x := recoveryX f t cells
  let y := recoveryY f t cells
  let offset := p.gates.length+x.gates.length+y.gates.length
  compileModSub (f+offset) (t+offset) (List.replicate width (f+offset))
    (shiftRefs x.outputs y.gates.length) (shiftRefs mi offset)

/-- The scalar core also retains the missing-pivot flag. -/
def recoveryQuotient (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let p := compilePivot f t t t cells
  let x := recoveryX f t cells
  let y := recoveryY f t cells
  let neg := recoveryNeg f t width cells mi
  let offset := p.gates.length+x.gates.length+y.gates.length+neg.gates.length
  compileScalarCore (f+offset) (t+offset) N (2+x.gates.length+y.gates.length+neg.gates.length)
    (shiftRefs y.outputs neg.gates.length) neg.outputs (shiftRefs ones offset) (shiftRefs mi offset)

/-- Recover a scalar from already-cleared rows, returning word bits then the empty flag. -/
def compileRecovery (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let p := compilePivot f t t t cells
  let x := recoveryX f t cells
  let y := recoveryY f t cells
  let neg := recoveryNeg f t width cells mi
  let q := recoveryQuotient f t N width cells ones mi
  ⟨p.gates ++ x.gates ++ y.gates ++ neg.gates ++ q.gates, q.outputs⟩

theorem recoveryX_lengths (f t width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (recoveryX f t cells).gates.length = 45*width ∧ (recoveryX f t cells).outputs.length = width :=
  compileReadStore_lengths _ _ _ _ width _ (by intro r c; simpa only [shiftRefs_length] using hc r c)

theorem recoveryY_lengths (f t width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (hc : ∀ r c, (cells r c).length = width) :
    (recoveryY f t cells).gates.length = 45*width ∧ (recoveryY f t cells).outputs.length = width :=
  compileReadStore_lengths _ _ _ _ width _ (by intro r c; simpa only [shiftRefs_length] using hc r c)

theorem recoveryNeg_lengths (f t width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (hm : mi.length = width) :
    (recoveryNeg f t width cells mi).gates.length = 24*width+1 ∧
      (recoveryNeg f t width cells mi).outputs.length = width := by
  have hx := (recoveryX_lengths f t width cells hc).2
  simp only [recoveryNeg]
  constructor
  · rw [compileModSub_length _ _ _ _ _ (by simp only [shiftRefs_length, List.length_replicate, hx])
      (by simp only [shiftRefs_length, List.length_replicate, hm]), List.length_replicate]
  · rw [compileModSub_outputs_length _ _ _ _ _ (by simp only [shiftRefs_length, List.length_replicate, hx])
      (by simp only [shiftRefs_length, List.length_replicate, hm]), List.length_replicate]

theorem recoveryQuotient_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (recoveryQuotient f t N width cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+29*width*width+3*width ∧
    (recoveryQuotient f t N width cells ones mi).outputs.length = width+1 := by
  have hy := (recoveryY_lengths f t width cells hc).2
  have hn := (recoveryNeg_lengths f t width cells mi hc hm).2
  let offset := (compilePivot f t t t cells).gates.length+(recoveryX f t cells).gates.length+
    (recoveryY f t cells).gates.length+(recoveryNeg f t width cells mi).gates.length
  have h := compileScalarCore_lengths (f+offset) (t+offset) N
    (2+(recoveryX f t cells).gates.length+(recoveryY f t cells).gates.length+(recoveryNeg f t width cells mi).gates.length)
    (shiftRefs (recoveryY f t cells).outputs (recoveryNeg f t width cells mi).gates.length)
    (recoveryNeg f t width cells mi).outputs
    (shiftRefs ones ((compilePivot f t t t cells).gates.length+(recoveryX f t cells).gates.length+
      (recoveryY f t cells).gates.length+(recoveryNeg f t width cells mi).gates.length))
    (shiftRefs mi ((compilePivot f t t t cells).gates.length+(recoveryX f t cells).gates.length+
      (recoveryY f t cells).gates.length+(recoveryNeg f t width cells mi).gates.length))
    (by simp only [shiftRefs_length, hy, hn]) (by simp only [shiftRefs_length, hy, ho])
    (by simp only [shiftRefs_length, hy, hm])
  simpa only [recoveryQuotient, shiftRefs_length, hy] using h

theorem compileRecovery_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileRecovery f t N width cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+29*width*width+157*width+17 ∧
    (compileRecovery f t N width cells ones mi).outputs.length = width+1 := by
  constructor
  · simp only [compileRecovery, List.length_append, compilePivot_length f t t t width cells hc,
      (recoveryX_lengths f t width cells hc).1, (recoveryY_lengths f t width cells hc).1,
      (recoveryNeg_lengths f t width cells mi hc hm).1, (recoveryQuotient_lengths f t N width cells ones mi hc ho hm).1]
    ring
  · exact (recoveryQuotient_lengths f t N width cells ones mi hc ho hm).2

theorem compileRecovery_value {width : ℕ} (f t N : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileRecovery f t N width refs ones mi) wires).value =
      (PrimeModularGates.recoverWordStore4 N cells).value.1.val ++
        [(PrimeModularGates.recoverWordStore4 N cells).value.2] := by
  let p := compilePivot f t t t refs
  let x := recoveryX f t refs
  let y := recoveryY f t refs
  let neg := recoveryNeg f t width refs mi
  let wp := eval p.gates wires
  let wx := eval x.gates wp
  let wy := eval y.gates wx
  let wn := eval neg.gates wy
  let a := (PrimeModularGates.pivotAddressWordStore4 true true cells).value
  let xv := (PrimeModularGates.readWordStore4 a.1.1 a.1.2 false true cells).value
  let yv := (PrimeModularGates.readWordStore4 a.1.1 a.1.2 true true cells).value
  let nv := (PrimeModularGates.modSubWord N (PrimeModularGates.ofNatWord width 0) xv).value
  have hp := compilePivot_matches_pivotAddressWordStore4 f t t t refs wires cells hc hf ht
  simp only [ht] at hp
  have hpl : wp.getD 1 false = a.1.1 := congrArg (fun p : (Bool × Bool) × Bool => p.1.1) hp
  have hph : wp.getD 0 false = a.1.2 := congrArg (fun p : (Bool × Bool) × Bool => p.1.2) hp
  have hpe : wp.getD 2 false = a.2 := congrArg (fun p : (Bool × Bool) × Bool => p.2) hp
  have hx : readOutputs wx x.outputs = xv.val := by
    have h := compileReadStore_matches_readWordStore4 1 0 (f+p.gates.length) (t+p.gates.length)
      (fun r c => shiftRefs (refs r c) p.gates.length) wp cells (by intro r c; rw [read_shiftRefs]; exact hc r c)
    rw [runCompiled_value] at h
    simp only [wp, eval_getD_old, hf, ht, hpl, hph] at h
    simp only [wx, x, recoveryX, xv]
    with_reducible exact h
  have hy : readOutputs wy y.outputs = yv.val := by
    have h := compileReadStore_matches_readWordStore4 (1+x.gates.length) (0+x.gates.length)
      (t+p.gates.length+x.gates.length) (t+p.gates.length+x.gates.length)
      (fun r c => shiftRefs (refs r c) (p.gates.length+x.gates.length)) wx cells
      (by intro r c; rw [read_shiftRefs_two]; exact hc r c)
    rw [runCompiled_value] at h
    simp only [wx, wp, eval_getD_old, ht, hpl, hph] at h
    simp only [wy, y, recoveryY, yv]
    with_reducible exact h
  have hn : readOutputs wn neg.outputs = nv.val := by
    have hfalse : wy.getD (f+(p.gates.length+x.gates.length+y.gates.length)) false = false := by
      simp only [wy, wx, wp, ← Nat.add_assoc, eval_getD_old, hf]
    have htrue : wy.getD (t+(p.gates.length+x.gates.length+y.gates.length)) false = true := by
      simp only [wy, wx, wp, ← Nat.add_assoc, eval_getD_old, ht]
    have hzero : readOutputs wy (List.replicate width (f+(p.gates.length+x.gates.length+y.gates.length))) =
        (PrimeModularGates.ofNatWord width 0).val := by
      simp only [readOutputs, List.map_replicate, hfalse, PrimeModularGates.ofNatWord, encode_zero_replicate]
    have hmod : readOutputs wy (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length)) =
        (PrimeModularGates.ofNatWord width N).val := by
      simp only [readOutputs, shiftRefs, List.map_map, Function.comp_def, wy, wx, wp, ← Nat.add_assoc, eval_getD_old]
      exact hm
    have h := compileModSub_matches_modSubWord (f+(p.gates.length+x.gates.length+y.gates.length))
      (t+(p.gates.length+x.gates.length+y.gates.length)) N
      (List.replicate width (f+(p.gates.length+x.gates.length+y.gates.length)))
      (shiftRefs x.outputs y.gates.length) (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length)) wy
      (PrimeModularGates.ofNatWord width 0) xv hfalse htrue hzero
      (by rw [read_shiftRefs]; exact hx) hmod
    rw [runCompiled_value] at h
    exact h
  have hfalse : wn.getD (f+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) false = false := by
    simp only [wn, wy, wx, wp, ← Nat.add_assoc, eval_getD_old, hf]
  have htrue : wn.getD (t+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) false = true := by
    simp only [wn, wy, wx, wp, ← Nat.add_assoc, eval_getD_old, ht]
  have hone : readOutputs wn (shiftRefs ones (p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) =
      (PrimeModularGates.ofNatWord width 1).val := by
    simp only [readOutputs, shiftRefs, List.map_map, Function.comp_def, wn, wy, wx, wp, ← Nat.add_assoc, eval_getD_old]
    exact ho
  have hmod : readOutputs wn (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) =
      (PrimeModularGates.ofNatWord width N).val := by
    simp only [readOutputs, shiftRefs, List.map_map, Function.comp_def, wn, wy, wx, wp, ← Nat.add_assoc, eval_getD_old]
    exact hm
  have h := compileScalarCore_value (f+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length))
    (t+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) N
    (2+x.gates.length+y.gates.length+neg.gates.length) (shiftRefs y.outputs neg.gates.length)
    neg.outputs (shiftRefs ones (p.gates.length+x.gates.length+y.gates.length+neg.gates.length))
    (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) wn yv nv
    hfalse htrue (by rw [read_shiftRefs]; exact hy) hn hone hmod
  rw [runCompiled_value] at h ⊢
  simp only [wn, wy, wx, eval_getD_old, hpe] at h
  simp only [compileRecovery, eval_append, PrimeModularGates.recoverWordStore4]
  exact h

theorem compileRecovery_valid (f t N width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (href : ∀ r c, ∀ i ∈ cells r c, i < size)
    (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileRecovery f t N width cells ones mi).gates ∧
      ∀ i ∈ (compileRecovery f t N width cells ones mi).outputs,
        i < size+(compileRecovery f t N width cells ones mi).gates.length := by
  let p := compilePivot f t t t cells
  let x := recoveryX f t cells
  let y := recoveryY f t cells
  let neg := recoveryNeg f t width cells mi
  have hp := compilePivot_valid f t t t width size cells hc hf ht ht ht href
  have hpl : p.gates.length = 40*width+16 := compilePivot_length f t t t width cells hc
  have hxl : x.outputs.length = width := (recoveryX_lengths f t width cells hc).2
  have hyl : y.outputs.length = width := (recoveryY_lengths f t width cells hc).2
  have hnl : neg.outputs.length = width := (recoveryNeg_lengths f t width cells mi hc hm).2
  have hx := compileReadStore_valid 1 0 (f+p.gates.length) (t+p.gates.length) width (size+p.gates.length)
    (fun r c => shiftRefs (cells r c) p.gates.length) (by intro r c; simp only [shiftRefs_length, hc])
    (by omega) (by omega) (by omega) (by omega) (fun r c => shiftRefs_valid _ size _ (href r c))
  have hy := compileReadStore_valid (1+x.gates.length) (0+x.gates.length)
    (t+p.gates.length+x.gates.length) (t+p.gates.length+x.gates.length) width (size+p.gates.length+x.gates.length)
    (fun r c => shiftRefs (cells r c) (p.gates.length+x.gates.length))
    (by intro r c; simp only [shiftRefs_length, hc]) (by omega) (by omega) (by omega) (by omega)
    (by intro r c; simpa only [Nat.add_assoc] using shiftRefs_valid (cells r c) size (p.gates.length+x.gates.length) (href r c))
  have hn := compileModSub_valid (f+(p.gates.length+x.gates.length+y.gates.length))
    (t+(p.gates.length+x.gates.length+y.gates.length)) (size+p.gates.length+x.gates.length+y.gates.length)
    (List.replicate width (f+(p.gates.length+x.gates.length+y.gates.length)))
    (shiftRefs x.outputs y.gates.length) (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length))
    (by simp only [shiftRefs_length, List.length_replicate, hxl])
    (by simp only [shiftRefs_length, List.length_replicate, hm]) (by omega) (by omega)
    (by intro i hi; simp only [List.mem_replicate] at hi; rcases hi with ⟨_, rfl⟩; omega)
    (shiftRefs_valid _ (size+p.gates.length+x.gates.length) _ hx.2)
    (by simpa only [Nat.add_assoc] using shiftRefs_valid mi size (p.gates.length+x.gates.length+y.gates.length) hmod)
  have hq := compileScalarCore_valid (f+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length))
    (t+(p.gates.length+x.gates.length+y.gates.length+neg.gates.length)) N
    (2+x.gates.length+y.gates.length+neg.gates.length) (size+p.gates.length+x.gates.length+y.gates.length+neg.gates.length)
    (shiftRefs y.outputs neg.gates.length) neg.outputs
    (shiftRefs ones (p.gates.length+x.gates.length+y.gates.length+neg.gates.length))
    (shiftRefs mi (p.gates.length+x.gates.length+y.gates.length+neg.gates.length))
    (by simp only [shiftRefs_length, hyl, hnl]) (by simp only [shiftRefs_length, hyl, ho])
    (by simp only [shiftRefs_length, hyl, hm]) (by omega) (by omega) (by omega)
    (shiftRefs_valid _ (size+p.gates.length+x.gates.length+y.gates.length) _ hy.2) hn.2
    (by simpa only [Nat.add_assoc] using shiftRefs_valid ones size (p.gates.length+x.gates.length+y.gates.length+neg.gates.length) hone)
    (by simpa only [Nat.add_assoc] using shiftRefs_valid mi size (p.gates.length+x.gates.length+y.gates.length+neg.gates.length) hmod)
  constructor
  · simp only [compileRecovery, wellFormed_append, List.length_append]
    refine ⟨⟨⟨⟨hp.1, hx.1⟩, ?_⟩, ?_⟩, ?_⟩
    · simpa only [recoveryY, Nat.add_assoc] using hy.1
    · simpa only [recoveryNeg, Nat.add_assoc] using hn.1
    · simpa only [recoveryQuotient, Nat.add_assoc] using hq.1
  · intro i hi
    have h := hq.2 i hi
    simpa only [compileRecovery, recoveryQuotient, List.length_append, Nat.add_assoc] using h

theorem compileRecovery_steps_le (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width)
    (ho : ones.length = width) (hm : mi.length = width) :
    let g := (58*width*width+3*width)*Nat.size (N-2)+29*width*width+157*width+17
    (runCompiled (compileRecovery f t N width cells ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(width+1)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileRecovery f t N width cells ones mi) wires
  rw [(compileRecovery_lengths f t N width cells ones mi hc ho hm).1,
    (compileRecovery_lengths f t N width cells ones mi hc ho hm).2] at h
  exact h

/-- Specification-side interpretation; no executable conversion cost is claimed. -/
def decodeRecoveryBits (width N : ℕ) (bits : List Bool) : Option (ZMod N) :=
  if bits.getD width false then none else some (PrimeModularGates.decode (bits.take width) : ZMod N)

theorem decodeRecoveryBits_word {width N : ℕ} (value : PrimeModularGates.Word width × Bool) :
    decodeRecoveryBits width N (value.1.val ++ [value.2]) = PrimeModularGates.decodeOptionalWord N value := by
  have he : (value.1.val ++ [value.2]).getD width false = value.2 := by
    simp only [List.getD_eq_getElem?_getD, List.getElem?_append_right (le_of_eq value.1.property),
      value.1.property, Nat.sub_self, List.getElem?_cons_zero, Option.getD_some]
  have hw : (value.1.val ++ [value.2]).take width = value.1.val := by
    simpa only [value.1.property] using (List.take_left (l₁ := value.1.val) (l₂ := [value.2]))
  simp only [decodeRecoveryBits, he, hw, PrimeModularGates.decodeOptionalWord, PrimeModularGates.wordValueMod,
    PrimeModularGates.wordNat]

theorem compileRecovery_field {width N : ℕ} [NeZero N] [Fact N.Prime] (f t : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    decodeRecoveryBits width N (runCompiled (compileRecovery f t N width refs ones mi) wires).value =
      match PrimeHowell.pivot (fun r c => PrimeModularGates.wordValueMod N (cells r c)) 3 with
      | none => none
      | some i => some (-(PrimeModularGates.wordValueMod N (cells i 2)) / PrimeModularGates.wordValueMod N (cells i 3)) := by
  rw [compileRecovery_value f t N refs ones mi wires cells hc hf ht ho hm, decodeRecoveryBits_word]
  exact PrimeModularGates.recoverWordStore4_value cells hCapacity hReduced

end RecoveryCompilation

section HowellCompilation

attribute [local irreducible] compileTwoStage compileRecovery

/-- Materialize the cleared store's references once before constructing recovery. -/
def howellRecovery (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let rows := compileTwoStage f t N width cells ones mi
  let intermediate := List.Vector.ofFn rows.outputs
  compileRecovery (f+rows.gates.length) (t+rows.gates.length) N width
    (fun r c => intermediate.get (storeIndex r c))
    (shiftRefs ones rows.gates.length) (shiftRefs mi rows.gates.length)

/-- Complete four-row Howell netlist on already-materialized input words. -/
def compileHowell (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) : CompiledWord :=
  let rows := compileTwoStage f t N width cells ones mi
  let result := howellRecovery f t N width cells ones mi
  ⟨rows.gates ++ result.gates, result.outputs⟩

theorem howellRecovery_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (howellRecovery f t N width cells ones mi).gates.length =
      (58*width*width+3*width)*Nat.size (N-2)+29*width*width+157*width+17 ∧
    (howellRecovery f t N width cells ones mi).outputs.length = width+1 := by
  have h := compileTwoStage_lengths f t N width cells ones mi hc ho hm
  simp only [howellRecovery, List.Vector.get_ofFn]
  exact compileRecovery_lengths _ _ N width _ _ _ (fun r c => h.2 (storeIndex r c))
    (by simpa only [shiftRefs_length] using ho) (by simpa only [shiftRefs_length] using hm)

theorem compileHowell_lengths (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width) :
    (compileHowell f t N width cells ones mi).gates.length =
      9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559 ∧
    (compileHowell f t N width cells ones mi).outputs.length = width+1 := by
  constructor
  · simp only [compileHowell, List.length_append,
      (compileTwoStage_lengths f t N width cells ones mi hc ho hm).1,
      (howellRecovery_lengths f t N width cells ones mi hc ho hm).1]
    ring
  · exact (howellRecovery_lengths f t N width cells ones mi hc ho hm).2

theorem compileHowell_value {width : ℕ} (f t N : ℕ) (refs : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val) :
    (runCompiled (compileHowell f t N width refs ones mi) wires).value =
      (PrimeModularGates.fieldHowellWordStore4 N cells).value.1.val ++
        [(PrimeModularGates.fieldHowellWordStore4 N cells).value.2] := by
  let rows := compileTwoStage f t N width refs ones mi
  let next := (PrimeModularGates.twoStageWordStore4 N cells).value
  have hrows (r c : Fin 4) : readOutputs (eval rows.gates wires) (rows.outputs (storeIndex r c)) = (next r c).val :=
    compileTwoStage_value f t N refs ones mi wires cells hc hf ht ho hm r c
  have h := compileRecovery_value (f+rows.gates.length) (t+rows.gates.length) N
    (fun r c => rows.outputs (storeIndex r c)) (shiftRefs ones rows.gates.length) (shiftRefs mi rows.gates.length)
    (eval rows.gates wires) next hrows
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht)
    (by rw [read_shiftRefs]; exact ho) (by rw [read_shiftRefs]; exact hm)
  rw [runCompiled_value] at h ⊢
  simp only [compileHowell, howellRecovery, List.Vector.get_ofFn, eval_append, PrimeModularGates.fieldHowellWordStore4]
  exact h

theorem compileHowell_valid (f t N width size : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hf : f < size) (ht : t < size) (href : ∀ r c, ∀ i ∈ cells r c, i < size)
    (hone : ∀ i ∈ ones, i < size) (hmod : ∀ i ∈ mi, i < size) :
    WellFormed size (compileHowell f t N width cells ones mi).gates ∧
      ∀ i ∈ (compileHowell f t N width cells ones mi).outputs,
        i < size+(compileHowell f t N width cells ones mi).gates.length := by
  let rows := compileTwoStage f t N width cells ones mi
  have hrows := compileTwoStage_valid f t N width size cells ones mi hc ho hm hf ht href hone hmod
  have hlen := (compileTwoStage_lengths f t N width cells ones mi hc ho hm).2
  have hr := compileRecovery_valid (f+rows.gates.length) (t+rows.gates.length) N width (size+rows.gates.length)
    (fun r c => rows.outputs (storeIndex r c)) (shiftRefs ones rows.gates.length) (shiftRefs mi rows.gates.length)
    (fun r c => hlen (storeIndex r c)) (by simpa only [shiftRefs_length] using ho)
    (by simpa only [shiftRefs_length] using hm) (by omega) (by omega)
    (fun r c => hrows.2 (storeIndex r c)) (shiftRefs_valid _ size _ hone) (shiftRefs_valid _ size _ hmod)
  constructor
  · simp only [compileHowell, howellRecovery, List.Vector.get_ofFn, wellFormed_append]
    exact ⟨hrows.1, hr.1⟩
  · intro i hi
    simp only [compileHowell, howellRecovery, List.Vector.get_ofFn] at hi
    have h := hr.2 i hi
    simpa only [compileHowell, howellRecovery, List.Vector.get_ofFn, List.length_append, Nat.add_assoc] using h

theorem compileHowell_steps_le (f t N width : ℕ) (cells : Fin 4 → Fin 4 → List ℕ)
    (ones mi : List ℕ) (wires : List Bool) (hc : ∀ r c, (cells r c).length = width)
    (ho : ones.length = width) (hm : mi.length = width) :
    let g := 9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559
    (runCompiled (compileHowell f t N width cells ones mi) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(width+1)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (compileHowell f t N width cells ones mi) wires
  rw [(compileHowell_lengths f t N width cells ones mi hc ho hm).1,
    (compileHowell_lengths f t N width cells ones mi hc ho hm).2] at h
  exact h

theorem compileHowell_gates_le_cubic (f t N width L : ℕ) (cells : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ)
    (hc : ∀ r c, (cells r c).length = width) (ho : ones.length = width) (hm : mi.length = width)
    (hw : width ≤ L+1) (hb : Nat.size N ≤ L) :
    (compileHowell f t N width cells ones mi).gates.length ≤ 5742*(L+1)^3 := by
  have h := PrimeModularGates.fieldHowellWordStore4_gates_le_cubic
    (fun _ _ => PrimeModularGates.ofNatWord width 0) hw hb
  rw [PrimeModularGates.fieldHowellWordStore4_gates] at h
  rw [(compileHowell_lengths f t N width cells ones mi hc ho hm).1]
  exact h

theorem compileHowell_field {width N : ℕ} [NeZero N] [Fact N.Prime] (f t : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    decodeRecoveryBits width N (runCompiled (compileHowell f t N width refs ones mi) wires).value =
      PrimeHowell.fieldHowell (fun r c => PrimeModularGates.wordValueMod N (cells r c)) := by
  rw [compileHowell_value f t N refs ones mi wires cells hc hf ht ho hm, decodeRecoveryBits_word]
  exact PrimeModularGates.fieldHowellWordStore4_value cells hCapacity hReduced

theorem compileHowell_spec {width N : ℕ} [NeZero N] [Fact N.Prime] (f t : ℕ)
    (refs : Fin 4 → Fin 4 → List ℕ) (ones mi : List ℕ) (wires : List Bool)
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : ∀ r c, readOutputs wires (refs r c) = (cells r c).val)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    PrimeHowell.FieldHowellSpec (fun r c => PrimeModularGates.wordValueMod N (cells r c))
      (decodeRecoveryBits width N (runCompiled (compileHowell f t N width refs ones mi) wires).value) := by
  rw [compileHowell_field f t refs ones mi wires cells hc hf ht ho hm hCapacity hReduced]
  exact PrimeHowell.fieldHowell_spec _

end HowellCompilation

section HowellInputLayout

/-- Copy one word onto an already-prepared suffix, counting list visits. -/
def copyInputBits : List Bool → List Bool → Counted (List Bool)
  | [], tail => ⟨tail, 1⟩
  | b :: bs, tail =>
    let rest := copyInputBits bs tail
    ⟨b :: rest.value, rest.steps+1⟩

theorem copyInputBits_value (bits tail : List Bool) : (copyInputBits bits tail).value = bits ++ tail := by
  induction bits with
  | nil => rfl
  | cons b bs ih => simp only [copyInputBits, ih, List.cons_append]

theorem copyInputBits_steps (bits tail : List Bool) : (copyInputBits bits tail).steps = bits.length+1 := by
  induction bits with
  | nil => rfl
  | cons b bs ih => simp only [copyInputBits, ih, List.length_cons]

def packInputWords {width : ℕ} : {n : ℕ} → (Fin n → PrimeModularGates.Word width) → List Bool
  | 0, _ => []
  | _+1, words => (words 0).val ++ packInputWords (fun i => words i.succ)

/-- Each word dispatch is one abstract operation; copying counts list visits separately. -/
def prepareInputWords {width : ℕ} : {n : ℕ} → (Fin n → PrimeModularGates.Word width) → Counted (List Bool)
  | 0, _ => ⟨[], 1⟩
  | _+1, words =>
    let tail := prepareInputWords (fun i => words i.succ)
    let head := copyInputBits (words 0).val tail.value
    ⟨head.value, tail.steps+head.steps+1⟩

theorem prepareInputWords_value {width n : ℕ} (words : Fin n → PrimeModularGates.Word width) :
    (prepareInputWords words).value = packInputWords words := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [prepareInputWords, copyInputBits_value, ih, packInputWords]

theorem prepareInputWords_steps {width n : ℕ} (words : Fin n → PrimeModularGates.Word width) :
    (prepareInputWords words).steps = n*(width+2)+1 := by
  induction n with
  | zero => simp only [prepareInputWords, Nat.zero_mul, Nat.zero_add]
  | succ n ih => simp only [prepareInputWords, copyInputBits_steps, (words 0).property, ih]; ring

theorem packInputWords_length {width n : ℕ} (words : Fin n → PrimeModularGates.Word width) :
    (packInputWords words).length = n*width := by
  induction n with
  | zero => simp only [packInputWords, List.length_nil, Nat.zero_mul]
  | succ n ih => simp only [packInputWords, List.length_append, (words 0).property, ih]; ring

theorem packInputWords_getD {width n : ℕ} (words : Fin n → PrimeModularGates.Word width) (i : Fin n) (j : Fin width) :
    (packInputWords words).getD (i.val*width+j.val) false = (words i).val.getD j.val false := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.cases ?_ (fun i => ?_) i
    · simp only [packInputWords, Fin.val_zero, Nat.zero_mul, Nat.zero_add, List.getD_eq_getElem?_getD,
        List.getElem?_append_left (by simpa only [(words 0).property] using j.isLt : j.val < (words 0).val.length)]
    · have hoff : (i.val+1)*width+j.val-(words 0).val.length = i.val*width+j.val := by
        simp only [(words 0).property, Nat.add_mul, Nat.one_mul]; omega
      have hge : (words 0).val.length ≤ (i.val+1)*width+j.val := by
        simp only [(words 0).property, Nat.add_mul, Nat.one_mul]; omega
      simp only [packInputWords, Fin.val_succ, List.getD_eq_getElem?_getD, List.getElem?_append_right hge, hoff]
      exact ih (fun i => words i.succ) i

theorem word_ofFn_getD {width : ℕ} (word : PrimeModularGates.Word width) :
    List.ofFn (fun i : Fin width => word.val.getD i.val false) = word.val := by
  apply List.ext_getElem
  · simp only [List.length_ofFn, word.property]
  · intro i hi hj
    simp only [List.getElem_ofFn, List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hj, Option.getD_some]

/-- False/true followed by sixteen row-major, least-significant-bit-first words. -/
def howellInput {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) : List Bool :=
  [false,true] ++ packInputWords (fun i : Fin 16 => cells (storeRow i) (storeCol i))

def prepareHowellInput {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) : Counted (List Bool) :=
  let data := prepareInputWords (fun i : Fin 16 => cells (storeRow i) (storeCol i))
  let prefixed := copyInputBits [false,true] data.value
  ⟨prefixed.value, data.steps+prefixed.steps+1⟩

theorem prepareHowellInput_value {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (prepareHowellInput cells).value = howellInput cells := by
  simp only [prepareHowellInput, copyInputBits_value, prepareInputWords_value, howellInput]

theorem prepareHowellInput_steps {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (prepareHowellInput cells).steps = 16*(width+2)+5 := by
  simp only [prepareHowellInput, copyInputBits_steps, prepareInputWords_steps, List.length_cons, List.length_nil]

theorem howellInput_length {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (howellInput cells).length = 16*width+2 := by
  simp only [howellInput, List.length_append, List.length_cons, List.length_nil, packInputWords_length]
  omega

def howellCellRefs (width : ℕ) (r c : Fin 4) : List ℕ :=
  List.ofFn (fun j : Fin width => 2+(storeIndex r c).val*width+j.val)

theorem howellCellRefs_length (width : ℕ) (r c : Fin 4) : (howellCellRefs width r c).length = width :=
  List.length_ofFn

theorem howellInput_read {width : ℕ} (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) (r c : Fin 4) :
    readOutputs (howellInput cells) (howellCellRefs width r c) = (cells r c).val := by
  have h (j : Fin width) : (howellInput cells).getD (2+(storeIndex r c).val*width+j.val) false =
      (cells r c).val.getD j.val false := by
    have hoff : 2+(storeIndex r c).val*width+j.val = ((storeIndex r c).val*width+j.val)+2 := by omega
    rw [hoff]
    change (packInputWords (fun i : Fin 16 => cells (storeRow i) (storeCol i))).getD
      ((storeIndex r c).val*width+j.val) false = _
    simpa only [storeRow_index, storeCol_index] using
      packInputWords_getD (fun i : Fin 16 => cells (storeRow i) (storeCol i)) (storeIndex r c) j
  simp only [howellCellRefs, readOutputs, List.map_ofFn, Function.comp_def, h]
  exact word_ofFn_getD (cells r c)

theorem howellCellRefs_valid (width : ℕ) (r c : Fin 4) :
    ∀ i ∈ howellCellRefs width r c, i < 16*width+2 := by
  intro i hi
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp hi
  have hh := (storeIndex r c).isLt
  have hj := j.isLt
  have hmul : ((storeIndex r c).val+1)*width ≤ 16*width := Nat.mul_le_mul_right width (by omega)
  nlinarith

def howellConstantRefs (width value : ℕ) : List ℕ :=
  (PrimeModularGates.encode width value).map (fun b => if b then 1 else 0)

theorem howellConstantRefs_length (width value : ℕ) : (howellConstantRefs width value).length = width := by
  simp only [howellConstantRefs, List.length_map, PrimeModularGates.encode_length]

theorem howellConstantRefs_value (width value : ℕ) (wires : List Bool)
    (hf : wires.getD 0 false = false) (ht : wires.getD 1 false = true) :
    readOutputs wires (howellConstantRefs width value) = (PrimeModularGates.ofNatWord width value).val := by
  have h (b : Bool) : wires.getD (if b then 1 else 0) false = b := by cases b <;> assumption
  simp only [howellConstantRefs, readOutputs, List.map_map, Function.comp_def, h, PrimeModularGates.ofNatWord]
  exact List.map_id _

theorem howellConstantRefs_valid (width value : ℕ) : ∀ i ∈ howellConstantRefs width value, i < 16*width+2 := by
  intro i hi
  obtain ⟨b, _, rfl⟩ := List.mem_map.mp hi
  cases b <;> simp

/-- A reusable circuit depending only on public modulus and width. -/
def canonicalHowell (N width : ℕ) : CompiledWord :=
  compileHowell 0 1 N width (howellCellRefs width) (howellConstantRefs width 1) (howellConstantRefs width N)

/-- The counter includes materialized-word copying and the list evaluator, but not compilation. -/
def runHowellWords {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) : Counted (List Bool) :=
  let input := prepareHowellInput cells
  let result := runCompiled (canonicalHowell N width) input.value
  ⟨result.value, input.steps+result.steps⟩

theorem canonicalHowell_lengths (N width : ℕ) :
    (canonicalHowell N width).gates.length =
      9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559 ∧
    (canonicalHowell N width).outputs.length = width+1 :=
  compileHowell_lengths 0 1 N width _ _ _ (howellCellRefs_length width)
    (howellConstantRefs_length width 1) (howellConstantRefs_length width N)

theorem canonicalHowell_valid (N width : ℕ) :
    WellFormed (16*width+2) (canonicalHowell N width).gates ∧
      ∀ i ∈ (canonicalHowell N width).outputs, i < 16*width+2+(canonicalHowell N width).gates.length :=
  compileHowell_valid 0 1 N width (16*width+2) _ _ _ (howellCellRefs_length width)
    (howellConstantRefs_length width 1) (howellConstantRefs_length width N) (by omega) (by omega)
    (howellCellRefs_valid width) (howellConstantRefs_valid width 1) (howellConstantRefs_valid width N)

theorem runHowellWords_value {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (runHowellWords N cells).value = (PrimeModularGates.fieldHowellWordStore4 N cells).value.1.val ++
      [(PrimeModularGates.fieldHowellWordStore4 N cells).value.2] := by
  simp only [runHowellWords, prepareHowellInput_value]
  exact compileHowell_value 0 1 N _ _ _ (howellInput cells) cells (howellInput_read cells) rfl rfl
    (howellConstantRefs_value width 1 _ rfl rfl) (howellConstantRefs_value width N _ rfl rfl)

theorem runHowellWords_steps_le {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    let g := 9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559
    (runHowellWords N cells).steps ≤ 16*(width+2)+5 +
      (2+g*(2*(16*width+2)+2*g+5)+(width+1)*(16*width+2+g+3)) := by
  have h := compileHowell_steps_le 0 1 N width (howellCellRefs width) (howellConstantRefs width 1)
    (howellConstantRefs width N) (howellInput cells) (howellCellRefs_length width)
    (howellConstantRefs_length width 1) (howellConstantRefs_length width N)
  simp only [howellInput_length] at h
  simp only [runHowellWords, prepareHowellInput_value, prepareHowellInput_steps, canonicalHowell]
  omega

theorem runHowellWords_field {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    decodeRecoveryBits width N (runHowellWords N cells).value =
      PrimeHowell.fieldHowell (fun r c => PrimeModularGates.wordValueMod N (cells r c)) := by
  rw [runHowellWords_value, decodeRecoveryBits_word]
  exact PrimeModularGates.fieldHowellWordStore4_value cells hCapacity hReduced

theorem runHowellWords_spec {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hCapacity : 2*N ≤ 2^width) (hReduced : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    PrimeHowell.FieldHowellSpec (fun r c => PrimeModularGates.wordValueMod N (cells r c))
      (decodeRecoveryBits width N (runHowellWords N cells).value) := by
  rw [runHowellWords_field cells hCapacity hReduced]
  exact PrimeHowell.fieldHowell_spec _

end HowellInputLayout

section NetlistBitStorage

/-- Two opcode bits: 00 xor, 10 and, 01 or. The unused 11 code is rejected. -/
def encodeGateBits (k : ℕ) (g : Gate) : List Bool :=
  let opcode := match g.op with | .xor => [false,false] | .and => [true,false] | .or => [false,true]
  opcode ++ PrimeModularGates.encode k g.left ++ PrimeModularGates.encode k g.right

def decodeGateBits (k : ℕ) (bits : List Bool) : Option Gate :=
  match bits with
  | a :: b :: payload =>
    if payload.length = 2*k then
      let op := match a, b with
        | false, false => some Op.xor
        | true, false => some Op.and
        | false, true => some Op.or
        | true, true => none
      op.map (fun op => ⟨op, PrimeModularGates.decode (payload.take k), PrimeModularGates.decode (payload.drop k)⟩)
    else none
  | _ => none

def decodeReferenceBits (k : ℕ) (bits : List Bool) : Option ℕ :=
  if bits.length = k then some (PrimeModularGates.decode bits) else none

theorem encodeGateBits_length (k : ℕ) (g : Gate) : (encodeGateBits k g).length = 2+2*k := by
  cases g with
  | mk op l r => cases op <;> simp [encodeGateBits, PrimeModularGates.encode_length] <;> omega

theorem decodeReferenceBits_encode (k i : ℕ) (hi : i < 2^k) :
    decodeReferenceBits k (PrimeModularGates.encode k i) = some i := by
  simp only [decodeReferenceBits, PrimeModularGates.encode_length, ↓reduceIte, PrimeModularGates.encode_mod, Nat.mod_eq_of_lt hi]

theorem decodeGateBits_encode (k : ℕ) (g : Gate) (hl : g.left < 2^k) (hr : g.right < 2^k) :
    decodeGateBits k (encodeGateBits k g) = some g := by
  have hleft : ((PrimeModularGates.encode k g.left) ++ (PrimeModularGates.encode k g.right)).take k =
      PrimeModularGates.encode k g.left := by
    simpa only [PrimeModularGates.encode_length] using
      (List.take_left (l₁ := PrimeModularGates.encode k g.left) (l₂ := PrimeModularGates.encode k g.right))
  have hright : ((PrimeModularGates.encode k g.left) ++ (PrimeModularGates.encode k g.right)).drop k =
      PrimeModularGates.encode k g.right := by
    simpa only [PrimeModularGates.encode_length] using
      (List.drop_left (l₁ := PrimeModularGates.encode k g.left) (l₂ := PrimeModularGates.encode k g.right))
  cases g with
  | mk op l r =>
    cases op <;> simp only [encodeGateBits, List.cons_append, List.nil_append, decodeGateBits,
      List.length_append, PrimeModularGates.encode_length, ← two_mul, ↓reduceIte, hleft, hright,
      Option.map_some, PrimeModularGates.encode_mod, Nat.mod_eq_of_lt hl, Nat.mod_eq_of_lt hr]

/-- Fixed-width blocks. Width and block counts are metadata, outside payloadBits. -/
structure BitNetlist where
  addressWidth : ℕ
  gateBlocks : List (List Bool)
  outputBlocks : List (List Bool)
  deriving Repr

def encodeNetlistBits (k : ℕ) (p : CompiledWord) : BitNetlist :=
  ⟨k, p.gates.map (encodeGateBits k), p.outputs.map (PrimeModularGates.encode k)⟩

def decodeNetlistBits (p : BitNetlist) : Option CompiledWord := do
  let gates ← p.gateBlocks.mapM (decodeGateBits p.addressWidth)
  let outputs ← p.outputBlocks.mapM (decodeReferenceBits p.addressWidth)
  return ⟨gates,outputs⟩

def BitNetlist.payloadBits (p : BitNetlist) : ℕ := p.gateBlocks.flatten.length+p.outputBlocks.flatten.length

theorem decodeGateBlocks_encode (k : ℕ) (gates : List Gate)
    (h : ∀ g ∈ gates, g.left < 2^k ∧ g.right < 2^k) :
    (gates.map (encodeGateBits k)).mapM (decodeGateBits k) = some gates := by
  induction gates with
  | nil => rfl
  | cons g gs ih =>
    have hg := h g (by simp)
    simp only [List.map_cons, List.mapM_cons, decodeGateBits_encode k g hg.1 hg.2,
      ih (by intro g hg; exact h g (by simp [hg])), bind, pure, Option.bind_some]

theorem decodeReferenceBlocks_encode (k : ℕ) (refs : List ℕ) (h : ∀ i ∈ refs, i < 2^k) :
    (refs.map (PrimeModularGates.encode k)).mapM (decodeReferenceBits k) = some refs := by
  induction refs with
  | nil => rfl
  | cons i refs ih =>
    simp only [List.map_cons, List.mapM_cons, decodeReferenceBits_encode k i (h i (by simp)),
      ih (by intro i hi; exact h i (by simp [hi])), bind, pure, Option.bind_some]

theorem decodeNetlistBits_encode (k : ℕ) (p : CompiledWord)
    (hg : ∀ g ∈ p.gates, g.left < 2^k ∧ g.right < 2^k) (ho : ∀ i ∈ p.outputs, i < 2^k) :
    decodeNetlistBits (encodeNetlistBits k p) = some p := by
  simp only [decodeNetlistBits, encodeNetlistBits, decodeGateBlocks_encode k p.gates hg,
    decodeReferenceBlocks_encode k p.outputs ho, bind, pure, Option.bind_some]

theorem encodeGateBlocks_payload (k : ℕ) (gates : List Gate) :
    (gates.map (encodeGateBits k)).flatten.length = gates.length*(2+2*k) := by
  induction gates with
  | nil => simp
  | cons g gs ih =>
    simp only [List.map_cons, List.flatten_cons, List.length_append, encodeGateBits_length, ih, List.length_cons]
    ring

theorem encodeReferenceBlocks_payload (k : ℕ) (refs : List ℕ) :
    (refs.map (PrimeModularGates.encode k)).flatten.length = refs.length*k := by
  induction refs with
  | nil => simp
  | cons i refs ih =>
    simp only [List.map_cons, List.flatten_cons, List.length_append, PrimeModularGates.encode_length, ih, List.length_cons]
    ring

theorem encodeNetlistBits_payload (k : ℕ) (p : CompiledWord) :
    (encodeNetlistBits k p).payloadBits = p.gates.length*(2+2*k)+p.outputs.length*k := by
  simp only [BitNetlist.payloadBits, encodeNetlistBits, encodeGateBlocks_payload, encodeReferenceBlocks_payload]

theorem wellFormed_gate_global_bound (size : ℕ) (gates : List Gate) (h : WellFormed size gates) :
    ∀ g ∈ gates, g.left < size+gates.length ∧ g.right < size+gates.length := by
  induction gates generalizing size with
  | nil => simp
  | cons head tail ih =>
    intro g hg
    simp only [WellFormed] at h
    rcases List.mem_cons.mp hg with rfl | hg
    · simp only [List.length_cons]; constructor <;> omega
    · have hh := ih (size+1) h.2.2 g hg
      simp only [List.length_cons]
      constructor <;> omega

theorem decodeNetlistBits_of_valid (size : ℕ) (p : CompiledWord)
    (hg : WellFormed size p.gates) (ho : ∀ i ∈ p.outputs, i < size+p.gates.length) :
    decodeNetlistBits (encodeNetlistBits (Nat.size (size+p.gates.length)) p) = some p := by
  have hb := Nat.lt_size_self (size+p.gates.length)
  apply decodeNetlistBits_encode
  · intro g hmem
    have h := wellFormed_gate_global_bound size p.gates hg g hmem
    exact ⟨lt_trans h.1 hb, lt_trans h.2 hb⟩
  · intro i hi
    exact lt_trans (ho i hi) hb

/-- Public width and counts frame the payload; no allocation/runtime cost is asserted. -/
def canonicalHowellBits (N width : ℕ) : BitNetlist :=
  let p := canonicalHowell N width
  encodeNetlistBits (Nat.size (16*width+2+p.gates.length)) p

theorem canonicalHowellBits_decode (N width : ℕ) :
    decodeNetlistBits (canonicalHowellBits N width) = some (canonicalHowell N width) :=
  decodeNetlistBits_of_valid (16*width+2) (canonicalHowell N width)
    (canonicalHowell_valid N width).1 (canonicalHowell_valid N width).2

theorem canonicalHowellBits_payload (N width : ℕ) :
    let g := 9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559
    let k := Nat.size (16*width+2+g)
    (canonicalHowellBits N width).payloadBits = g*(2+2*k)+(width+1)*k := by
  simp only [canonicalHowellBits, encodeNetlistBits_payload,
    (canonicalHowell_lengths N width).1, (canonicalHowell_lengths N width).2]

theorem canonicalHowellBits_run {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (decodeNetlistBits (canonicalHowellBits N width)).map (fun p => (runCompiled p (howellInput cells)).value) =
      some (runHowellWords N cells).value := by
  rw [canonicalHowellBits_decode]
  simp only [Option.map_some, runHowellWords, prepareHowellInput_value]

theorem canonicalHowellBits_field {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : 2*N ≤ 2^width) (hr : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    (decodeNetlistBits (canonicalHowellBits N width)).map
      (fun p => decodeRecoveryBits width N (runCompiled p (howellInput cells)).value) =
      some (PrimeHowell.fieldHowell (fun r c => PrimeModularGates.wordValueMod N (cells r c))) := by
  rw [canonicalHowellBits_decode]
  simp only [Option.map_some]
  have h := runHowellWords_field cells hc hr
  simpa only [runHowellWords, prepareHowellInput_value] using congrArg some h

end NetlistBitStorage

section BinaryAddressLookup

/-- Scan all address bits: a list visit and two Boolean operations per bit. -/
def zeroAddress : List Bool → Counted Bool
  | [] => ⟨true, 1⟩
  | b :: bs =>
    let tail := zeroAddress bs
    ⟨(!b) && tail.value, tail.steps+3⟩

theorem zeroAddress_iff (bits : List Bool) :
    (zeroAddress bits).value = true ↔ PrimeModularGates.decode bits = 0 := by
  induction bits with
  | nil => simp [zeroAddress, PrimeModularGates.decode]
  | cons b bs ih => cases b <;> simp [zeroAddress, PrimeModularGates.decode, ih]

theorem zeroAddress_steps (bits : List Bool) : (zeroAddress bits).steps = 3*bits.length+1 := by
  induction bits with
  | nil => rfl
  | cons b bs ih => simp only [zeroAddress, List.length_cons, ih]; omega

/-- LSB-first decrement. A visited bit and rewritten list cell cost two units.
The untouched suffix is shared. Zero underflows; lookup only decrements nonzero addresses. -/
def predAddress : List Bool → Counted (List Bool)
  | [] => ⟨[], 1⟩
  | true :: bs => ⟨false :: bs, 2⟩
  | false :: bs =>
    let tail := predAddress bs
    ⟨true :: tail.value, tail.steps+2⟩

theorem predAddress_length (bits : List Bool) : (predAddress bits).value.length = bits.length := by
  induction bits with
  | nil => rfl
  | cons b bs ih => cases b <;> simp only [predAddress, List.length_cons, ih]

theorem predAddress_steps_le (bits : List Bool) : (predAddress bits).steps ≤ 2*bits.length+1 := by
  induction bits with
  | nil => simp [predAddress]
  | cons b bs ih => cases b <;> simp only [predAddress, List.length_cons] <;> omega

theorem predAddress_decode (bits : List Bool) (h : 0 < PrimeModularGates.decode bits) :
    PrimeModularGates.decode (predAddress bits).value = PrimeModularGates.decode bits-1 := by
  induction bits with
  | nil => simp [PrimeModularGates.decode] at h
  | cons b bs ih =>
    cases b with
    | false =>
      have ht : 0 < PrimeModularGates.decode bs := by
        simp only [PrimeModularGates.decode, Bool.toNat_false, Nat.zero_add] at h
        omega
      simp only [predAddress, PrimeModularGates.decode, Bool.toNat_false, Bool.toNat_true, Nat.zero_add, ih ht]
      omega
    | true => simp only [predAddress, PrimeModularGates.decode, Bool.toNat_false, Bool.toNat_true, Nat.zero_add]; omega

/-- Wire traversal using only address-bit zero tests and decrements, not Nat decoding.
A wire dispatch costs one, plus the explicitly counted address operations. -/
def readBinaryWire : List Bool → List Bool → Counted Bool
  | [], _ => ⟨false, 1⟩
  | b :: bs, address =>
    let zero := zeroAddress address
    if zero.value then ⟨b, zero.steps+1⟩
    else
      let next := predAddress address
      let tail := readBinaryWire bs next.value
      ⟨tail.value, zero.steps+next.steps+tail.steps+1⟩

theorem readBinaryWire_value (wires address : List Bool) :
    (readBinaryWire wires address).value = (readWire wires (PrimeModularGates.decode address)).value := by
  induction wires generalizing address with
  | nil => rfl
  | cons b bs ih =>
    by_cases hd : PrimeModularGates.decode address = 0
    · have hz := (zeroAddress_iff address).mpr hd
      simp only [readBinaryWire, hz, ↓reduceIte, hd, readWire]
    · have hz : (zeroAddress address).value = false := by
        apply Bool.eq_false_iff.mpr
        intro h
        exact hd ((zeroAddress_iff address).mp h)
      have hpos : 0 < PrimeModularGates.decode address := Nat.pos_of_ne_zero hd
      have hdec := predAddress_decode address hpos
      have hw : PrimeModularGates.decode address = Nat.succ (PrimeModularGates.decode address-1) := by omega
      simp only [readBinaryWire, hz, Bool.false_eq_true, ↓reduceIte, ih, hdec]
      conv_rhs => rw [hw]
      rfl

theorem readBinaryWire_steps_refine (wires address : List Bool) :
    (readBinaryWire wires address).steps ≤
      (5*address.length+3)*(readWire wires (PrimeModularGates.decode address)).steps := by
  induction wires generalizing address with
  | nil => simp only [readBinaryWire, readWire, Nat.mul_one]; omega
  | cons b bs ih =>
    by_cases hd : PrimeModularGates.decode address = 0
    · have hz := (zeroAddress_iff address).mpr hd
      simp only [readBinaryWire, hz, ↓reduceIte, hd, readWire, zeroAddress_steps, Nat.mul_one]
      omega
    · have hz : (zeroAddress address).value = false := by
        apply Bool.eq_false_iff.mpr
        intro h
        exact hd ((zeroAddress_iff address).mp h)
      have hpos : 0 < PrimeModularGates.decode address := Nat.pos_of_ne_zero hd
      have hdec := predAddress_decode address hpos
      have hw : PrimeModularGates.decode address = Nat.succ (PrimeModularGates.decode address-1) := by omega
      have hread : (readWire (b :: bs) (PrimeModularGates.decode address)).steps =
          (readWire bs (PrimeModularGates.decode address-1)).steps+1 := by
        conv_lhs => rw [hw]
        rfl
      have ht := ih (predAddress address).value
      rw [predAddress_length, hdec] at ht
      have hp := predAddress_steps_le address
      simp only [readBinaryWire, hz, Bool.false_eq_true, ↓reduceIte, zeroAddress_steps, hread]
      nlinarith

theorem readBinaryWire_steps_le (wires address : List Bool) :
    (readBinaryWire wires address).steps ≤
      (5*address.length+3)*(min (PrimeModularGates.decode address) wires.length+1) := by
  simpa only [readWire_steps] using readBinaryWire_steps_refine wires address

theorem readBinaryWire_encode (wires : List Bool) (k i : ℕ) (hi : i < 2^k) :
    (readBinaryWire wires (PrimeModularGates.encode k i)).value = wires.getD i false := by
  rw [readBinaryWire_value, readWire_value, PrimeModularGates.encode_mod, Nat.mod_eq_of_lt hi]

theorem readBinaryWire_encode_steps (wires : List Bool) (k i : ℕ) (hi : i < 2^k) :
    (readBinaryWire wires (PrimeModularGates.encode k i)).steps ≤ (5*k+3)*(min i wires.length+1) := by
  simpa only [PrimeModularGates.encode_length, PrimeModularGates.encode_mod, Nat.mod_eq_of_lt hi] using
    readBinaryWire_steps_le wires (PrimeModularGates.encode k i)

end BinaryAddressLookup

section BinaryGateExecution

/-- The unary width template avoids arithmetic on a runtime width counter.
Each copied prefix bit costs one paired template/input dispatch and one cell construction. -/
def splitBitPrefix : List Unit → List Bool → Counted (Option (List Bool × List Bool))
  | [], bits => ⟨some ([],bits), 1⟩
  | _ :: _, [] => ⟨none, 1⟩
  | _ :: shape, b :: bits =>
    let tail := splitBitPrefix shape bits
    ⟨tail.value.map (fun pair => (b :: pair.1, pair.2)), tail.steps+2⟩

theorem splitBitPrefix_steps_le (shape : List Unit) (bits : List Bool) :
    (splitBitPrefix shape bits).steps ≤ 2*shape.length+1 := by
  induction shape generalizing bits with
  | nil => simp [splitBitPrefix]
  | cons u shape ih =>
    cases bits with
    | nil => simp [splitBitPrefix]
    | cons b bits => simp only [splitBitPrefix, List.length_cons]; have h := ih bits; omega

theorem splitBitPrefix_append (shape : List Unit) (front tail : List Bool) (h : front.length = shape.length) :
    splitBitPrefix shape (front ++ tail) = ⟨some (front,tail), 2*shape.length+1⟩ := by
  induction shape generalizing front with
  | nil => have hf : front = [] := List.eq_nil_of_length_eq_zero h; subst front; rfl
  | cons u shape ih =>
    cases front with
    | nil => simp at h
    | cons b front =>
      have hl : front.length = shape.length := by simpa using h
      simp only [List.cons_append, splitBitPrefix, ih front hl, Option.map_some, List.length_cons]
      congr 1

theorem splitBitPrefix_short (shape : List Unit) (bits : List Bool) (h : bits.length < shape.length) :
    (splitBitPrefix shape bits).value = none := by
  induction shape generalizing bits with
  | nil => simp at h
  | cons u shape ih =>
    cases bits with
    | nil => rfl
    | cons b bits =>
      have hl : bits.length < shape.length := by simpa using h
      simp only [splitBitPrefix, ih bits hl, Option.map_none]

theorem splitBitPrefix_encode_append (shape : List Unit) (i : ℕ) (tail : List Bool) :
    splitBitPrefix shape (PrimeModularGates.encode shape.length i ++ tail) =
      ⟨some (PrimeModularGates.encode shape.length i,tail), 2*shape.length+1⟩ :=
  splitBitPrefix_append shape _ tail (PrimeModularGates.encode_length _ _)

theorem splitBitPrefix_encode (shape : List Unit) (i : ℕ) :
    splitBitPrefix shape (PrimeModularGates.encode shape.length i) =
      ⟨some (PrimeModularGates.encode shape.length i,[]), 2*shape.length+1⟩ := by
  simpa only [List.append_nil] using splitBitPrefix_encode_append shape i []

/-- Execute a fixed-width gate block without decoding its references into Nat.
The fixed overhead counts two opcode visits, branch dispatches and the Boolean operation. -/
def runBinaryGate (shape : List Unit) (block wires : List Bool) : Counted (Option Bool) :=
  match block with
  | [] => ⟨none, 1⟩
  | [_] => ⟨none, 2⟩
  | a :: b :: payload =>
    let opcode := match a, b with
      | false, false => some Op.xor
      | true, false => some Op.and
      | false, true => some Op.or
      | true, true => none
    match opcode with
    | none => ⟨none, 3⟩
    | some op =>
      let first := splitBitPrefix shape payload
      match first.value with
      | none => ⟨none, first.steps+4⟩
      | some (left, rest) =>
        let second := splitBitPrefix shape rest
        match second.value with
        | none => ⟨none, first.steps+second.steps+5⟩
        | some (_, _ :: _) => ⟨none, first.steps+second.steps+5⟩
        | some (right, []) =>
          let l := readBinaryWire wires left
          let r := readBinaryWire wires right
          ⟨some (op.apply l.value r.value), first.steps+second.steps+l.steps+r.steps+6⟩

theorem runBinaryGate_encode (shape : List Unit) (g : Gate) (wires : List Bool) :
    runBinaryGate shape (encodeGateBits shape.length g) wires =
      let l := readBinaryWire wires (PrimeModularGates.encode shape.length g.left)
      let r := readBinaryWire wires (PrimeModularGates.encode shape.length g.right)
      ⟨some (g.op.apply l.value r.value), 4*shape.length+8+l.steps+r.steps⟩ := by
  cases g with
  | mk op l r =>
    cases op <;> simp only [encodeGateBits, List.cons_append, List.nil_append, runBinaryGate,
      splitBitPrefix_encode_append, splitBitPrefix_encode]
    all_goals congr 1
    all_goals omega

theorem runBinaryGate_value (shape : List Unit) (g : Gate) (wires : List Bool)
    (hl : g.left < 2^shape.length) (hr : g.right < 2^shape.length) :
    (runBinaryGate shape (encodeGateBits shape.length g) wires).value = some (evalGate g wires) := by
  rw [runBinaryGate_encode]
  simp only [readBinaryWire_encode wires shape.length g.left hl,
    readBinaryWire_encode wires shape.length g.right hr, evalGate]

theorem runBinaryGate_steps_refine (shape : List Unit) (g : Gate) (wires : List Bool)
    (hl : g.left < 2^shape.length) (hr : g.right < 2^shape.length) :
    (runBinaryGate shape (encodeGateBits shape.length g) wires).steps ≤
      4*shape.length+8+(5*shape.length+3)*(min g.left wires.length+min g.right wires.length+2) := by
  rw [runBinaryGate_encode]
  have hleft := readBinaryWire_encode_steps wires shape.length g.left hl
  have hright := readBinaryWire_encode_steps wires shape.length g.right hr
  nlinarith

theorem runBinaryGate_steps_le (shape : List Unit) (g : Gate) (wires : List Bool)
    (hl : g.left < 2^shape.length) (hr : g.right < 2^shape.length) :
    (runBinaryGate shape (encodeGateBits shape.length g) wires).steps ≤
      4*shape.length+8+2*(5*shape.length+3)*(wires.length+1) := by
  have h := runBinaryGate_steps_refine shape g wires hl hr
  have hleft := Nat.min_le_right g.left wires.length
  have hright := Nat.min_le_right g.right wires.length
  nlinarith

theorem runBinaryGate_reserved (shape : List Unit) (payload wires : List Bool) :
    runBinaryGate shape (true :: true :: payload) wires = ⟨none,3⟩ := rfl

theorem runBinaryGate_surplus (shape : List Unit) (g : Gate) (extra wires : List Bool) (h : extra ≠ []) :
    (runBinaryGate shape (encodeGateBits shape.length g ++ extra) wires).value = none := by
  cases extra with
  | nil => contradiction
  | cons b extra =>
    cases g with
    | mk op l r =>
      cases op <;> simp only [encodeGateBits, List.append_assoc, List.cons_append, List.nil_append,
        runBinaryGate, splitBitPrefix_encode_append]

end BinaryGateExecution

section BinaryProgramExecution

/-- Gate dispatch and insertion each cost one; malformed blocks stop execution. -/
def runBinaryGates (shape : List Unit) : List (List Bool) → List Bool → Counted (Option (List Bool))
  | [], wires => ⟨some wires, 1⟩
  | block :: blocks, wires =>
    let head := runBinaryGate shape block wires
    match head.value with
    | none => ⟨none, head.steps+1⟩
    | some b =>
      let tail := runBinaryGates shape blocks (b :: wires)
      ⟨tail.value, head.steps+tail.steps+2⟩

theorem runBinaryGates_value (shape : List Unit) (gates : List Gate) (wires : List Bool)
    (h : ∀ g ∈ gates, g.left < 2^shape.length ∧ g.right < 2^shape.length) :
    (runBinaryGates shape (gates.map (encodeGateBits shape.length)) wires).value = some (eval gates wires) := by
  induction gates generalizing wires with
  | nil => rfl
  | cons g gs ih =>
    have hg := h g (by simp)
    have ht : ∀ g ∈ gs, g.left < 2^shape.length ∧ g.right < 2^shape.length := by
      intro g hg; exact h g (by simp [hg])
    simp only [List.map_cons, runBinaryGates, runBinaryGate_value shape g wires hg.1 hg.2, ih _ ht, eval]

theorem runBinaryGates_steps_le (shape : List Unit) (gates : List Gate) (wires : List Bool)
    (h : ∀ g ∈ gates, g.left < 2^shape.length ∧ g.right < 2^shape.length) :
    (runBinaryGates shape (gates.map (encodeGateBits shape.length)) wires).steps ≤
      1+gates.length*(4*shape.length+10+2*(5*shape.length+3)*(wires.length+gates.length+1)) := by
  induction gates generalizing wires with
  | nil => simp [runBinaryGates]
  | cons g gs ih =>
    have hg := h g (by simp)
    have ht : ∀ g ∈ gs, g.left < 2^shape.length ∧ g.right < 2^shape.length := by
      intro g hg; exact h g (by simp [hg])
    have hh := runBinaryGate_steps_le shape g wires hg.1 hg.2
    have hhval := runBinaryGate_value shape g wires hg.1 hg.2
    have hhTail := ih (evalGate g wires :: wires) ht
    simp only [List.length_cons] at hhTail
    simp only [List.map_cons, runBinaryGates, hhval, List.length_cons]
    nlinarith

/-- Parse one output reference, rejecting short or surplus blocks. -/
def readBinaryOutput (shape : List Unit) (block wires : List Bool) : Counted (Option Bool) :=
  let parsed := splitBitPrefix shape block
  match parsed.value with
  | none => ⟨none, parsed.steps+1⟩
  | some (_, _ :: _) => ⟨none, parsed.steps+1⟩
  | some (address, []) =>
    let value := readBinaryWire wires address
    ⟨some value.value, parsed.steps+value.steps+2⟩

theorem readBinaryOutput_encode (shape : List Unit) (i : ℕ) (wires : List Bool) :
    readBinaryOutput shape (PrimeModularGates.encode shape.length i) wires =
      let value := readBinaryWire wires (PrimeModularGates.encode shape.length i)
      ⟨some value.value, 2*shape.length+3+value.steps⟩ := by
  simp only [readBinaryOutput, splitBitPrefix_encode]
  congr 1
  omega

theorem readBinaryOutput_value (shape : List Unit) (i : ℕ) (wires : List Bool) (hi : i < 2^shape.length) :
    (readBinaryOutput shape (PrimeModularGates.encode shape.length i) wires).value = some (wires.getD i false) := by
  rw [readBinaryOutput_encode]
  simp only [readBinaryWire_encode wires shape.length i hi]

theorem readBinaryOutput_steps_le (shape : List Unit) (i : ℕ) (wires : List Bool) (hi : i < 2^shape.length) :
    (readBinaryOutput shape (PrimeModularGates.encode shape.length i) wires).steps ≤
      2*shape.length+3+(5*shape.length+3)*(wires.length+1) := by
  rw [readBinaryOutput_encode]
  have h := readBinaryWire_encode_steps wires shape.length i hi
  have hm := Nat.min_le_right i wires.length
  nlinarith

/-- Output dispatch and list construction each cost one. -/
def gatherBinaryOutputs (shape : List Unit) (wires : List Bool) : List (List Bool) → Counted (Option (List Bool))
  | [] => ⟨some [], 1⟩
  | block :: blocks =>
    let head := readBinaryOutput shape block wires
    match head.value with
    | none => ⟨none, head.steps+1⟩
    | some b =>
      let tail := gatherBinaryOutputs shape wires blocks
      ⟨tail.value.map (fun bits => b :: bits), head.steps+tail.steps+2⟩

theorem gatherBinaryOutputs_value (shape : List Unit) (wires : List Bool) (refs : List ℕ)
    (h : ∀ i ∈ refs, i < 2^shape.length) :
    (gatherBinaryOutputs shape wires (refs.map (PrimeModularGates.encode shape.length))).value =
      some (readOutputs wires refs) := by
  induction refs with
  | nil => rfl
  | cons i refs ih =>
    have hi := h i (by simp)
    have ht : ∀ i ∈ refs, i < 2^shape.length := by intro i hi; exact h i (by simp [hi])
    simp only [List.map_cons, gatherBinaryOutputs, readBinaryOutput_value shape i wires hi, ih ht,
      Option.map_some, readOutputs, List.map_cons]

theorem gatherBinaryOutputs_steps_le (shape : List Unit) (wires : List Bool) (refs : List ℕ)
    (h : ∀ i ∈ refs, i < 2^shape.length) :
    (gatherBinaryOutputs shape wires (refs.map (PrimeModularGates.encode shape.length))).steps ≤
      1+refs.length*(2*shape.length+5+(5*shape.length+3)*(wires.length+1)) := by
  induction refs with
  | nil => simp [gatherBinaryOutputs]
  | cons i refs ih =>
    have hi := h i (by simp)
    have ht : ∀ i ∈ refs, i < 2^shape.length := by intro i hi; exact h i (by simp [hi])
    have hh := readBinaryOutput_steps_le shape i wires hi
    have htail := ih ht
    simp only [List.map_cons, gatherBinaryOutputs, readBinaryOutput_value shape i wires hi, List.length_cons]
    nlinarith

/-- One phase dispatch is charged between execution and gathering. -/
def runBinaryProgram (shape : List Unit) (gateBlocks outputBlocks : List (List Bool)) (wires : List Bool) :
    Counted (Option (List Bool)) :=
  let evaluated := runBinaryGates shape gateBlocks wires
  match evaluated.value with
  | none => ⟨none, evaluated.steps+1⟩
  | some state =>
    let gathered := gatherBinaryOutputs shape state outputBlocks
    ⟨gathered.value, evaluated.steps+gathered.steps+1⟩

theorem runBinaryProgram_value (shape : List Unit) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^shape.length ∧ g.right < 2^shape.length)
    (ho : ∀ i ∈ p.outputs, i < 2^shape.length) :
    (runBinaryProgram shape (p.gates.map (encodeGateBits shape.length))
      (p.outputs.map (PrimeModularGates.encode shape.length)) wires).value = some (runCompiled p wires).value := by
  simp only [runBinaryProgram, runBinaryGates_value shape p.gates wires hg,
    gatherBinaryOutputs_value shape _ p.outputs ho, runCompiled_value]

theorem runBinaryProgram_steps_le (shape : List Unit) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^shape.length ∧ g.right < 2^shape.length)
    (ho : ∀ i ∈ p.outputs, i < 2^shape.length) :
    (runBinaryProgram shape (p.gates.map (encodeGateBits shape.length))
      (p.outputs.map (PrimeModularGates.encode shape.length)) wires).steps ≤
      3+p.gates.length*(4*shape.length+10+2*(5*shape.length+3)*(wires.length+p.gates.length+1))+
        p.outputs.length*(2*shape.length+5+(5*shape.length+3)*(wires.length+p.gates.length+1)) := by
  have he := runBinaryGates_steps_le shape p.gates wires hg
  have hout := gatherBinaryOutputs_steps_le shape (eval p.gates wires) p.outputs ho
  rw [eval_length] at hout
  simp only [runBinaryProgram, runBinaryGates_value shape p.gates wires hg]
  omega

/-- Execute framed blocks with a supplied public address width. Template creation is uncharged. -/
def runEncodedNetlist (p : BitNetlist) (wires : List Bool) : Counted (Option (List Bool)) :=
  runBinaryProgram (List.replicate p.addressWidth ()) p.gateBlocks p.outputBlocks wires

theorem runEncodedNetlist_encode_value (k : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^k ∧ g.right < 2^k) (ho : ∀ i ∈ p.outputs, i < 2^k) :
    (runEncodedNetlist (encodeNetlistBits k p) wires).value = some (runCompiled p wires).value := by
  have h := runBinaryProgram_value (List.replicate k ()) p wires
    (by simpa only [List.length_replicate] using hg) (by simpa only [List.length_replicate] using ho)
  simpa only [runEncodedNetlist, encodeNetlistBits, List.length_replicate] using h

theorem runEncodedNetlist_encode_steps (k : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^k ∧ g.right < 2^k) (ho : ∀ i ∈ p.outputs, i < 2^k) :
    (runEncodedNetlist (encodeNetlistBits k p) wires).steps ≤
      3+p.gates.length*(4*k+10+2*(5*k+3)*(wires.length+p.gates.length+1))+
        p.outputs.length*(2*k+5+(5*k+3)*(wires.length+p.gates.length+1)) := by
  have h := runBinaryProgram_steps_le (List.replicate k ()) p wires
    (by simpa only [List.length_replicate] using hg) (by simpa only [List.length_replicate] using ho)
  simpa only [runEncodedNetlist, encodeNetlistBits, List.length_replicate] using h

theorem valid_netlist_reference_fit (size : ℕ) (p : CompiledWord)
    (hg : WellFormed size p.gates) (ho : ∀ i ∈ p.outputs, i < size+p.gates.length) :
    (∀ g ∈ p.gates, g.left < 2^Nat.size (size+p.gates.length) ∧ g.right < 2^Nat.size (size+p.gates.length)) ∧
      ∀ i ∈ p.outputs, i < 2^Nat.size (size+p.gates.length) := by
  have hb := Nat.lt_size_self (size+p.gates.length)
  constructor
  · intro g hmem
    have h := wellFormed_gate_global_bound size p.gates hg g hmem
    exact ⟨lt_trans h.1 hb, lt_trans h.2 hb⟩
  · intro i hi
    exact lt_trans (ho i hi) hb

/-- Materialized-word copying plus binary block execution. Compilation, encoding,
framing and public-template construction remain outside this counter. -/
def runHowellBinaryWords {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    Counted (Option (List Bool)) :=
  let input := prepareHowellInput cells
  let result := runEncodedNetlist (canonicalHowellBits N width) input.value
  ⟨result.value, input.steps+result.steps⟩

theorem runHowellBinaryWords_value {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    (runHowellBinaryWords N cells).value = some (runHowellWords N cells).value := by
  have hf := valid_netlist_reference_fit (16*width+2) (canonicalHowell N width)
    (canonicalHowell_valid N width).1 (canonicalHowell_valid N width).2
  have h := runEncodedNetlist_encode_value (Nat.size (16*width+2+(canonicalHowell N width).gates.length))
    (canonicalHowell N width) (howellInput cells) hf.1 hf.2
  simpa only [runHowellBinaryWords, runHowellWords, canonicalHowellBits, prepareHowellInput_value] using h

theorem runHowellBinaryWords_steps_le {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width) :
    let g := 9*((58*width*width+3*width)*Nat.size (N-2))+1189*width*width+3445*width+559
    let k := Nat.size (16*width+2+g)
    (runHowellBinaryWords N cells).steps ≤ 16*(width+2)+5+
      (3+g*(4*k+10+2*(5*k+3)*(16*width+2+g+1))+
        (width+1)*(2*k+5+(5*k+3)*(16*width+2+g+1))) := by
  have hf := valid_netlist_reference_fit (16*width+2) (canonicalHowell N width)
    (canonicalHowell_valid N width).1 (canonicalHowell_valid N width).2
  have h := runEncodedNetlist_encode_steps (Nat.size (16*width+2+(canonicalHowell N width).gates.length))
    (canonicalHowell N width) (howellInput cells) hf.1 hf.2
  have h' := Nat.add_le_add_left h (16*(width+2)+5)
  simpa only [runHowellBinaryWords, canonicalHowellBits, prepareHowellInput_value, prepareHowellInput_steps,
    howellInput_length, (canonicalHowell_lengths N width).1, (canonicalHowell_lengths N width).2] using h'

theorem runHowellBinaryWords_field {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → PrimeModularGates.Word width)
    (hc : 2*N ≤ 2^width) (hr : ∀ r c, PrimeModularGates.wordNat (cells r c) < N) :
    (runHowellBinaryWords N cells).value.map (decodeRecoveryBits width N) =
      some (PrimeHowell.fieldHowell (fun r c => PrimeModularGates.wordValueMod N (cells r c))) := by
  rw [runHowellBinaryWords_value, Option.map_some, runHowellWords_field cells hc hr]

end BinaryProgramExecution

end TensorBoundaryBounds.BooleanNetlist
