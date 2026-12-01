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
end TensorBoundaryBounds.BooleanNetlist
