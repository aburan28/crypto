import MachineBooleanNetlist

/-!
End-to-end toy collector handoff control. Generate input with the native
`../end_to_end_control.rs`; run from this package with
`lake env lean --run HowellEndToEndControl.lean FIXTURES`.

Each line contains a claimed scalar and sixteen collected row entries. The
native fixture producer validates point relations and final scalar recovery.
This control checks both the existing field Howell implementation and its
compiled Boolean netlist. The array evaluator below is a test-only simulator,
not the costed binary-reference executor or a formal array-runtime refinement.
No production relation-engine or physical-runtime claim follows.
-/

open TensorBoundaryBounds
open TensorBoundaryBounds.BooleanNetlist
open TensorBoundaryBounds.PrimeModularGates

local instance : Fact (Nat.Prime 19) := ⟨by decide⟩

/-- Test-only simulator using an array in oldest-first storage order. -/
def simulateNetlist (program : CompiledWord) (input : List Bool) : List Bool := Id.run do
  let read := fun (w : Array Bool) i =>
    if i < w.size then w[w.size-1-i]?.getD false else false
  let mut wires := input.reverse.toArray
  for gate in program.gates do
    wires := wires.push (gate.op.apply (read wires gate.left) (read wires gate.right))
  return program.outputs.map (read wires)

def main (args : List String) : IO Unit := do
  let [path] := args | throw (IO.userError "expected fixture file")
  let text ← IO.FS.readFile path
  let lines := text.splitOn "\n" |>.filter (· != "")
  if lines.length != 18 then throw (IO.userError "expected all 18 nonzero targets")
  let program := canonicalHowell 19 6
  IO.eprintln s!"constructed {program.gates.length} gates"
  let mut seen : List Nat := []
  for line in lines do
    let values ← (line.splitOn " ").mapM fun s =>
      match s.toNat? with
      | some n => pure n
      | none => throw (IO.userError "invalid integer")
    let expected :: entries := values | throw (IO.userError "missing output")
    if expected == 0 || expected ≥ 19 || seen.contains expected then
      throw (IO.userError "invalid or repeated target scalar")
    if entries.length != 16 || entries.any (· ≥ 19) then
      throw (IO.userError "expected sixteen reduced residues")
    let data := entries.toArray
    let fieldCells : Fin 4 → Fin 4 → ZMod 19 := fun r c =>
      (data[r.val*4+c.val]?.getD 0 : Nat)
    let fieldResult := PrimeHowell.fieldHowell fieldCells
    if fieldResult.map ZMod.val != some expected then
      throw (IO.userError s!"field Howell mismatch for scalar {expected}")
    let cells : Fin 4 → Fin 4 → Word 6 := fun r c =>
      ofNatWord 6 (data[r.val*4+c.val]?.getD 0)
    let bits := simulateNetlist program (howellInput cells)
    if bits.length != 7 || bits.getD 6 true || decode (bits.take 6) != expected then
      throw (IO.userError s!"compiled Howell mismatch for scalar {expected}")
    seen := expected :: seen
    IO.println s!"checked field and compiled Howell scalar={expected}"
  IO.println "PASS: all 18 coordinate-generated targets agree with field Howell and the compiled netlist"
