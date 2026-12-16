import Result

namespace CostBridge
open Factoring.Aux.Copied.PLib

/-- Execute the source accounting on concrete gates and skip continuations.
The last term of the sum for a passing test depends on the updated frame. -/
def check (v w l : ℕ) : ℕ :=
  let f : Front := ⟨.setK 10 v, .skip, .skip, .setK 3 w, .skip, .skip, .setK 1400 l⟩
  sourceFee (f.wrap (guard 1400 4 (lookup 1400 (fun _ => .skip)) .skip .skip)) (St.init [])

theorem gates : check 0 1 2 = 0 ∧ check 1 0 2 = 4 ∧ check 1 1 2 = 74 ∧
    check 1 1 3 = 72 ∧ check 1 1 4 = 64 := by decide

/-- A five-separator input has 20 transitions outside the simulator. -/
theorem tiny {u : ℕ} {out : List Bool}
    (done : Ends .skip ⟨[], [], [], [], [], []⟩ u out) :
    u = 20 + (Factoring.Aux.Sim.fullP .skip).cost
      (Factoring.Aux.SProg.initStacks [false,false,false,false,false,false]) := by
  have eq := elapsed _ _ done
  change u + 5 = 5 * 5 + (Factoring.Aux.Sim.fullP .skip).cost
    (Factoring.Aux.SProg.initStacks [false,false,false,false,false,false]) at eq
  omega

end CostBridge
#print axioms CostBridge.gates
#print axioms CostBridge.tiny
