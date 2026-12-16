import Result

namespace LiteralLayout
open Factoring.Aux.Copied.PLib

/-- A partial count of instructions in the unshared layout. Count both arms
of conditionals, and ignore loops, calls and everything except array reads. -/
def weight : Cmd → ℕ
  | .rd _ a _ i => (a + 4) * i
  | .seq s t => weight s + weight t
  | .ifLt _ _ s t => weight s + weight t
  | .ifZero _ s t => weight s + weight t
  | _ => 0

end LiteralLayout
