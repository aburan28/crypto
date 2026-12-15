import Recoding
import Selector

namespace CostBridge
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/- The next two definitions are from Kaarel Kaarelson's fast-ecdlp,
d1deb5abe008e981206ed58cbd83012b6afc3740, Apache-2.0. See NOTICE.
The shift declaration has been moved into this namespace. Its body and
the dispatch declaration are checked against the upstream files at replay. -/
def shift (S : ℕ) : Cmd → Cmd
  | .skip => .skip
  | .seq s t => .seq (shift S s) (shift S t)
  | .setK x k => .setK (S + x) k
  | .copy x y => .copy (S + x) (S + y)
  | .incr x => .incr (S + x)
  | .decr x => .decr (S + x)
  | .rd x a i o => .rd (S + x) (S + a) (S + i) o
  | .wr a i o y => .wr (S + a) (S + i) o (S + y)
  | .ifLt x y s t => .ifLt (S + x) (S + y) (shift S s) (shift S t)
  | .ifZero x s t => .ifZero (S + x) (shift S s) (shift S t)
  | .loop b c body => .loop (S + b) (S + c) (shift S body)
  | .call M a => .call M (S + a)

def dispatch (leaf : ℕ → Cmd) : ℕ → Cmd
  | 0 => .skip
  | k + 1 => .seq (.setK 22 k) (.ifLt 0 22 (dispatch leaf k) (leaf k))

def lookup (o : ℕ) (leaf : ℕ → Cmd) (n : ℕ) : Cmd := shift o (dispatch leaf n)

theorem lookupShape (o : ℕ) (leaf : ℕ → Cmd) :
    Shape o (lookup o leaf) (fun k => shift o (leaf k)) := fun _ => rfl

/-- Only the syntax from the gate to the selector is fixed. The test
programs, frame operations, tree leaves and both continuations are free. -/
def program (f : Front) (leaf : ℕ → Cmd) (after long : Cmd) : Program :=
  wrapFn (f.wrap (guard 1400 threshold (lookup 1400 leaf) after long)) 2

/-- Bounds every halt of the recoded machine and exhibits a halting run.
Neither a path witness nor a terminal configuration is an assumption. -/
theorem result (f : Front) (leaf : ℕ → Cmd) (after long : Cmd) (x : Input)
    (first : (next f.check (St.init x.inner)).sc 10 ≠ 0)
    (second : (f.passed (St.init x.inner)).sc 3 ≠ 0)
    (short : (f.ready (St.init x.inner)).sc 1400 ≤ 376) :
    let p := program f leaf after long
    (∃ u out, Ends p x u out) ∧
      ∀ u out, Ends p x u out → minimum + (5*x.raw.length - 5) ≤ u := by
  intro p
  obtain ⟨u, done⟩ := reaches p x
  refine ⟨⟨u, _, done⟩, ?_⟩
  intro time out stop
  have h : minimum ≤ fee p (startingMemory x.inner) :=
    sourceBound f (lookupShape 1400 leaf) after long x.inner first second short
  have elapsedTime := elapsed p x stop
  have cost := run p x.inner
  have len : 5 ≤ x.raw.length := by
    simp only [Input.raw, wire, List.length_append, List.length_cons]
    omega
  omega

/-- Nonempty domain for the three observations for every bit input.
The arbitrary answer code can be a skip, including in this example. -/
def exampleFront : Front :=
  ⟨.setK 10 1, .skip, .skip, .setK 3 1, .skip, .skip, .setK 1400 376⟩

theorem boundary (x : Input) :
    let p := program exampleFront (fun _ => .skip) .skip .skip
    (∃ u out, Ends p x u out) ∧
      ∀ u out, Ends p x u out → minimum + (5*x.raw.length - 5) ≤ u := by
  apply result
  all_goals simp [exampleFront, Front.ready, Front.passed, next, Cmd.run, St.setSc]

end CostBridge
#print axioms CostBridge.lookupShape
#print axioms CostBridge.result
#print axioms CostBridge.boundary
