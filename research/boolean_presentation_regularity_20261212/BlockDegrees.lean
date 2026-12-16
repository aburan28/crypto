import Std

/-! Four vertex coordinates occupy bits 0..3. The two product coordinates
occupy bits 4 and 5. The first edge is 0011, the second 1100 or 0101. -/
namespace BlockDegrees

def wt (m : Nat) : Nat :=
  ((List.range 6).filter fun i => m.testBit i).length

def support (edge m : Nat) : Nat :=
  (m &&& 15) ||| (if m.testBit 4 then 3 else 0) ||| (if m.testBit 5 then edge else 0)

def survives (edge m : Nat) : Bool :=
  let vertices := m &&& 15
  vertices &&& 3 != 3 && vertices &&& edge != edge &&
    (!m.testBit 4 || vertices &&& 3 == 0) &&
    (!m.testBit 5 || vertices &&& edge == 0)

def listed (edge : Nat) : List Nat :=
  ((List.range 64).filter (survives edge)).map wt

def full (edge : Nat) : List Nat :=
  (List.range 16).map fun v =>
    (((List.range 64).filter fun m => support edge m == v).map wt).foldl min 7

def counts (ds : List Nat) : List Nat :=
  (List.range 8).map fun d => ds.count d

set_option maxRecDepth 8192
set_option maxHeartbeats 4000000

theorem block_series :
    counts (full 12) = [1,6,9,0,0,0,0,0] ∧
    counts (listed 12) = [1,6,9,0,0,0,0,0] ∧
    counts (full 5) = [1,6,7,2,0,0,0,0] ∧
    counts (listed 5) = [1,6,9,4,0,0,0,0] := by decide +kernel

/-- A degree in r blocks is a sum of r choices from the one-block list. -/
def Attainable (ds : List Nat) : Nat → Nat → Prop
  | 0, d => d = 0
  | r+1, d => ∃ a ∈ ds, ∃ b, Attainable ds r b ∧ d = a+b

def Peak (ds : List Nat) (r d : Nat) : Prop :=
  Attainable ds r d ∧ ∀ e, Attainable ds r e → e ≤ d

theorem repeat_peak (ds : List Nat) (m : Nat)
    (mem : m ∈ ds) (bound : ∀ a ∈ ds, a ≤ m) (r : Nat) :
    Peak ds r (m*r) := by
  induction r with
  | zero =>
    simp [Peak, Attainable]
  | succ r ih =>
    rw [Nat.mul_succ, Nat.add_comm (m*r) m]
    refine ⟨?_, ?_⟩
    · rw [Attainable]
      exact ⟨m, mem, m*r, ih.1, rfl⟩
    intro e he
    rw [Attainable] at he
    obtain ⟨a, ha, b, hb, rfl⟩ := he
    exact Nat.add_le_add (bound a ha) (ih.2 b hb)

theorem block_peaks (r : Nat) :
    Peak (full 12) r (2*r) ∧ Peak (listed 12) r (2*r) ∧
    Peak (full 5) r (3*r) ∧ Peak (listed 5) r (3*r) := by
  refine ⟨repeat_peak _ _ ?_ ?_ r, repeat_peak _ _ ?_ ?_ r,
    repeat_peak _ _ ?_ ?_ r, repeat_peak _ _ ?_ ?_ r⟩
  all_goals decide +kernel

#print axioms block_series
#print axioms repeat_peak
#print axioms block_peaks
end BlockDegrees
