import Charges
import ECDLPv2.L109_CountChallenge

namespace ClockLink
open Computability IntervalLength

/-- Supply the prefix itself alongside the length charged in the cost model. -/
structure Query (p h : ℕ) where
  frame : Population.Frame p h
  bits : List Bool
  matchBits : bits.length = frame.bits

def Query.input {p h : ℕ} (q : Query p h) : ECDLP109.Inst :=
  (p, q.frame.a, q.frame.b, q.frame.x, q.frame.y, q.bits)

private theorem encodedSize (n : Num) : (encodeNum n).length = n.natSize := by
  cases n with
  | zero => rfl
  | pos m =>
    change (encodePosNum m).length = m.natSize
    induction m <;> simp only [encodePosNum, PosNum.natSize, List.length_cons, *]
    rfl

/-- In particular, zero occupies no data symbols. -/
theorem encodedWidth (n : ℕ) : (encodeNat n).length = width n := by
  rw [encodeNat, encodedSize, Num.natSize_to_nat, Num.of_natCast, Nat.cast_id]
  exact Nat.le_antisymm
    (Nat.size_le.mpr ((width_le_iff n _).mp le_rfl))
    ((width_le_iff n _).mpr (Nat.size_le.mp le_rfl))

/-- Five separators are present even when the integers or prefix are empty. -/
theorem wire {p h : ℕ} (q : Query p h) :
    (ECDLP109.enc q.input).length = Population.length q.frame := by
  simp only [Query.input, ECDLP109.enc, List.flatMap_cons, List.flatMap_nil,
    List.length_append, List.length_map, List.length_cons, List.length_nil,
    encodedWidth, q.matchBits, Population.length, full]
  omega

end ClockLink
#print axioms ClockLink.encodedWidth
#print axioms ClockLink.wire
