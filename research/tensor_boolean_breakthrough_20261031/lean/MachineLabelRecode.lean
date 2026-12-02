import MachineLabelBridge

namespace TensorBoundaryBounds

open Turing

/-! # Zero-overhead structured output for the decomposition machine

The upstream machine already emits the exact fixed-width coordinate/sign
representation consumed by the collector.  Rather than composing it with a
second machine, this module gives those same bits an injective structured
output type.  The machine and its time function are reused definitionally.
-/

/-- Reusing a machine under a byte-for-byte change of output specification
adds no steps and leaves its time function definitionally unchanged. -/
def recodeTM2Output
    {α β γ αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List βΓ}
    {f : α → β} {g : α → γ}
    (M : TM2ComputableInTime ea eb f)
    (sameCode : ∀ a, eb (f a) = ec (g a)) :
    TM2ComputableInTime ea ec g where
  toTM2ComputableAux := M.toTM2ComputableAux
  time := M.time
  outputsFun a := by
    rw [← sameCode a]
    exact M.outputsFun a

@[simp] theorem recodeTM2Output_time
    {α β γ αΓ βΓ : Type}
    {ea : α → List αΓ} {eb : β → List βΓ} {ec : γ → List βΓ}
    {f : α → β} {g : α → γ}
    (M : TM2ComputableInTime ea eb f)
    (sameCode : ∀ a, eb (f a) = ec (g a)) (L : ℕ) :
    (recodeTM2Output M sameCode).time L = M.time L := rfl

/-- Decode a fixed number of unbounded coordinate/sign chunks, without yet
checking the input-dependent factor-base bound. -/
def decodeMachinePoints (width : ℕ) :
    ℕ → List Bool → Option (List (ℕ × Bool))
  | 0, bits => if bits.isEmpty then some [] else none
  | arity + 1, bits => do
      let first ← decodePointChunk width (bits.take (width + 1))
      let rest ← decodeMachinePoints width arity (bits.drop (width + 1))
      some (first :: rest)

theorem decodeMachinePoints_encodeMachineLabels {width : ℕ}
    (points : List (ℕ × Bool))
    (fits : ∀ point ∈ points, point.1 < 2 ^ width) :
    decodeMachinePoints width points.length
        ((points.map fun point =>
          encodePointChunk width point.1 point.2).flatten) = some points := by
  induction points with
  | nil => simp [decodeMachinePoints]
  | cons point points ih =>
      have point_fits : point.1 < 2 ^ width := fits point (by simp)
      have tail_fits : ∀ q ∈ points, q.1 < 2 ^ width := by
        intro q hq
        exact fits q (by simp [hq])
      simp [decodeMachinePoints, encodePointChunk_length,
        decodePointChunk_encodePointChunk, point_fits, ih tail_fits]

/-- The chunk width is recoverable from an encoded positive-arity witness. -/
def inferredPointWidth (arity : ℕ) (bits : List Bool) : ℕ :=
  bits.length / arity - 1

/-- A strict, self-describing parser: the fixed positive arity and total
length determine the coordinate width. -/
def decodeSelfDescribingPoints (arity : ℕ) (bits : List Bool) :
    Option (List (ℕ × Bool)) :=
  if arity = 0 then none
  else decodeMachinePoints (inferredPointWidth arity bits) arity bits

theorem flattened_point_chunks_length (width : ℕ)
    (points : List (ℕ × Bool)) :
    ((points.map fun point =>
      encodePointChunk width point.1 point.2).flatten).length =
        points.length * (width + 1) := by
  induction points with
  | nil => simp
  | cons point points ih =>
      simp [encodePointChunk_length, ih, Nat.add_mul, Nat.add_comm]

theorem decodeSelfDescribingPoints_encode {arity width : ℕ}
    (arity_pos : 0 < arity) (points : List (ℕ × Bool))
    (count : points.length = arity)
    (fits : ∀ point ∈ points, point.1 < 2 ^ width) :
    decodeSelfDescribingPoints arity
        ((points.map fun point =>
          encodePointChunk width point.1 point.2).flatten) = some points := by
  have width_eq : inferredPointWidth arity
      ((points.map fun point =>
        encodePointChunk width point.1 point.2).flatten) = width := by
    rw [inferredPointWidth, flattened_point_chunks_length, count]
    rw [Nat.mul_div_cancel_left _ arity_pos]
    omega
  rw [decodeSelfDescribingPoints, if_neg arity_pos.ne', width_eq, ← count]
  exact decodeMachinePoints_encodeMachineLabels points fits

/-- A witness together with the result of the strict executable parser.  The
proof field certifies that the semantic point records are recoverable from the
stored bits; it carries no extra runtime representation. -/
structure ParsedMachineWitness (arity : ℕ) where
  bits : List Bool
  points : List (ℕ × Bool)
  parsed : decodeSelfDescribingPoints arity bits = some points

/-- Canonical output code.  It deliberately matches `ECDLP.encOut`: one tag
bit followed by the original fixed-width witness bits. -/
def encodeParsedMachineOutput {arity : ℕ} :
    Option (ParsedMachineWitness arity) → List Bool
  | none => [false]
  | some witness => true :: witness.bits

/-- Executable inverse for the canonical output code. -/
def decodeParsedMachineOutput (arity : ℕ) :
    List Bool → Option (Option (ParsedMachineWitness arity))
  | [false] => some none
  | true :: bits =>
      match parsed : decodeSelfDescribingPoints arity bits with
      | none => none
      | some points => some (some ⟨bits, points, parsed⟩)
  | _ => none

/-- The executable decoder is a left inverse on every structured output. -/
theorem decodeParsedMachineOutput_encode (arity : ℕ)
    (out : Option (ParsedMachineWitness arity)) :
    decodeParsedMachineOutput arity (encodeParsedMachineOutput out) =
      some out := by
  cases out with
  | none => rfl
  | some witness =>
      rcases witness with ⟨bits, points, parsed⟩
      simp only [encodeParsedMachineOutput, decodeParsedMachineOutput]
      split
      · rename_i failed
        rw [parsed] at failed
        contradiction
      · rename_i parsedPoints success
        have samePoints : parsedPoints = points :=
          Option.some.inj (success.symm.trans parsed)
        subst parsedPoints
        rfl

/-- The new representation is a genuine encoding, not an output-specification
loophole. -/
theorem encodeParsedMachineOutput_injective (arity : ℕ) :
    Function.Injective
      (@encodeParsedMachineOutput arity) := by
  intro left right same
  cases left with
  | none =>
      cases right with
      | none => rfl
      | some right => simp [encodeParsedMachineOutput] at same
  | some left =>
      cases right with
      | none => simp [encodeParsedMachineOutput] at same
      | some right =>
          have sameBits : left.bits = right.bits := by
            simpa [encodeParsedMachineOutput] using same
          rcases left with ⟨leftBits, leftPoints, leftParsed⟩
          rcases right with ⟨rightBits, rightPoints, rightParsed⟩
          simp only at sameBits
          subst rightBits
          have samePoints : leftPoints = rightPoints :=
            Option.some.inj (leftParsed.symm.trans rightParsed)
          subst rightPoints
          rfl

/-- Every actual upstream witness is accepted by the self-describing parser;
this statement uses only membership in the executable witness language. -/
theorem decodeSelfDescribingPoints_of_mem_strings
    (n : ℕ) (x : ECDLP.Inst) (s : List Bool)
    (member : s ∈ ECDLP.strings (n + 1) x) :
    ∃ points, decodeSelfDescribingPoints (n + 1) s = some points := by
  rcases x with ⟨p, a, b, xR, yR, pre⟩
  simp only [ECDLP.strings] at member
  split at member <;> rename_i prime
  · let B := sInf {B | p ≤ B ^ (n + 1)}
    let W : WeierstrassCurve (ZMod p) := ⟨0, 0, 0, a, b⟩
    let xy : W.toAffine.Point → ZMod p × ZMod p := fun P =>
      match P with
      | .zero => (0, 0)
      | .some x y _ => (x, y)
    rcases member with ⟨_, P, encoded, _, coordinateBounds, _⟩
    let points : List (ℕ × Bool) := List.ofFn fun i =>
      ((xy (P i)).1.val, decide ((p - 1) / 2 < (xy (P i)).2.val))
    refine ⟨points, ?_⟩
    rw [← encoded]
    change decodeSelfDescribingPoints (n + 1)
      ((List.ofFn fun i => encodePointChunk (Nat.size B)
        (xy (P i)).1.val
        (decide ((p - 1) / 2 < (xy (P i)).2.val))).flatten) =
        some points
    have count : points.length = n + 1 := by simp [points]
    have fits : ∀ point ∈ points, point.1 < 2 ^ Nat.size B := by
      intro point point_mem
      simp only [points, List.mem_ofFn] at point_mem
      obtain ⟨i, rfl⟩ := point_mem
      exact (coordinateBounds i).2.trans_le (Nat.lt_size_self B).le
    simpa [points, List.map_ofFn, Function.comp_def] using
      (decodeSelfDescribingPoints_encode (arity := n + 1)
        (width := Nat.size B) (by omega) points count fits)
  · simp at member

/-- Package a successful strict parse. -/
def parseMachineWitness (arity : ℕ) (bits : List Bool) :
    Option (ParsedMachineWitness arity) :=
  match parsed : decodeSelfDescribingPoints arity bits with
  | none => none
  | some points => some ⟨bits, points, parsed⟩

theorem encodeParsedMachineOutput_parseMachineWitness
    (arity : ℕ) (bits : List Bool)
    (succeeds : ∃ points,
      decodeSelfDescribingPoints arity bits = some points) :
    encodeParsedMachineOutput (parseMachineWitness arity bits) =
      true :: bits := by
  unfold parseMachineWitness
  split
  · rename_i failed
    obtain ⟨points, success⟩ := succeeds
    rw [success] at failed
    contradiction
  · rfl

/-- The structured value represented by the upstream least-witness bits. -/
noncomputable def parsedLexLeast (n : ℕ) (x : ECDLP.Inst) :
    Option (ParsedMachineWitness (n + 1)) :=
  (ECDLP.lexLeast (n + 1) x).bind (parseMachineWitness (n + 1))

/-- The structured output has exactly the original machine code. -/
theorem encodeParsedMachineOutput_parsedLexLeast (n : ℕ)
    (x : ECDLP.Inst) :
    encodeParsedMachineOutput (parsedLexLeast n x) =
      ECDLP.encOut (ECDLP.lexLeast (n + 1) x) := by
  classical
  cases result : ECDLP.lexLeast (n + 1) x with
  | none => simp [parsedLexLeast, result, encodeParsedMachineOutput, ECDLP.encOut]
  | some bits =>
      have member := lexLeast_some_mem_strings (n + 1) x bits result
      obtain ⟨points, parsed⟩ :=
        decodeSelfDescribingPoints_of_mem_strings n x bits member
      unfold parsedLexLeast
      rw [result]
      simp only [Option.bind_some]
      rw [encodeParsedMachineOutput_parseMachineWitness]
      · rfl
      · exact ⟨points, parsed⟩

/-- A successful structured output contains exactly the raw witness bits
returned by `lexLeast`. -/
theorem parsedLexLeast_some_bits (n : ℕ) (x : ECDLP.Inst)
    (witness : ParsedMachineWitness (n + 1))
    (answer : parsedLexLeast n x = some witness) :
    ECDLP.lexLeast (n + 1) x = some witness.bits := by
  have sameCode := encodeParsedMachineOutput_parsedLexLeast n x
  rw [answer] at sameCode
  cases result : ECDLP.lexLeast (n + 1) x with
  | none =>
      rw [result] at sameCode
      simp [encodeParsedMachineOutput, ECDLP.encOut] at sameCode
  | some bits =>
      rw [result] at sameCode
      have sameBits : witness.bits = bits := by
        simpa [encodeParsedMachineOutput, ECDLP.encOut] using sameCode
      simp [sameBits]

/-- The structured machine output feeds the direct-label collector row theorem
without any further representation assumption. -/
theorem parsedLexLeast_row_sound {p : ℕ} [Fact p.Prime]
    (n a b : ℕ) (R : (ECDLP.L51.Wc p a b).toAffine.Point)
    (R_nonzero : R ≠ 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    (witness : ParsedMachineWitness (n + 1))
    (answer : parsedLexLeast n
      (p, a, b, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, []) = some witness) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    ∃ labels : Fin (n + 1) → Fin (2 * B),
      decodeMachineLabels B (Nat.size B) (n + 1) witness.bits =
          some (List.ofFn labels) ∧
        ∑ j, pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B
          (labels j) = R := by
  apply decodeMachineLabels_of_lexLeast n a b R R_nonzero nonsingular
    witness.bits
  exact parsedLexLeast_some_bits n
    (p, a, b, (ECDLP.L30.coord _ R).1.val,
      (ECDLP.L30.coord _ R).2.val, []) witness answer

/-- The already checked upstream machine therefore computes recoverable
coordinate/sign records with no time overhead. -/
noncomputable def recodeLexLeastMachine (n : ℕ)
    (M : TM2ComputableInTime ECDLP.enc ECDLP.encOut
      (ECDLP.lexLeast (n + 1))) :
    TM2ComputableInTime ECDLP.enc encodeParsedMachineOutput
      (parsedLexLeast n) :=
  recodeTM2Output M fun x =>
    (encodeParsedMachineOutput_parsedLexLeast n x).symm

@[simp] theorem recodeLexLeastMachine_time (n : ℕ)
    (M : TM2ComputableInTime ECDLP.enc ECDLP.encOut
      (ECDLP.lexLeast (n + 1))) (L : ℕ) :
    (recodeLexLeastMachine n M).time L = M.time L := rfl

/-- End-to-end preservation of the upstream `2^(L/k)`-for-every-`k` bound
for the injectively encoded, executable structured output. -/
theorem parsed_decomposition_machine_subexponential (n : ℕ) :
    ∃ M : TM2ComputableInTime ECDLP.enc encodeParsedMachineOutput
        (parsedLexLeast n),
      (∀ k, Finite (M.tm.Γ k)) ∧
      ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L,
        M.time L ≤ C * 2 ^ (L / k) := by
  obtain ⟨M, finiteAlphabet, bound⟩ :=
    canonical_decomposition_machine_subexponential (n + 1)
  refine ⟨recodeLexLeastMachine n M, finiteAlphabet, ?_⟩
  intro k k_pos
  obtain ⟨C, hC⟩ := bound k k_pos
  exact ⟨C, hC⟩

end TensorBoundaryBounds
