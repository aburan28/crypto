module

public import PacketPolynomialSemantics
public import PacketTableNativeWitness

@[expose] public section

/-!
# Executable coordinate replay for packet-table entries

The native `expected_entry` loop operates on canonical natural-number
coordinates and repeatedly applies addition, subtraction, multiplication, and
powering in the extension ring.  This module defines executable natural-number
versions of those operations and proves that power-basis decoding preserves
them.  The resulting interface is the arithmetic layer needed before replaying
the row-choice and outgoing-mode loops themselves.
-/

namespace Curve25519PacketTableNativeReplay

open Curve25519ExtensionRingModel
open Curve25519PacketPolynomialDataArtifact
open Curve25519PacketTableNativeWitness

/-- Executable all-zero coordinate vector. -/
def naturalZeroCoordinates (degree : ℕ) : Fin degree → ℕ := fun _ => 0

/-- Executable power-basis coordinate vector for one. -/
def naturalOneCoordinates (degree : ℕ) : Fin degree → ℕ := fun index =>
  if index.val = 0 then 1 else 0

/-- Coordinatewise addition with canonical representatives modulo the native
coefficient modulus. -/
def naturalAddCoordinates (precision degree : ℕ)
    (left right : Fin degree → ℕ) : Fin degree → ℕ := fun index =>
  (left index + right index) % (2 ^ precision)

/-- Coordinatewise subtraction with canonical representatives modulo the
native coefficient modulus. -/
def naturalSubCoordinates (precision degree : ℕ)
    (left right : Fin degree → ℕ) : Fin degree → ℕ := fun index =>
  (left index + 2 ^ precision - right index % (2 ^ precision)) %
    (2 ^ precision)

/-- Executable multiplication reuses the already proved source-shaped natural
convolution and descending-reduction replay. -/
def naturalMulCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (left right : Fin degree → ℕ) : Fin degree → ℕ :=
  naturalProductCoordinates precision degree lowerCoefficient left right

/-- Executable repeated-squaring-independent powering, matching the semantic
result of the native ring power operation. -/
def naturalPowCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (base : Fin degree → ℕ) : ℕ → Fin degree → ℕ
  | 0 => naturalOneCoordinates degree
  | exponent + 1 =>
      naturalMulCoordinates precision degree lowerCoefficient
        (naturalPowCoordinates precision degree lowerCoefficient base exponent)
        base

/-- Decoding the executable zero vector gives zero in the quotient ring. -/
theorem decode_naturalZeroCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool) :
    decodeSerialized precision degree lowerCoefficient
        (naturalZeroCoordinates degree) = 0 := by
  simp [decodeSerialized, decodePowerBasis, naturalZeroCoordinates]

/-- For positive degree, decoding the executable one vector gives one in the
quotient ring. -/
theorem decode_naturalOneCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (naturalOneCoordinates degree) = 1 := by
  let zero : Fin degree := ⟨0, hdegree⟩
  rw [decodeSerialized, decodePowerBasis]
  calc
    (∑ index,
      AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
          (naturalOneCoordinates degree index) *
        AdjoinRoot.root (binaryPolynomial precision degree lowerCoefficient) ^
          (index : ℕ)) =
        AdjoinRoot.of (binaryPolynomial precision degree lowerCoefficient)
            (naturalOneCoordinates degree zero) *
          AdjoinRoot.root (binaryPolynomial precision degree lowerCoefficient) ^
            (zero : ℕ) := by
      apply Finset.sum_eq_single zero
      · intro index _ hindex
        have hne : index.val ≠ 0 := by
          intro hzero
          apply hindex
          exact Fin.ext hzero
        simp [naturalOneCoordinates, hne]
      · simp
    _ = 1 := by simp [zero, naturalOneCoordinates]

/-- Decoding coordinatewise modular addition gives quotient-ring addition. -/
theorem decode_naturalAddCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (left right : Fin degree → ℕ) :
    decodeSerialized precision degree lowerCoefficient
        (naturalAddCoordinates precision degree left right) =
      decodeSerialized precision degree lowerCoefficient left +
        decodeSerialized precision degree lowerCoefficient right := by
  rw [decodeSerialized, decodeSerialized, decodeSerialized]
  have hcoordinates :
      (fun index =>
        (naturalAddCoordinates precision degree left right index :
          ZMod (2 ^ precision))) =
        fun index => (left index : ZMod (2 ^ precision)) + right index := by
    funext index
    simp [naturalAddCoordinates, ZMod.natCast_mod]
  rw [hcoordinates]
  exact decodePowerBasis_add precision degree lowerCoefficient _ _

private theorem naturalSubCoordinate_cast
    (precision value coefficient : ℕ) :
    ((((value + 2 ^ precision - coefficient % (2 ^ precision)) %
        2 ^ precision : ℕ) : ZMod (2 ^ precision))) =
      (value : ZMod (2 ^ precision)) - coefficient := by
  rw [ZMod.natCast_mod]
  have hcoefficient : coefficient % (2 ^ precision) < 2 ^ precision :=
    Nat.mod_lt _ (by positivity)
  have hle : coefficient % (2 ^ precision) ≤ value + 2 ^ precision := by omega
  rw [Nat.cast_sub hle, Nat.cast_add]
  simp [ZMod.natCast_mod]

/-- Decoding coordinatewise modular subtraction gives quotient-ring
subtraction. -/
theorem decode_naturalSubCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (left right : Fin degree → ℕ) :
    decodeSerialized precision degree lowerCoefficient
        (naturalSubCoordinates precision degree left right) =
      decodeSerialized precision degree lowerCoefficient left -
        decodeSerialized precision degree lowerCoefficient right := by
  rw [decodeSerialized, decodeSerialized, decodeSerialized]
  have hcoordinates :
      (fun index =>
        (naturalSubCoordinates precision degree left right index :
          ZMod (2 ^ precision))) =
        fun index => (left index : ZMod (2 ^ precision)) - right index := by
    funext index
    exact naturalSubCoordinate_cast precision (left index) (right index)
  rw [hcoordinates]
  simp only [sub_eq_add_neg]
  rw [decodePowerBasis_add, decodePowerBasis_neg]

/-- Decoding the executable natural multiplication replay gives multiplication
in the quotient ring. -/
theorem decode_naturalMulCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (left right : Fin degree → ℕ) (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (naturalMulCoordinates precision degree lowerCoefficient left right) =
      decodeSerialized precision degree lowerCoefficient left *
        decodeSerialized precision degree lowerCoefficient right := by
  rw [decodeSerialized, decodeSerialized, decodeSerialized]
  have hcoordinates :
      (fun index =>
        (naturalMulCoordinates precision degree lowerCoefficient left right index :
          ZMod (2 ^ precision))) =
        nativeProductCoordinates precision degree lowerCoefficient
          (fun index => (left index : ZMod (2 ^ precision)))
          (fun index => (right index : ZMod (2 ^ precision))) := by
    funext index
    exact naturalProductCoordinates_cast precision degree lowerCoefficient
      left right index
  rw [hcoordinates]
  exact decodeNativeProductCoordinates precision degree lowerCoefficient _ _ hdegree

/-- Decoding executable natural-coordinate powering gives quotient-ring
powering. -/
theorem decode_naturalPowCoordinates
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (base : Fin degree → ℕ) (hdegree : 0 < degree) (exponent : ℕ) :
    decodeSerialized precision degree lowerCoefficient
        (naturalPowCoordinates precision degree lowerCoefficient base exponent) =
      decodeSerialized precision degree lowerCoefficient base ^ exponent := by
  induction exponent with
  | zero =>
      simpa [naturalPowCoordinates] using
        decode_naturalOneCoordinates precision degree lowerCoefficient hdegree
  | succ exponent ih =>
      rw [naturalPowCoordinates,
        decode_naturalMulCoordinates precision degree lowerCoefficient _ _ hdegree,
        ih, pow_succ]

/-- Two-row, one-incoming-mode coefficient used as the first bounded
row-choice replay: exactly one row selects the incoming mode. -/
def naturalTwoRowCoefficient
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (constant0 constant1 incoming0 incoming1 : Fin degree → ℕ) :
    Fin degree → ℕ :=
  naturalAddCoordinates precision degree
    (naturalMulCoordinates precision degree lowerCoefficient incoming0 constant1)
    (naturalMulCoordinates precision degree lowerCoefficient constant0 incoming1)

/-- The bounded fixture then multiplies the row-choice coefficient by one
outgoing source form raised to its requested exponent. -/
def naturalTwoRowExpectedEntry
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (constant0 constant1 incoming0 incoming1 outgoing : Fin degree → ℕ)
    (exponent : ℕ) : Fin degree → ℕ :=
  naturalMulCoordinates precision degree lowerCoefficient
    (naturalTwoRowCoefficient precision degree lowerCoefficient
      constant0 constant1 incoming0 incoming1)
    (naturalPowCoordinates precision degree lowerCoefficient outgoing exponent)

/-- The exact bounded row-choice replay decodes to the same coefficient and
outgoing-power expression used by `expected_entry`. -/
theorem decode_naturalTwoRowExpectedEntry
    (precision degree : ℕ) (lowerCoefficient : Fin degree → Bool)
    (constant0 constant1 incoming0 incoming1 outgoing : Fin degree → ℕ)
    (exponent : ℕ) (hdegree : 0 < degree) :
    decodeSerialized precision degree lowerCoefficient
        (naturalTwoRowExpectedEntry precision degree lowerCoefficient
          constant0 constant1 incoming0 incoming1 outgoing exponent) =
      ((decodeSerialized precision degree lowerCoefficient incoming0 *
          decodeSerialized precision degree lowerCoefficient constant1) +
        (decodeSerialized precision degree lowerCoefficient constant0 *
          decodeSerialized precision degree lowerCoefficient incoming1)) *
        decodeSerialized precision degree lowerCoefficient outgoing ^ exponent := by
  rw [naturalTwoRowExpectedEntry,
    decode_naturalMulCoordinates precision degree lowerCoefficient _ _ hdegree,
    naturalTwoRowCoefficient,
    decode_naturalAddCoordinates,
    decode_naturalMulCoordinates precision degree lowerCoefficient _ _ hdegree,
    decode_naturalMulCoordinates precision degree lowerCoefficient _ _ hdegree,
    decode_naturalPowCoordinates precision degree lowerCoefficient _ hdegree]

/-! ## Exact bounded arithmetic fixture -/

/-- Degree-two lower polynomial used by the bounded replay fixture. -/
def boundedFixtureLowerCoefficient (_ : Fin 2) : Bool := true

/-- Compact constructor for the two-coordinate fixture inputs. -/
def boundedFixtureCoordinates (constant linear : ℕ) : Fin 2 → ℕ := fun index =>
  [constant, linear].getD index.val 0

/-- A fully executable two-row expected-entry fixture over modulus eight. -/
def boundedFixtureExpectedEntry : Fin 2 → ℕ :=
  naturalTwoRowExpectedEntry 3 2 boundedFixtureLowerCoefficient
    (boundedFixtureCoordinates 1 2)
    (boundedFixtureCoordinates 3 1)
    (boundedFixtureCoordinates 2 4)
    (boundedFixtureCoordinates 5 1)
    (boundedFixtureCoordinates 6 3)
    2

/-- Base-two digit selected for one row by the fixture's mixed-radix assignment
counter. Choice zero is the local constant and choice one is the sole active
incoming mode. -/
def boundedFixtureChoiceDigit (choices : ℕ) (row : Fin 2) : ℕ :=
  choices / 2 ^ row.val % 2

/-- Row-indexed local constants for the bounded loop replay. -/
def boundedFixtureConstant (row : Fin 2) : Fin 2 → ℕ :=
  if row.val = 0 then boundedFixtureCoordinates 1 2
  else boundedFixtureCoordinates 3 1

/-- Row-indexed coefficients of the single active incoming mode. -/
def boundedFixtureIncoming (row : Fin 2) : Fin 2 → ℕ :=
  if row.val = 0 then boundedFixtureCoordinates 2 4
  else boundedFixtureCoordinates 5 1

/-- Count the incoming-mode selections exactly as the native loop's `counts`
array does for the one-mode fixture. -/
def boundedFixtureIncomingCount (choices : ℕ) : ℕ :=
  ((List.finRange 2).filter fun row =>
    boundedFixtureChoiceDigit choices row = 1).length

/-- Multiply the two row factors selected by one mixed-radix assignment. -/
def boundedFixtureChoiceProduct (choices : ℕ) : Fin 2 → ℕ :=
  (List.finRange 2).foldl (fun product row =>
    naturalMulCoordinates 3 2 boundedFixtureLowerCoefficient product
      (if boundedFixtureChoiceDigit choices row = 0 then
        boundedFixtureConstant row
      else boundedFixtureIncoming row))
    (naturalOneCoordinates 2)

/-- Sum precisely the assignments whose incoming count equals the requested
exponent one. -/
def boundedFixtureLoopCoefficient : Fin 2 → ℕ :=
  (List.range (2 ^ 2)).foldl (fun coefficient choices =>
    if boundedFixtureIncomingCount choices = 1 then
      naturalAddCoordinates 3 2 coefficient
        (boundedFixtureChoiceProduct choices)
    else coefficient)
    (naturalZeroCoordinates 2)

/-- Full bounded loop replay, including the distinct outgoing form at exponent
two. -/
def boundedFixtureLoopExpectedEntry : Fin 2 → ℕ :=
  naturalMulCoordinates 3 2 boundedFixtureLowerCoefficient
    boundedFixtureLoopCoefficient
    (naturalPowCoordinates 3 2 boundedFixtureLowerCoefficient
      (boundedFixtureCoordinates 6 3) 2)

/-- The mixed-radix counter accepts exactly the two assignments selecting the
incoming mode on one row and the local constant on the other. -/
theorem boundedFixtureAcceptedChoices :
    (List.range (2 ^ 2)).filter
      (fun choices => boundedFixtureIncomingCount choices = 1) = [1, 2] := by
  decide

/-- The direct mixed-radix loop is coordinate-for-coordinate equal to the
closed two-row coefficient formula. -/
theorem boundedFixtureLoopExpectedEntry_eq :
    boundedFixtureLoopExpectedEntry = boundedFixtureExpectedEntry := by
  decide

/-- Kernel computation of both retained coordinates for the bounded fixture. -/
theorem boundedFixtureExpectedEntry_values :
    List.ofFn boundedFixtureExpectedEntry = [6, 7] := by
  decide

/-- Consequently the direct mixed-radix loop computes the same two canonical
coordinates. -/
theorem boundedFixtureLoopExpectedEntry_values :
    List.ofFn boundedFixtureLoopExpectedEntry = [6, 7] := by
  rw [boundedFixtureLoopExpectedEntry_eq,
    boundedFixtureExpectedEntry_values]

/-- Both computed fixture coordinates are canonical representatives modulo
eight. -/
theorem boundedFixtureExpectedEntry_canonical :
    ∀ index, boundedFixtureExpectedEntry index < 2 ^ 3 := by
  decide

/-- The concrete fixture is an exact instance of the proved two-row native
replay semantics. -/
theorem boundedFixtureExpectedEntry_decodes :
    decodeSerialized 3 2 boundedFixtureLowerCoefficient
        boundedFixtureExpectedEntry =
      ((decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 2 4) *
        decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 3 1)) +
      (decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 1 2) *
        decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 5 1))) *
      decodeSerialized 3 2 boundedFixtureLowerCoefficient
        (boundedFixtureCoordinates 6 3) ^ 2 := by
  exact decode_naturalTwoRowExpectedEntry 3 2 boundedFixtureLowerCoefficient
    (boundedFixtureCoordinates 1 2)
    (boundedFixtureCoordinates 3 1)
    (boundedFixtureCoordinates 2 4)
    (boundedFixtureCoordinates 5 1)
    (boundedFixtureCoordinates 6 3) 2 (by decide)

/-- The direct mixed-radix loop reaches the same quotient-ring endpoint. -/
theorem boundedFixtureLoopExpectedEntry_decodes :
    decodeSerialized 3 2 boundedFixtureLowerCoefficient
        boundedFixtureLoopExpectedEntry =
      ((decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 2 4) *
        decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 3 1)) +
      (decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 1 2) *
        decodeSerialized 3 2 boundedFixtureLowerCoefficient
          (boundedFixtureCoordinates 5 1))) *
      decodeSerialized 3 2 boundedFixtureLowerCoefficient
        (boundedFixtureCoordinates 6 3) ^ 2 := by
  rw [boundedFixtureLoopExpectedEntry_eq]
  exact boundedFixtureExpectedEntry_decodes

/-! ## Conditional three-edge native projection import -/

/-- The committed native projection contains exactly 463 natural-number
fields. -/
theorem conditionalPacketBundleWitnessNumbers_length :
    conditionalPacketBundleWitnessNumbers.length = 463 := by
  set_option maxRecDepth 10000 in
    decide

/-- Typed conditional-certificate packet bundle obtained through the checked
joint importer. -/
def conditionalPacketBundle : PacketPolynomialDataBundle :=
  (parsePacketPolynomialDataBundle
    conditionalPacketBundleWitnessNumbers).getD default

/-- The exact committed projection passes the complete joint parser. -/
theorem conditionalPacketBundle_parsed :
    parsePacketPolynomialDataBundle conditionalPacketBundleWitnessNumbers =
      some conditionalPacketBundle := by
  set_option maxHeartbeats 1000000 in
    set_option maxRecDepth 10000 in
      decide

/-- Successful native-fixture import supplies the complete alignment contract
without assuming any table-value semantics. -/
theorem conditionalPacketBundle_valid : conditionalPacketBundle.Valid :=
  parsePacketPolynomialDataBundle_valid conditionalPacketBundle_parsed

/-- The imported fixture has the native degree, precision, packet, mode, and
matrix-entry dimensions used by the conditional control. -/
theorem conditionalPacketBundle_context :
    conditionalPacketBundle.data.degree = 4 ∧
      conditionalPacketBundle.data.precision = 5 ∧
      conditionalPacketBundle.data.packetCount = 2 ∧
      conditionalPacketBundle.data.modeCount = 2 ∧
      conditionalPacketBundle.data.weightCount = 8 := by
  set_option maxHeartbeats 1000000 in
    set_option maxRecDepth 10000 in
      decide

end Curve25519PacketTableNativeReplay
