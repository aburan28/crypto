import MachinePrimeHowellFermatInverse

/-!
# Boolean-gate implementation of prime-modulus multiplication

This file refines modular multiplication into explicit fixed-width Boolean
circuits.  The full-adder and word layer is a cleaned extraction of the
repository-history proof at commit `d96ab324b559024e40a92cc4e9de5729bc08827d`.
The new prime-modulus layer uses one-subtraction modular addition and a
double-and-add multiplier.

Only emitted XOR/AND/OR gates are counted.  Input bit extraction, list storage,
indexing, allocation, and conversion remain separate costs.
-/

namespace TensorBoundaryBounds.PrimeModularGates

/-- A circuit result paired with its emitted Boolean-gate count. -/
structure Gated (α : Type*) where
  value : α
  gates : ℕ

def emitXor (a b : Bool) : Gated Bool := ⟨a ^^ b, 1⟩
def emitAnd (a b : Bool) : Gated Bool := ⟨a && b, 1⟩
def emitOr (a b : Bool) : Gated Bool := ⟨a || b, 1⟩

/-- Standard five-gate full adder: two XOR, two AND, and one OR. -/
def fullAdder (a b carry : Bool) : Gated (Bool × Bool) :=
  let p := emitXor a b
  let sum := emitXor p.value carry
  let g := emitAnd a b
  let h := emitAnd p.value carry
  let nextCarry := emitOr g.value h.value
  ⟨(sum.value, nextCarry.value),
    p.gates + sum.gates + g.gates + h.gates + nextCarry.gates⟩

theorem fullAdder_identity (a b carry : Bool) :
    a.toNat + b.toNat + carry.toNat =
      (fullAdder a b carry).value.1.toNat +
        2 * (fullAdder a b carry).value.2.toNat := by
  cases a <;> cases b <;> cases carry <;> decide

@[simp] theorem fullAdder_gates (a b carry : Bool) :
    (fullAdder a b carry).gates = 5 := by
  rfl

/-- Decode an LSB-first Boolean word. -/
def decode : List Bool → ℕ
  | [] => 0
  | b :: bits => b.toNat + 2 * decode bits

theorem decode_bound (bits : List Bool) : decode bits < 2 ^ bits.length := by
  induction bits with
  | nil => decide
  | cons b bits ih =>
      cases b <;>
        simp only [decode, Bool.toNat_false, Bool.toNat_true, List.length_cons,
          pow_succ] <;> omega

/-- LSB-first ripple addition.  The arithmetic theorems admit equal-length
inputs and retain the final carry. -/
def ripple : Bool → List Bool → List Bool → Gated (List Bool × Bool)
  | carry, [], [] => ⟨([], carry), 0⟩
  | carry, a :: as, b :: bs =>
      let head := fullAdder a b carry
      let tail := ripple head.value.2 as bs
      ⟨(head.value.1 :: tail.value.1, tail.value.2),
        head.gates + tail.gates⟩
  | carry, _, _ => ⟨([], carry), 0⟩

theorem ripple_length (carry : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    (ripple carry xs ys).value.1.length = xs.length := by
  induction xs generalizing ys carry with
  | nil =>
      cases ys with
      | nil => rfl
      | cons _ _ => simp at hLength
  | cons a as ih =>
      cases ys with
      | nil => simp at hLength
      | cons b bs =>
          have hTail : as.length = bs.length := Nat.succ.inj hLength
          have h := ih (carry := (fullAdder a b carry).value.2)
            (ys := bs) hTail
          simpa only [ripple, List.length_cons] using congrArg Nat.succ h

theorem ripple_identity (carry : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    decode (ripple carry xs ys).value.1 +
        2 ^ xs.length * (ripple carry xs ys).value.2.toNat =
      decode xs + decode ys + carry.toNat := by
  induction xs generalizing ys carry with
  | nil =>
      cases ys with
      | nil => simp [ripple, decode]
      | cons _ _ => simp at hLength
  | cons a as ih =>
      cases ys with
      | nil => simp at hLength
      | cons b bs =>
          have hTail : as.length = bs.length := Nat.succ.inj hLength
          have hInd := ih (carry := (fullAdder a b carry).value.2)
            (ys := bs) hTail
          have hHead := fullAdder_identity a b carry
          simp only [ripple, decode, List.length_cons, pow_succ]
          nlinarith [hInd, hHead]

theorem ripple_gates (carry : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    (ripple carry xs ys).gates = 5 * xs.length := by
  induction xs generalizing ys carry with
  | nil =>
      cases ys with
      | nil => rfl
      | cons _ _ => simp at hLength
  | cons a as ih =>
      cases ys with
      | nil => simp at hLength
      | cons b bs =>
          have hTail : as.length = bs.length := Nat.succ.inj hLength
          have hInd := ih (carry := (fullAdder a b carry).value.2)
            (ys := bs) hTail
          simp only [ripple, fullAdder_gates, hInd, List.length_cons]
          omega

theorem ripple_residue (carry : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    decode (ripple carry xs ys).value.1 =
      (decode xs + decode ys + carry.toNat) % (2 ^ xs.length) := by
  have hIdentity := ripple_identity carry xs ys hLength
  have hBound := decode_bound (ripple carry xs ys).value.1
  rw [ripple_length carry xs ys hLength] at hBound
  calc
    decode (ripple carry xs ys).value.1 =
        (decode (ripple carry xs ys).value.1 +
          2 ^ xs.length * (ripple carry xs ys).value.2.toNat) %
            (2 ^ xs.length) := by
      simp [Nat.add_mod, Nat.mod_eq_of_lt hBound]
    _ = (decode xs + decode ys + carry.toNat) % (2 ^ xs.length) :=
      congrArg (fun n => n % (2 ^ xs.length)) hIdentity

/-! ### Fixed-width words -/

def encode : ℕ → ℕ → List Bool
  | 0, _ => []
  | width + 1, n => n.bodd :: encode width (n / 2)

theorem encode_length (width n : ℕ) : (encode width n).length = width := by
  induction width generalizing n with
  | zero => rfl
  | succ width ih => simp only [encode, List.length_cons, ih]

theorem encode_quotient (width n : ℕ) :
    decode (encode width n) + 2 ^ width * (n / 2 ^ width) = n := by
  induction width generalizing n with
  | zero => simp [encode, decode]
  | succ width ih =>
      have hInd := ih (n / 2)
      have hDiv : n / 2 / 2 ^ width = n / 2 ^ (width + 1) := by
        rw [Nat.div_div_eq_div_mul, pow_succ, Nat.mul_comm 2 (2 ^ width)]
      rw [hDiv, pow_succ] at hInd
      have hModDiv := Nat.mod_add_div n 2
      simp only [encode, decode]
      rw [← Nat.mod_two_of_bodd, pow_succ]
      nlinarith [hInd, hModDiv]

theorem encode_mod (width n : ℕ) :
    decode (encode width n) = n % 2 ^ width := by
  have hIdentity := encode_quotient width n
  have hBound := decode_bound (encode width n)
  rw [encode_length] at hBound
  calc
    decode (encode width n) =
        (decode (encode width n) + 2 ^ width * (n / 2 ^ width)) %
          2 ^ width := by
      simp [Nat.add_mod, Nat.mod_eq_of_lt hBound]
    _ = n % 2 ^ width := congrArg (fun value => value % 2 ^ width) hIdentity

abbrev Word (width : ℕ) := {bits : List Bool // bits.length = width}

def ofNatWord (width n : ℕ) : Word width :=
  ⟨encode width n, encode_length width n⟩

def wordNat {width : ℕ} (word : Word width) : ℕ := decode word.val

theorem ofNatWord_nat (width n : ℕ) :
    wordNat (ofNatWord width n) = n % 2 ^ width := by
  exact encode_mod width n

theorem wordNat_lt {width : ℕ} (word : Word width) :
    wordNat word < 2 ^ width := by
  simpa only [wordNat, word.property] using decode_bound word.val

def addWord {width : ℕ} (x y : Word width) : Gated (Word width) :=
  let sum := ripple false x.val y.val
  ⟨⟨sum.value.1,
      (ripple_length false x.val y.val
        (x.property.trans y.property.symm)).trans x.property⟩,
    sum.gates⟩

theorem addWord_nat {width : ℕ} (x y : Word width) :
    wordNat (addWord x y).value = (wordNat x + wordNat y) % 2 ^ width := by
  simpa only [addWord, wordNat, x.property, Bool.toNat_false, Nat.add_zero]
    using ripple_residue false x.val y.val
      (x.property.trans y.property.symm)

@[simp] theorem addWord_gates {width : ℕ} (x y : Word width) :
    (addWord x y).gates = 5 * width := by
  simpa only [addWord, x.property] using
    ripple_gates false x.val y.val (x.property.trans y.property.symm)

/-! ### Complement, subtraction, and Boolean mux -/

def invertBits : List Bool → Gated (List Bool)
  | [] => ⟨[], 0⟩
  | bit :: bits =>
      let head := emitXor bit true
      let tail := invertBits bits
      ⟨head.value :: tail.value, head.gates + tail.gates⟩

theorem invertBits_length (bits : List Bool) :
    (invertBits bits).value.length = bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih => simp only [invertBits, List.length_cons, ih]

theorem invertBits_sum (bits : List Bool) :
    decode (invertBits bits).value + decode bits + 1 = 2 ^ bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih =>
      cases bit with
      | false =>
          change (1 + 2 * decode (invertBits bits).value) +
            (0 + 2 * decode bits) + 1 = 2 ^ (bits.length + 1)
          rw [pow_succ]
          omega
      | true =>
          change (0 + 2 * decode (invertBits bits).value) +
            (1 + 2 * decode bits) + 1 = 2 ^ (bits.length + 1)
          rw [pow_succ]
          omega

@[simp] theorem invertBits_gates (bits : List Bool) :
    (invertBits bits).gates = bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih =>
      simp only [invertBits, emitXor, ih, List.length_cons]
      omega

/-- Fixed-width subtraction with the final no-borrow carry retained. -/
def subWord {width : ℕ} (x y : Word width) : Gated (Word width × Bool) :=
  let inverted := invertBits y.val
  let difference := ripple true x.val inverted.value
  ⟨(⟨difference.value.1,
      (ripple_length true x.val inverted.value
        (x.property.trans
          (y.property.symm.trans (invertBits_length y.val).symm))).trans
            x.property⟩,
      difference.value.2),
    inverted.gates + difference.gates⟩

theorem subWord_identity {width : ℕ} (x y : Word width) :
    wordNat (subWord x y).value.1 +
        2 ^ width * (subWord x y).value.2.toNat + wordNat y =
      wordNat x + 2 ^ width := by
  have hLength : x.val.length = (invertBits y.val).value.length :=
    x.property.trans (y.property.symm.trans (invertBits_length y.val).symm)
  have hRipple := ripple_identity true x.val (invertBits y.val).value hLength
  have hInvert := invertBits_sum y.val
  simp only [Bool.toNat_true] at hRipple
  simp only [subWord, wordNat, x.property, y.property] at hRipple hInvert ⊢
  omega

theorem subWord_carry_eq_true_iff {width : ℕ} (x y : Word width) :
    (subWord x y).value.2 = true ↔ wordNat y ≤ wordNat x := by
  have hIdentity := subWord_identity x y
  have hDifferenceBound := wordNat_lt (subWord x y).value.1
  cases hCarry : (subWord x y).value.2 with
  | false =>
      simp only [hCarry, Bool.toNat_false, Nat.mul_zero, Nat.add_zero] at hIdentity
      simp only [Bool.false_eq_true, false_iff]
      intro hLe
      omega
  | true =>
      simp only [hCarry, Bool.toNat_true] at hIdentity
      simp only [true_iff]
      omega

theorem subWord_nat_of_le {width : ℕ} (x y : Word width)
    (hLe : wordNat y ≤ wordNat x) :
    wordNat (subWord x y).value.1 = wordNat x - wordNat y := by
  have hIdentity := subWord_identity x y
  have hCarry := (subWord_carry_eq_true_iff x y).mpr hLe
  simp only [hCarry, Bool.toNat_true] at hIdentity
  omega

theorem subWord_nat_of_lt {width : ℕ} (x y : Word width)
    (hLt : wordNat x < wordNat y) :
    wordNat (subWord x y).value.1 =
      wordNat x + 2 ^ width - wordNat y := by
  have hIdentity := subWord_identity x y
  have hCarry : (subWord x y).value.2 = false := by
    cases h : (subWord x y).value.2
    · rfl
    · exact (Nat.not_le_of_lt hLt ((subWord_carry_eq_true_iff x y).mp h)).elim
  simp only [hCarry, Bool.toNat_false, Nat.mul_zero, Nat.add_zero] at hIdentity
  omega

@[simp] theorem subWord_gates {width : ℕ} (x y : Word width) :
    (subWord x y).gates = 6 * width := by
  have hLength : x.val.length = (invertBits y.val).value.length :=
    x.property.trans (y.property.symm.trans (invertBits_length y.val).symm)
  simp only [subWord, invertBits_gates, ripple_gates true x.val
    (invertBits y.val).value hLength, y.property]
  omega

/-- Three-gate Boolean mux: output `x` when `select` is true, else `y`. -/
def muxBit (select x y : Bool) : Gated Bool :=
  let difference := emitXor x y
  let chosen := emitAnd select difference.value
  let output := emitXor y chosen.value
  ⟨output.value, difference.gates + chosen.gates + output.gates⟩

theorem muxBit_value (select x y : Bool) :
    (muxBit select x y).value = if select then x else y := by
  cases select <;> cases x <;> cases y <;> decide

@[simp] theorem muxBit_gates (select x y : Bool) :
    (muxBit select x y).gates = 3 := by
  rfl

def muxBits (select : Bool) : List Bool → List Bool → Gated (List Bool)
  | [], [] => ⟨[], 0⟩
  | x :: xs, y :: ys =>
      let head := muxBit select x y
      let tail := muxBits select xs ys
      ⟨head.value :: tail.value, head.gates + tail.gates⟩
  | _, _ => ⟨[], 0⟩

theorem muxBits_value (select : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    (muxBits select xs ys).value = if select then xs else ys := by
  induction xs generalizing ys with
  | nil =>
      cases ys with
      | nil => simp [muxBits]
      | cons _ _ => simp at hLength
  | cons x xs ih =>
      cases ys with
      | nil => simp at hLength
      | cons y ys =>
          have hTail : xs.length = ys.length := Nat.succ.inj hLength
          simp only [muxBits, muxBit_value, ih ys hTail]
          split <;> rfl

theorem muxBits_length (select : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    (muxBits select xs ys).value.length = xs.length := by
  rw [muxBits_value select xs ys hLength]
  split <;> simp [hLength]

theorem muxBits_gates (select : Bool) (xs ys : List Bool)
    (hLength : xs.length = ys.length) :
    (muxBits select xs ys).gates = 3 * xs.length := by
  induction xs generalizing ys with
  | nil =>
      cases ys with
      | nil => rfl
      | cons _ _ => simp at hLength
  | cons x xs ih =>
      cases ys with
      | nil => simp at hLength
      | cons y ys =>
          have hTail : xs.length = ys.length := Nat.succ.inj hLength
          simp only [muxBits, muxBit_gates, ih ys hTail, List.length_cons]
          omega

def muxWord {width : ℕ} (select : Bool) (x y : Word width) :
    Gated (Word width) :=
  let output := muxBits select x.val y.val
  ⟨⟨output.value,
      (muxBits_length select x.val y.val
        (x.property.trans y.property.symm)).trans x.property⟩,
    output.gates⟩

theorem muxWord_value {width : ℕ} (select : Bool) (x y : Word width) :
    (muxWord select x y).value = if select then x else y := by
  cases select with
  | false =>
      apply Subtype.ext
      change (muxBits false x.val y.val).value = y.val
      simpa using
        muxBits_value false x.val y.val (x.property.trans y.property.symm)
  | true =>
      apply Subtype.ext
      change (muxBits true x.val y.val).value = x.val
      simpa using
        muxBits_value true x.val y.val (x.property.trans y.property.symm)

@[simp] theorem muxWord_gates {width : ℕ} (select : Bool)
    (x y : Word width) :
    (muxWord select x y).gates = 3 * width := by
  simpa only [muxWord, x.property] using
    muxBits_gates select x.val y.val (x.property.trans y.property.symm)

/-! ### One-subtraction modular addition -/

def modAddWord {width : ℕ} (modulus : ℕ) (x y : Word width) :
    Gated (Word width) :=
  let sum := addWord x y
  let reduced := subWord sum.value (ofNatWord width modulus)
  let selected := muxWord reduced.value.2 reduced.value.1 sum.value
  ⟨selected.value, sum.gates + reduced.gates + selected.gates⟩

@[simp] theorem modAddWord_gates {width : ℕ} (modulus : ℕ)
    (x y : Word width) :
    (modAddWord modulus x y).gates = 14 * width := by
  simp only [modAddWord, addWord_gates, subWord_gates, muxWord_gates]
  omega

theorem modAddWord_value {width : ℕ} (modulus : ℕ) (x y : Word width) :
    (modAddWord modulus x y).value =
      if (subWord (addWord x y).value
          (ofNatWord width modulus)).value.2 then
        (subWord (addWord x y).value (ofNatWord width modulus)).value.1
      else (addWord x y).value := by
  simp only [modAddWord, muxWord_value]

theorem addWord_nat_of_sum_lt {width : ℕ} (x y : Word width)
    (hSum : wordNat x + wordNat y < 2 ^ width) :
    wordNat (addWord x y).value = wordNat x + wordNat y := by
  rw [addWord_nat, Nat.mod_eq_of_lt hSum]

theorem modAddWord_nat {width modulus : ℕ} (x y : Word width)
    (_hModulusPositive : 0 < modulus)
    (hCapacity : 2 * modulus ≤ 2 ^ width)
    (hx : wordNat x < modulus)
    (hy : wordNat y < modulus) :
    wordNat (modAddWord modulus x y).value =
      (wordNat x + wordNat y) % modulus := by
  have hSumCapacity : wordNat x + wordNat y < 2 ^ width := by omega
  have hSum := addWord_nat_of_sum_lt x y hSumCapacity
  have hModWord : wordNat (ofNatWord width modulus) = modulus := by
    rw [ofNatWord_nat, Nat.mod_eq_of_lt]
    omega
  by_cases hReduce : modulus ≤ wordNat x + wordNat y
  · have hCarry :
        (subWord (addWord x y).value
          (ofNatWord width modulus)).value.2 = true := by
      apply (subWord_carry_eq_true_iff _ _).mpr
      rw [hSum, hModWord]
      exact hReduce
    have hDifference := subWord_nat_of_le (addWord x y).value
      (ofNatWord width modulus) (by rw [hSum, hModWord]; exact hReduce)
    have hDifferenceSmall : wordNat x + wordNat y - modulus < modulus := by
      omega
    have hMod : (wordNat x + wordNat y) % modulus =
        wordNat x + wordNat y - modulus := by
      rw [Nat.mod_eq_sub_mod hReduce,
        Nat.mod_eq_of_lt hDifferenceSmall]
    rw [modAddWord_value, hCarry, ite_eq_left rfl]
    rw [hDifference, hSum, hModWord, hMod]
  · have hLt : wordNat x + wordNat y < modulus := Nat.lt_of_not_ge hReduce
    have hCarry :
        (subWord (addWord x y).value
          (ofNatWord width modulus)).value.2 = false := by
      cases h : (subWord (addWord x y).value
          (ofNatWord width modulus)).value.2
      · rfl
      · have hLe := (subWord_carry_eq_true_iff (addWord x y).value
          (ofNatWord width modulus)).mp h
        rw [hSum, hModWord] at hLe
        exact (Nat.not_le_of_lt hLt hLe).elim
    have hMod := Nat.mod_eq_of_lt hLt
    rw [modAddWord_value, hCarry, ite_eq_right Bool.false_ne_true, hSum, hMod]

theorem modAddWord_nat_lt {width modulus : ℕ} (x y : Word width)
    (hModulusPositive : 0 < modulus)
    (hCapacity : 2 * modulus ≤ 2 ^ width)
    (hx : wordNat x < modulus)
    (hy : wordNat y < modulus) :
    wordNat (modAddWord modulus x y).value < modulus := by
  rw [modAddWord_nat x y hModulusPositive hCapacity hx hy]
  exact Nat.mod_lt _ hModulusPositive

/-! ### Conditional words and double-and-add multiplication -/

/-- Mask a Boolean word with one selector bit.  This emits one AND gate per
word bit. -/
def maskBits (select : Bool) : List Bool → Gated (List Bool)
  | [] => ⟨[], 0⟩
  | bit :: bits =>
      let head := emitAnd select bit
      let tail := maskBits select bits
      ⟨head.value :: tail.value, head.gates + tail.gates⟩

theorem maskBits_length (select : Bool) (bits : List Bool) :
    (maskBits select bits).value.length = bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih => simp only [maskBits, List.length_cons, ih]

theorem maskBits_decode (select : Bool) (bits : List Bool) :
    decode (maskBits select bits).value = select.toNat * decode bits := by
  induction bits with
  | nil => simp [maskBits, decode]
  | cons bit bits ih =>
      cases select <;> cases bit <;>
        simp only [maskBits, emitAnd, decode, Bool.false_and, Bool.true_and,
          Bool.toNat_false, Bool.toNat_true, ih] <;> omega

@[simp] theorem maskBits_gates (select : Bool) (bits : List Bool) :
    (maskBits select bits).gates = bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih =>
      simp only [maskBits, emitAnd, ih, List.length_cons]
      omega

def maskWord {width : ℕ} (select : Bool) (word : Word width) :
    Gated (Word width) :=
  let output := maskBits select word.val
  ⟨⟨output.value, (maskBits_length select word.val).trans word.property⟩,
    output.gates⟩

theorem maskWord_nat {width : ℕ} (select : Bool) (word : Word width) :
    wordNat (maskWord select word).value = select.toNat * wordNat word := by
  exact maskBits_decode select word.val

@[simp] theorem maskWord_gates {width : ℕ} (select : Bool)
    (word : Word width) :
    (maskWord select word).gates = width := by
  simpa only [maskWord, word.property] using maskBits_gates select word.val

/-- LSB-first double-and-add multiplication.  Each multiplier bit performs
two modular additions and one word mask. -/
def modMulBits {width : ℕ} (modulus : ℕ) :
    Word width → List Bool → Gated (Word width)
  | _, [] => ⟨ofNatWord width 0, 0⟩
  | multiplicand, bit :: bits =>
      let doubled := modAddWord modulus multiplicand multiplicand
      let tail := modMulBits modulus doubled.value bits
      let selected := maskWord bit multiplicand
      let output := modAddWord modulus selected.value tail.value
      ⟨output.value,
        doubled.gates + tail.gates + selected.gates + output.gates⟩

@[simp] theorem modMulBits_gates {width : ℕ} (modulus : ℕ)
    (multiplicand : Word width) (bits : List Bool) :
    (modMulBits modulus multiplicand bits).gates =
      29 * width * bits.length := by
  induction bits generalizing multiplicand with
  | nil => simp [modMulBits]
  | cons bit bits ih =>
      simp only [modMulBits, modAddWord_gates, maskWord_gates,
        ih, List.length_cons, Nat.mul_succ]
      omega

theorem maskWord_nat_lt {width modulus : ℕ} (select : Bool)
    (word : Word width) (hModulusPositive : 0 < modulus)
    (hWord : wordNat word < modulus) :
    wordNat (maskWord select word).value < modulus := by
  rw [maskWord_nat]
  cases select <;> simp only [Bool.toNat_false, Bool.toNat_true,
    Nat.zero_mul, Nat.one_mul]
  · exact hModulusPositive
  · exact hWord

theorem modMulBits_nat_lt {width modulus : ℕ}
    (multiplicand : Word width) (bits : List Bool)
    (hModulusPositive : 0 < modulus)
    (hCapacity : 2 * modulus ≤ 2 ^ width)
    (hMultiplicand : wordNat multiplicand < modulus) :
    wordNat (modMulBits modulus multiplicand bits).value < modulus := by
  induction bits generalizing multiplicand with
  | nil =>
      simp only [modMulBits, ofNatWord_nat, Nat.zero_mod]
      exact hModulusPositive
  | cons bit bits ih =>
      have hDoubled := modAddWord_nat_lt multiplicand multiplicand
        hModulusPositive hCapacity hMultiplicand hMultiplicand
      have hTail := ih (modAddWord modulus multiplicand multiplicand).value
        hDoubled
      have hSelected := maskWord_nat_lt bit multiplicand
        hModulusPositive hMultiplicand
      exact modAddWord_nat_lt _ _ hModulusPositive hCapacity hSelected hTail

theorem modMulBits_nat {width modulus : ℕ}
    (multiplicand : Word width) (bits : List Bool)
    (hModulusPositive : 0 < modulus)
    (hCapacity : 2 * modulus ≤ 2 ^ width)
    (hMultiplicand : wordNat multiplicand < modulus) :
    wordNat (modMulBits modulus multiplicand bits).value =
      (wordNat multiplicand * decode bits) % modulus := by
  induction bits generalizing multiplicand with
  | nil => simp [modMulBits, decode, ofNatWord_nat]
  | cons bit bits ih =>
      have hDoubled := modAddWord_nat_lt multiplicand multiplicand
        hModulusPositive hCapacity hMultiplicand hMultiplicand
      have hTail := modMulBits_nat_lt
        (modAddWord modulus multiplicand multiplicand).value bits
        hModulusPositive hCapacity hDoubled
      have hSelected := maskWord_nat_lt bit multiplicand
        hModulusPositive hMultiplicand
      rw [modMulBits]
      rw [modAddWord_nat _ _ hModulusPositive hCapacity hSelected hTail]
      rw [maskWord_nat]
      rw [ih (modAddWord modulus multiplicand multiplicand).value hDoubled]
      rw [modAddWord_nat multiplicand multiplicand hModulusPositive hCapacity
        hMultiplicand hMultiplicand]
      simp only [decode]
      change
        (bit.toNat * wordNat multiplicand +
            ((wordNat multiplicand + wordNat multiplicand) % modulus *
              decode bits) % modulus) % modulus =
          (wordNat multiplicand * (bit.toNat + 2 * decode bits)) % modulus
      change
        bit.toNat * wordNat multiplicand +
            ((wordNat multiplicand + wordNat multiplicand) % modulus *
              decode bits) % modulus ≡
          wordNat multiplicand * (bit.toNat + 2 * decode bits) [MOD modulus]
      calc
        bit.toNat * wordNat multiplicand +
              ((wordNat multiplicand + wordNat multiplicand) % modulus *
                decode bits) % modulus ≡
            bit.toNat * wordNat multiplicand +
              (wordNat multiplicand + wordNat multiplicand) * decode bits
              [MOD modulus] :=
          (Nat.ModEq.refl _).add
            ((Nat.mod_modEq _ _).trans
              ((Nat.mod_modEq _ _).mul (Nat.ModEq.refl _)))
        _ = wordNat multiplicand * (bit.toNat + 2 * decode bits) := by ring

/-! ### Prime-modulus specialization -/

/-- Multiply two natural representatives using `q` multiplier bits and
`q+1`-bit working words. -/
def primeModMulCircuit (modulus q a b : ℕ) : Gated (Word (q + 1)) :=
  modMulBits modulus (ofNatWord (q + 1) a) (encode q b)

@[simp] theorem primeModMulCircuit_gates (modulus q a b : ℕ) :
    (primeModMulCircuit modulus q a b).gates = 29 * (q + 1) * q := by
  simp only [primeModMulCircuit, modMulBits_gates, encode_length]

theorem primeModMulCircuit_nat (modulus q a b : ℕ)
    (hModulusPositive : 0 < modulus)
    (hModulusWidth : modulus < 2 ^ q)
    (ha : a < modulus) (hb : b < modulus) :
    wordNat (primeModMulCircuit modulus q a b).value =
      (a * b) % modulus := by
  have hCapacity : 2 * modulus ≤ 2 ^ (q + 1) := by
    rw [pow_succ]
    omega
  have haWidth : a < 2 ^ (q + 1) := by
    rw [pow_succ]
    have hPowerPositive : 0 < 2 ^ q := pow_pos (by decide) q
    omega
  have haWord : wordNat (ofNatWord (q + 1) a) = a := by
    rw [ofNatWord_nat, Nat.mod_eq_of_lt haWidth]
  have hbBits : decode (encode q b) = b := by
    rw [encode_mod, Nat.mod_eq_of_lt (hb.trans hModulusWidth)]
  rw [primeModMulCircuit]
  rw [modMulBits_nat _ _ hModulusPositive hCapacity (by simpa [haWord])]
  rw [haWord, hbBits]

theorem primeModMulCircuit_nat_lt (modulus q a b : ℕ)
    (hModulusPositive : 0 < modulus)
    (hModulusWidth : modulus < 2 ^ q)
    (ha : a < modulus) (hb : b < modulus) :
    wordNat (primeModMulCircuit modulus q a b).value < modulus := by
  rw [primeModMulCircuit_nat modulus q a b hModulusPositive hModulusWidth ha hb]
  exact Nat.mod_lt _ hModulusPositive

/-- Canonical prime-field multiplier, with `Nat.size N` input bits and one
extra working bit. -/
def canonicalPrimeModMulCircuit {N : ℕ} [NeZero N] (a b : ZMod N) :
    Gated (Word (Nat.size N + 1)) :=
  primeModMulCircuit N (Nat.size N) a.val b.val

@[simp] theorem canonicalPrimeModMulCircuit_gates {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    (canonicalPrimeModMulCircuit a b).gates =
      29 * (Nat.size N + 1) * Nat.size N := by
  exact primeModMulCircuit_gates N (Nat.size N) a.val b.val

theorem canonicalPrimeModMulCircuit_nat {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    wordNat (canonicalPrimeModMulCircuit a b).value = (a * b).val := by
  have hPositive : 0 < N := Nat.pos_of_ne_zero (NeZero.ne N)
  rw [canonicalPrimeModMulCircuit,
    primeModMulCircuit_nat N (Nat.size N) a.val b.val hPositive
      (Nat.lt_size_self N) a.val_lt b.val_lt]
  exact (ZMod.val_mul a b).symm

/-- Interpret the output word as a residue modulo `N`. -/
def wordValueMod (N : ℕ) {width : ℕ} (word : Word width) : ZMod N :=
  wordNat word

theorem canonicalPrimeModMulCircuit_value {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    wordValueMod N (canonicalPrimeModMulCircuit a b).value = a * b := by
  unfold wordValueMod
  rw [canonicalPrimeModMulCircuit_nat]
  exact ZMod.natCast_zmod_val (a * b)

theorem canonicalPrimeModMulCircuit_nat_lt {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    wordNat (canonicalPrimeModMulCircuit a b).value < N := by
  rw [canonicalPrimeModMulCircuit_nat]
  exact (a * b).val_lt

end TensorBoundaryBounds.PrimeModularGates

namespace TensorBoundaryBounds.PrimeModularGates

open PrimeHowellFermatInverse

/-! ### Concrete Howell multiplication price -/

/-- Boolean gates charged for one `L`-bit modular multiplication.  The first
argument is retained to match the scheduled-cost interface.  This price counts
only emitted gates, not input extraction, representation, allocation, memory,
or conversion. -/
def PrimeModMulGateCost (_m L : ℕ) : ℕ := 29 * (L + 1) * L

theorem canonicalPrimeModMulCircuit_gates_le_scheduled
    {N : ℕ} [NeZero N] (a b : ZMod N) (m L : ℕ)
    (hBits : Nat.size N ≤ L) :
    (canonicalPrimeModMulCircuit a b).gates ≤ PrimeModMulGateCost m L := by
  rw [canonicalPrimeModMulCircuit_gates]
  unfold PrimeModMulGateCost
  calc
    29 * (Nat.size N + 1) * Nat.size N =
        29 * ((Nat.size N + 1) * Nat.size N) := by ring
    _ ≤ 29 * ((L + 1) * L) := Nat.mul_le_mul_left 29
      (Nat.mul_le_mul (Nat.add_le_add_right hBits 1) hBits)
    _ = 29 * (L + 1) * L := by ring

theorem primeModMulGateCost_le_lengthQuadratic (m L : ℕ) :
    PrimeModMulGateCost m L ≤ 29 * (L + 1) ^ 2 := by
  unfold PrimeModMulGateCost
  calc
    29 * (L + 1) * L ≤ 29 * (L + 1) * (L + 1) :=
      Nat.mul_le_mul_left (29 * (L + 1)) (Nat.le_succ L)
    _ = 29 * (L + 1) ^ 2 := by ring

/-- The four-row Fermat Howell component is subexponential along the
production schedule with the multiplication price instantiated by the
verified double-and-add circuit.  No multiplication-cost premise remains. -/
theorem fourRowConcretePrimeModHowell_along_production_schedule
    (addSubNegBitCost zeroTestBitCost writeBitCost conversionBitCost :
      ℕ → ℕ → ℕ)
    (addSubNegBound : ∀ m L,
      addSubNegBitCost m L ≤ 29 * (L + 1) ^ 2)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ 29 * (L + 1) ^ 2)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ 29 * (L + 1) ^ 2)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ 29 * (L + 1) ^ 2) :
    AlongScheduleSubexponential
      (FourRowFermatHowellScheduledBitWork addSubNegBitCost
        PrimeModMulGateCost zeroTestBitCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  exact fourRowFermatHowellScheduledBitWork_along_production_schedule
    addSubNegBitCost PrimeModMulGateCost zeroTestBitCost writeBitCost
    conversionBitCost 29 2 addSubNegBound primeModMulGateCost_le_lengthQuadratic
    zeroTestBound writeBound conversionBound

/-- Adapter composition with the verified modular multiplier substituted for
the formerly abstract multiplication-price function.  Relation collection,
non-Howell overhead, semantic correctness, and retry independence remain
explicit premises. -/
theorem concretePrimeModHowell_bit_bounds_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost otherOverhead : ℕ → ℕ → ℕ}
    (addSubNegBitCost zeroTestBitCost writeBitCost conversionBitCost :
      ℕ → ℕ → ℕ)
    (semanticCorrect : SemanticallyCorrect)
    (roundCostSeedIndependent : RoundCostSeedIndependent)
    (relationCoefficient relationPolynomialCoefficient relationDegree : ℕ)
    (relationCoefficientPositive : 0 < relationCoefficient)
    (relationBound : ∀ m L,
      relationCost m L ≤ DenseRelationPolynomialEnvelope relationCoefficient
        relationPolynomialCoefficient relationDegree m L)
    (otherCoefficient otherDegree : ℕ)
    (otherBound : ∀ m L,
      otherOverhead m L ≤
        LengthPolynomialCost otherCoefficient otherDegree m L)
    (addSubNegBound : ∀ m L,
      addSubNegBitCost m L ≤ 29 * (L + 1) ^ 2)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ 29 * (L + 1) ^ 2)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ 29 * (L + 1) ^ 2)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ 29 * (L + 1) ^ 2) :
    SemanticallyCorrect ∧ RoundCostSeedIndependent ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost ConcreteExplicitEngineCost relationCost
          (FermatHowellAugmentedOverhead otherOverhead addSubNegBitCost
            PrimeModMulGateCost zeroTestBitCost writeBitCost
            conversionBitCost))
        ProductionGrowingSchedule := by
  exact fourRowFermatHowell_bit_bounds_imply_adapter_subexponential
    addSubNegBitCost PrimeModMulGateCost zeroTestBitCost writeBitCost
    conversionBitCost semanticCorrect roundCostSeedIndependent
    relationCoefficient relationPolynomialCoefficient relationDegree
    relationCoefficientPositive relationBound otherCoefficient otherDegree
    otherBound 29 2 addSubNegBound primeModMulGateCost_le_lengthQuadratic
    zeroTestBound writeBound conversionBound

def anyBits : List Bool → Gated Bool
  | [] => ⟨false, 0⟩
  | b :: bits =>
    let tail := anyBits bits
    let result := emitOr b tail.value
    ⟨result.value, tail.gates + result.gates⟩

def zeroBits (bits : List Bool) : Gated Bool :=
  let any := anyBits bits
  let result := emitXor any.value true
  ⟨result.value, any.gates + result.gates⟩

theorem anyBits_gates (bits : List Bool) :
    (anyBits bits).gates = bits.length := by
  induction bits with
  | nil => rfl
  | cons b bits ih => simp [anyBits, emitOr, ih]

theorem anyBits_false (bits : List Bool) :
    (anyBits bits).value = false ↔ decode bits = 0 := by
  induction bits with
  | nil => simp [anyBits, decode]
  | cons b bits ih =>
    cases b <;> simp [anyBits, emitOr, decode, ih]

theorem zeroBits_correct (bits : List Bool) :
    (zeroBits bits).value = true ↔ decode bits = 0 := by
  have h := anyBits_false bits
  cases hv : (anyBits bits).value <;> simp_all [zeroBits, emitXor]

theorem zeroBits_gates (bits : List Bool) :
    (zeroBits bits).gates = bits.length + 1 := by
  simp [zeroBits, emitXor, anyBits_gates]


def zeroWord {width : ℕ} (word : Word width) : Gated Bool :=
  zeroBits word.val

theorem zeroWord_correct {width : ℕ} (word : Word width) :
    (zeroWord word).value = true ↔ wordNat word = 0 := by
  exact zeroBits_correct word.val

@[simp] theorem zeroWord_gates {width : ℕ} (word : Word width) :
    (zeroWord word).gates = width + 1 := by
  simpa only [zeroWord, word.property] using zeroBits_gates word.val

/-- Gate price for a zero test on an L-bit word. -/
def PrimeZeroTestGateCost (_m L : ℕ) : ℕ := L + 1

theorem zeroWord_gates_le_scheduled {width : ℕ} (word : Word width)
    (m L : ℕ) (hWidth : width ≤ L) :
    (zeroWord word).gates ≤ PrimeZeroTestGateCost m L := by
  rw [zeroWord_gates]
  exact Nat.add_le_add_right hWidth 1

theorem primeZeroTestGateCost_le_lengthQuadratic (m L : ℕ) :
    PrimeZeroTestGateCost m L ≤ 29 * (L + 1) ^ 2 := by
  unfold PrimeZeroTestGateCost
  nlinarith

theorem fourRowConcretePrimeModZeroHowell_along_production_schedule
    (addSubNegBitCost writeBitCost conversionBitCost : ℕ → ℕ → ℕ)
    (addSubNegBound : ∀ m L, addSubNegBitCost m L ≤ 29 * (L + 1) ^ 2)
    (writeBound : ∀ m L, writeBitCost m L ≤ 29 * (L + 1) ^ 2)
    (conversionBound : ∀ m L, conversionBitCost m L ≤ 29 * (L + 1) ^ 2) :
    AlongScheduleSubexponential
      (FourRowFermatHowellScheduledBitWork addSubNegBitCost
        PrimeModMulGateCost PrimeZeroTestGateCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  exact fourRowConcretePrimeModHowell_along_production_schedule
    addSubNegBitCost PrimeZeroTestGateCost writeBitCost conversionBitCost
    addSubNegBound primeZeroTestGateCost_le_lengthQuadratic writeBound conversionBound


def modNegWord {width : ℕ} (modulus : ℕ) (x : Word width) : Gated (Word width) :=
  let difference := subWord (ofNatWord width modulus) x
  let isZero := zeroWord x
  let selected := muxWord isZero.value (ofNatWord width 0) difference.value.1
  ⟨selected.value, difference.gates + isZero.gates + selected.gates⟩

@[simp] theorem modNegWord_gates {width : ℕ} (modulus : ℕ) (x : Word width) :
    (modNegWord modulus x).gates = 10 * width + 1 := by
  simp only [modNegWord, subWord_gates, zeroWord_gates, muxWord_gates]
  omega

theorem modNegWord_nat {width modulus : ℕ} (x : Word width)
    (_hPositive : 0 < modulus) (hWidth : modulus < 2 ^ width)
    (hx : wordNat x < modulus) :
    wordNat (modNegWord modulus x).value = (modulus - wordNat x) % modulus := by
  have hMod : wordNat (ofNatWord width modulus) = modulus := by
    simp [ofNatWord_nat, Nat.mod_eq_of_lt hWidth]
  have hDiff := subWord_nat_of_le (ofNatWord width modulus) x (by omega)
  rw [hMod] at hDiff
  by_cases hz : wordNat x = 0
  · have hTest := (zeroWord_correct x).mpr hz
    simp [modNegWord, muxWord_value, hTest, ofNatWord_nat, hz]
  · have hTest : (zeroWord x).value = false := by
      cases h : (zeroWord x).value
      · rfl
      · exact (hz ((zeroWord_correct x).mp h)).elim
    have hSmall : modulus - wordNat x < modulus := by omega
    simp only [modNegWord, muxWord_value, hTest, Bool.false_eq_true, ↓reduceIte]
    rw [hDiff, Nat.mod_eq_of_lt hSmall]

theorem modNegWord_nat_lt {width modulus : ℕ} (x : Word width)
    (hPositive : 0 < modulus) (hWidth : modulus < 2 ^ width)
    (hx : wordNat x < modulus) :
    wordNat (modNegWord modulus x).value < modulus := by
  rw [modNegWord_nat x hPositive hWidth hx]
  exact Nat.mod_lt _ hPositive

def modSubWord {width : ℕ} (modulus : ℕ) (x y : Word width) : Gated (Word width) :=
  let negated := modNegWord modulus y
  let result := modAddWord modulus x negated.value
  ⟨result.value, negated.gates + result.gates⟩

@[simp] theorem modSubWord_gates {width : ℕ} (modulus : ℕ) (x y : Word width) :
    (modSubWord modulus x y).gates = 24 * width + 1 := by
  simp only [modSubWord, modNegWord_gates, modAddWord_gates]
  omega

theorem modSubWord_nat {width modulus : ℕ} (x y : Word width)
    (hPositive : 0 < modulus) (hCapacity : 2 * modulus ≤ 2 ^ width)
    (hx : wordNat x < modulus) (hy : wordNat y < modulus) :
    wordNat (modSubWord modulus x y).value =
      (wordNat x + (modulus - wordNat y)) % modulus := by
  have hWidth : modulus < 2 ^ width := by omega
  change wordNat (modAddWord modulus x (modNegWord modulus y).value).value = _
  rw [modAddWord_nat _ _ hPositive hCapacity hx
    (modNegWord_nat_lt y hPositive hWidth hy)]
  rw [modNegWord_nat y hPositive hWidth hy, Nat.add_mod_mod]


/-- A common emitted-gate price for modular addition, subtraction and negation
on words with one carry bit beyond the modulus bit length. -/
def PrimeAdditiveGateCost (_m L : ℕ) : ℕ := 24 * (L + 1) + 1

theorem modAddWord_gates_le_scheduled {width : ℕ} (modulus : ℕ)
    (x y : Word width) (m L : ℕ) (hWidth : width ≤ L + 1) :
    (modAddWord modulus x y).gates ≤ PrimeAdditiveGateCost m L := by
  rw [modAddWord_gates]
  unfold PrimeAdditiveGateCost
  omega

theorem modNegWord_gates_le_scheduled {width : ℕ} (modulus : ℕ)
    (x : Word width) (m L : ℕ) (hWidth : width ≤ L + 1) :
    (modNegWord modulus x).gates ≤ PrimeAdditiveGateCost m L := by
  rw [modNegWord_gates]
  unfold PrimeAdditiveGateCost
  omega

theorem modSubWord_gates_le_scheduled {width : ℕ} (modulus : ℕ)
    (x y : Word width) (m L : ℕ) (hWidth : width ≤ L + 1) :
    (modSubWord modulus x y).gates ≤ PrimeAdditiveGateCost m L := by
  rw [modSubWord_gates]
  exact Nat.add_le_add_right (Nat.mul_le_mul_left 24 hWidth) 1

theorem primeAdditiveGateCost_le_lengthQuadratic (m L : ℕ) :
    PrimeAdditiveGateCost m L ≤ 29 * (L + 1) ^ 2 := by
  unfold PrimeAdditiveGateCost
  nlinarith

theorem fourRowConcreteArithmeticHowell_along_production_schedule
    (writeBitCost conversionBitCost : ℕ → ℕ → ℕ)
    (writeBound : ∀ m L, writeBitCost m L ≤ 29 * (L + 1) ^ 2)
    (conversionBound : ∀ m L, conversionBitCost m L ≤ 29 * (L + 1) ^ 2) :
    AlongScheduleSubexponential
      (FourRowFermatHowellScheduledBitWork PrimeAdditiveGateCost
        PrimeModMulGateCost PrimeZeroTestGateCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  exact fourRowConcretePrimeModZeroHowell_along_production_schedule
    PrimeAdditiveGateCost writeBitCost conversionBitCost
    primeAdditiveGateCost_le_lengthQuadratic writeBound conversionBound

/-! ### Canonical residue refinement for the Howell arithmetic operations

These interfaces prove the arithmetic result after canonical input extraction.
The gate counts exclude extraction, memory, and conversion costs. -/


def canonicalResidueWord {N : ℕ} [NeZero N] (a : ZMod N) :
    Word (Nat.size N + 1) := ofNatWord (Nat.size N + 1) a.val

theorem canonicalResidueWord_nat {N : ℕ} [NeZero N] (a : ZMod N) :
    wordNat (canonicalResidueWord a) = a.val := by
  rw [canonicalResidueWord, ofNatWord_nat, Nat.mod_eq_of_lt]
  have h := a.val_lt.trans (Nat.lt_size_self N)
  have hp : 0 < 2 ^ Nat.size N := pow_pos (by decide) _
  rw [pow_succ]
  omega

theorem canonicalResidueWord_capacity (N : ℕ) :
    2 * N ≤ 2 ^ (Nat.size N + 1) := by
  have h := Nat.lt_size_self N
  rw [pow_succ]
  omega

def canonicalPrimeModAddCircuit {N : ℕ} [NeZero N] (a b : ZMod N) :
    Gated (Word (Nat.size N + 1)) :=
  modAddWord N (canonicalResidueWord a) (canonicalResidueWord b)

def canonicalPrimeModNegCircuit {N : ℕ} [NeZero N] (a : ZMod N) :
    Gated (Word (Nat.size N + 1)) := modNegWord N (canonicalResidueWord a)

def canonicalPrimeModSubCircuit {N : ℕ} [NeZero N] (a b : ZMod N) :
    Gated (Word (Nat.size N + 1)) :=
  modSubWord N (canonicalResidueWord a) (canonicalResidueWord b)

theorem canonicalPrimeModAddCircuit_value {N : ℕ} [NeZero N] (a b : ZMod N) :
    wordValueMod N (canonicalPrimeModAddCircuit a b).value = a + b := by
  unfold wordValueMod canonicalPrimeModAddCircuit
  rw [modAddWord_nat _ _ (NeZero.pos N) (canonicalResidueWord_capacity N)
    (by simpa [canonicalResidueWord_nat] using a.val_lt)
    (by simpa [canonicalResidueWord_nat] using b.val_lt)]
  simp [canonicalResidueWord_nat, ZMod.natCast_mod]

theorem canonicalPrimeModNegCircuit_value {N : ℕ} [NeZero N] (a : ZMod N) :
    wordValueMod N (canonicalPrimeModNegCircuit a).value = -a := by
  have hWidth : N < 2 ^ (Nat.size N + 1) := by
    have h := canonicalResidueWord_capacity N
    have hp := NeZero.pos N
    omega
  unfold wordValueMod canonicalPrimeModNegCircuit
  rw [modNegWord_nat _ (NeZero.pos N) hWidth
    (by simpa [canonicalResidueWord_nat] using a.val_lt)]
  rw [canonicalResidueWord_nat, ZMod.natCast_mod, Nat.cast_sub a.val_lt.le]
  simp

theorem canonicalPrimeModSubCircuit_value {N : ℕ} [NeZero N] (a b : ZMod N) :
    wordValueMod N (canonicalPrimeModSubCircuit a b).value = a - b := by
  unfold wordValueMod canonicalPrimeModSubCircuit
  rw [modSubWord_nat _ _ (NeZero.pos N) (canonicalResidueWord_capacity N)
    (by simpa [canonicalResidueWord_nat] using a.val_lt)
    (by simpa [canonicalResidueWord_nat] using b.val_lt)]
  rw [canonicalResidueWord_nat, canonicalResidueWord_nat, ZMod.natCast_mod]
  simp [Nat.cast_sub b.val_lt.le, sub_eq_add_neg]

@[simp] theorem canonicalPrimeModAddCircuit_gates {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    (canonicalPrimeModAddCircuit a b).gates = 14 * (Nat.size N + 1) := by
  exact modAddWord_gates N _ _

@[simp] theorem canonicalPrimeModNegCircuit_gates {N : ℕ} [NeZero N]
    (a : ZMod N) :
    (canonicalPrimeModNegCircuit a).gates = 10 * (Nat.size N + 1) + 1 := by
  exact modNegWord_gates N _

@[simp] theorem canonicalPrimeModSubCircuit_gates {N : ℕ} [NeZero N]
    (a b : ZMod N) :
    (canonicalPrimeModSubCircuit a b).gates = 24 * (Nat.size N + 1) + 1 := by
  exact modSubWord_gates N _ _

open PrimeHowellCost


/-- Test the stored canonical residue word, including its carry bit. -/
def canonicalPrimeZeroCircuit {N : ℕ} [NeZero N] (a : ZMod N) : Gated Bool :=
  zeroWord (canonicalResidueWord a)

theorem canonicalPrimeZeroCircuit_value {N : ℕ} [NeZero N] (a : ZMod N) :
    (canonicalPrimeZeroCircuit a).value = true ↔ a = 0 := by
  rw [canonicalPrimeZeroCircuit, zeroWord_correct, canonicalResidueWord_nat]
  exact ZMod.val_eq_zero a

@[simp] theorem canonicalPrimeZeroCircuit_gates {N : ℕ} [NeZero N] (a : ZMod N) :
    (canonicalPrimeZeroCircuit a).gates = Nat.size N + 2 := by
  exact zeroWord_gates (canonicalResidueWord a)

/-- Concrete arithmetic gate prices. Read/write prices remain supplied.
The canonical stored word has L+1 bits, hence its zero test costs L+2. -/
def canonicalFermatCircuitPrices (L readCost writeCost : ℕ) : FermatHowellPrices :=
  ⟨readCost, L + 2, 29 * (L + 1) * L, 24 * (L + 1) + 1, writeCost⟩

theorem canonicalPrimeZeroCircuit_gates_le_price {N : ℕ} [NeZero N] (a : ZMod N)
    (L readCost writeCost : ℕ) (hBits : Nat.size N ≤ L) :
    (canonicalPrimeZeroCircuit a).gates ≤
      (canonicalFermatCircuitPrices L readCost writeCost).zeroTest := by
  rw [canonicalPrimeZeroCircuit_gates]
  exact Nat.add_le_add_right hBits 2

theorem canonicalPrimeModMulCircuit_gates_le_price {N : ℕ} [NeZero N]
    (a b : ZMod N) (L readCost writeCost : ℕ) (hBits : Nat.size N ≤ L) :
    (canonicalPrimeModMulCircuit a b).gates ≤
      (canonicalFermatCircuitPrices L readCost writeCost).multiply := by
  exact canonicalPrimeModMulCircuit_gates_le_scheduled a b 0 L hBits

theorem canonicalPrimeModSubCircuit_gates_le_price {N : ℕ} [NeZero N]
    (a b : ZMod N) (L readCost writeCost : ℕ) (hBits : Nat.size N ≤ L) :
    (canonicalPrimeModSubCircuit a b).gates ≤
      (canonicalFermatCircuitPrices L readCost writeCost).subtract := by
  rw [canonicalPrimeModSubCircuit_gates]
  exact Nat.add_le_add_right
    (Nat.mul_le_mul_left 24 (Nat.add_le_add_right hBits 1)) 1

/-- Bound for the priced solver ledger using verified arithmetic gate prices.
The evaluator still uses ZMod values; this theorem is a priced-ledger bound,
with representation, allocation and control costs outside its scope. -/
theorem pricedFermatPrimeHowell_circuit_bound {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) 4) (L inputBound readCost writeCost conversionCost : ℕ)
    (hBits : Nat.size N ≤ L) (hInput : RowsCostBound μ inputBound) :
    (pricedFermatPrimeHowell μ (canonicalFermatCircuitPrices L readCost writeCost)
      conversionCost).2 ≤
      16 * inputBound + 88 * readCost + 12 * (L + 2) +
      (6 * L + 41) * (29 * (L + 1) * L) + 33 * (24 * (L + 1) + 1) +
      60 * writeCost + conversionCost := by
  have h := pricedFermatPrimeHowell_fourRows_cost_le μ
    (canonicalFermatCircuitPrices L readCost writeCost) conversionCost inputBound hInput
  have hSize := (fermatExponent_size_le N).trans hBits
  apply h.trans
  dsimp only [canonicalFermatCircuitPrices]
  gcongr


theorem pricedFermatPrimeHowell_circuit_cubic {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) 4) (L inputBound readCost writeCost conversionCost : ℕ)
    (hBits : Nat.size N ≤ L) (hInput : RowsCostBound μ inputBound)
    (hRead : readCost ≤ 29 * (L + 1) ^ 2)
    (hWrite : writeCost ≤ 29 * (L + 1) ^ 2)
    (hConversion : conversionCost ≤ 29 * (L + 1) ^ 2) :
    (pricedFermatPrimeHowell μ (canonicalFermatCircuitPrices L readCost writeCost)
      conversionCost).2 ≤ 16 * inputBound + 6533 * (L + 1) ^ 3 := by
  have h := pricedFermatPrimeHowell_circuit_bound μ L inputBound readCost writeCost
    conversionCost hBits hInput
  have hSquareCube : (L + 1) ^ 2 ≤ (L + 1) ^ 3 := by nlinarith
  have hMul : (6 * L + 41) * (29 * (L + 1) * L) ≤ 1363 * (L + 1) ^ 3 := by
    nlinarith
  have hSub : 33 * (24 * (L + 1) + 1) ≤ 825 * (L + 1) ^ 3 := by nlinarith
  have hZero : 12 * (L + 2) ≤ 24 * (L + 1) ^ 3 := by nlinarith
  nlinarith

/-! ### Fixed four-row word-store reads -/

/-- Little-endian two-bit address of one of four fixed input words. -/
def wordIndex2 (lo hi : Bool) : Fin 4 :=
  ⟨lo.toNat + 2 * hi.toNat, by cases lo <;> cases hi <;> decide⟩

/-- Three word multiplexers. Input wires and fanout carry no gate charge. -/
def readFourWords {width : ℕ} (lo hi : Bool) (cells : Fin 4 → Word width) :
    Gated (Word width) :=
  let lower := muxWord lo (cells 1) (cells 0)
  let upper := muxWord lo (cells 3) (cells 2)
  let output := muxWord hi upper.value lower.value
  ⟨output.value, lower.gates + upper.gates + output.gates⟩

theorem readFourWords_value {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Word width) :
    (readFourWords lo hi cells).value = cells (wordIndex2 lo hi) := by
  cases lo <;> cases hi <;> simp [readFourWords, muxWord_value, wordIndex2]

@[simp] theorem readFourWords_gates {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Word width) :
    (readFourWords lo hi cells).gates = 9 * width := by
  simp [readFourWords]
  omega

/-- Read one word from sixteen already-materialized input words. All four
column selectors are built, followed by the row selector. This circuit does
not account for input materialization, allocation, or sequential control. -/
def readWordStore4 {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Word width) :=
  let rows := fun r => readFourWords colLo colHi (cells r)
  let output := readFourWords rowLo rowHi (fun r => (rows r).value)
  ⟨output.value, (rows 0).gates + (rows 1).gates +
    (rows 2).gates + (rows 3).gates + output.gates⟩

theorem readWordStore4_value {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (readWordStore4 rowLo rowHi colLo colHi cells).value =
      cells (wordIndex2 rowLo rowHi) (wordIndex2 colLo colHi) := by
  simp only [readWordStore4, readFourWords_value]

@[simp] theorem readWordStore4_gates {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (readWordStore4 rowLo rowHi colLo colHi cells).gates = 45 * width := by
  simp only [readWordStore4, readFourWords_gates]
  omega

/-- The concrete read fits the earlier ledger's quadratic read allowance
when the stored words have at most L+1 bits and L is positive. -/
theorem readWordStore4_gates_le_scheduled {width L : ℕ}
    (rowLo rowHi colLo colHi : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (hWidth : width ≤ L + 1) (hL : 1 ≤ L) :
    (readWordStore4 rowLo rowHi colLo colHi cells).gates ≤ 29 * (L + 1)^2 := by
  rw [readWordStore4_gates]
  nlinarith

/-! ### Fixed word-store selected writes -/

/-- Decode two address bits using two XOR-with-true gates and four AND gates.
The complemented address wires are shared by the four outputs. -/
def decodeAddress2 (lo hi : Bool) : Gated (Fin 4 → Bool) :=
  let nlo := emitXor lo true
  let nhi := emitXor hi true
  let a := emitAnd nlo.value nhi.value
  let b := emitAnd lo nhi.value
  let c := emitAnd nlo.value hi
  let d := emitAnd lo hi
  ⟨![a.value, b.value, c.value, d.value],
    nlo.gates + nhi.gates + a.gates + b.gates + c.gates + d.gates⟩

@[simp] theorem decodeAddress2_gates (lo hi : Bool) :
    (decodeAddress2 lo hi).gates = 6 := rfl

theorem decodeAddress2_value (lo hi : Bool) (i : Fin 4) :
    (decodeAddress2 lo hi).value i = decide (i = wordIndex2 lo hi) := by
  fin_cases i <;> cases lo <;> cases hi <;> decide

/-- Combinational next-state circuit for sixteen input words. Each output
has its own selector AND and word mux. Decoded address wires are shared;
input storage, wiring, fanout and allocation are outside this gate count. -/
def writeWordStore4 {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (newWord : Word width) :
    Gated (Fin 4 → Fin 4 → Word width) :=
  let rows := decodeAddress2 rowLo rowHi
  let cols := decodeAddress2 colLo colHi
  let select := fun r c => emitAnd (rows.value r) (cols.value c)
  let output := fun r c => muxWord (select r c).value newWord (cells r c)
  ⟨fun r c => (output r c).value,
    rows.gates + cols.gates +
      ∑ r : Fin 4, ∑ c : Fin 4, ((select r c).gates + (output r c).gates)⟩

theorem writeWordStore4_value {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (newWord : Word width) (r c : Fin 4) :
    (writeWordStore4 rowLo rowHi colLo colHi cells newWord).value r c =
      if r = wordIndex2 rowLo rowHi ∧ c = wordIndex2 colLo colHi
      then newWord else cells r c := by
  simp [writeWordStore4, muxWord_value, emitAnd, decodeAddress2_value]

@[simp] theorem writeWordStore4_gates {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (newWord : Word width) :
    (writeWordStore4 rowLo rowHi colLo colHi cells newWord).gates =
      48 * width + 28 := by
  simp [writeWordStore4, emitAnd]
  omega

theorem writeWordStore4_read_same {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (newWord : Word width) :
    (readWordStore4 rowLo rowHi colLo colHi
      (writeWordStore4 rowLo rowHi colLo colHi cells newWord).value).value = newWord := by
  simp [readWordStore4_value, writeWordStore4_value]

theorem writeWordStore4_preserves_other {width : ℕ} (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (newWord : Word width) (r c : Fin 4)
    (h : r ≠ wordIndex2 rowLo rowHi ∨ c ≠ wordIndex2 colLo colHi) :
    (writeWordStore4 rowLo rowHi colLo colHi cells newWord).value r c = cells r c := by
  rw [writeWordStore4_value]
  rcases h with h | h <;> simp [h]

/-- Two or more modulus bits suffice for the prior quadratic write allowance. -/
theorem writeWordStore4_gates_le_scheduled {width L : ℕ}
    (rowLo rowHi colLo colHi : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (newWord : Word width) (hWidth : width ≤ L + 1) (hL : 2 ≤ L) :
    (writeWordStore4 rowLo rowHi colLo colHi cells newWord).gates ≤ 29 * (L + 1)^2 := by
  rw [writeWordStore4_gates]
  nlinarith

/-! ### Concrete word-store subtraction refinement -/

/-- Four input address wires for the fixed sixteen-word store. -/
structure StoreAddress4 where
  rowLo : Bool
  rowHi : Bool
  colLo : Bool
  colHi : Bool

def StoreAddress4.row (a : StoreAddress4) : Fin 4 := wordIndex2 a.rowLo a.rowHi
def StoreAddress4.col (a : StoreAddress4) : Fin 4 := wordIndex2 a.colLo a.colHi

/-- Read both operands from the old store, subtract modulo N, then replace
only the destination. Aliased source and destination addresses are allowed.
No field-to-word conversion is performed by this circuit. -/
def subtractWordStore4 {width : ℕ} (N : ℕ) (dst src : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Fin 4 → Fin 4 → Word width) :=
  let x := readWordStore4 dst.rowLo dst.rowHi dst.colLo dst.colHi cells
  let y := readWordStore4 src.rowLo src.rowHi src.colLo src.colHi cells
  let z := modSubWord N x.value y.value
  let output := writeWordStore4 dst.rowLo dst.rowHi dst.colLo dst.colHi cells z.value
  ⟨output.value, x.gates + y.gates + z.gates + output.gates⟩

theorem subtractWordStore4_word {width : ℕ} (N : ℕ) (dst src : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) :
    (subtractWordStore4 N dst src cells).value r c =
      if r = dst.row ∧ c = dst.col
      then (modSubWord N (cells dst.row dst.col) (cells src.row src.col)).value
      else cells r c := by
  simp only [subtractWordStore4, writeWordStore4_value, readWordStore4_value,
    StoreAddress4.row, StoreAddress4.col]
  rfl

@[simp] theorem subtractWordStore4_gates {width : ℕ} (N : ℕ) (dst src : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) :
    (subtractWordStore4 N dst src cells).gates = 162 * width + 29 := by
  simp only [subtractWordStore4, readWordStore4_gates, modSubWord_gates,
    writeWordStore4_gates]
  omega

/-- Reduced representatives remain reduced after the concrete update. -/
theorem subtractWordStore4_reduced {width N : ℕ} (dst src : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N)
    (hCapacity : 2 * N ≤ 2 ^ width)
    (hReduced : ∀ r c, wordNat (cells r c) < N) (r c : Fin 4) :
    wordNat ((subtractWordStore4 N dst src cells).value r c) < N := by
  rw [subtractWordStore4_word]
  split
  · rw [modSubWord_nat _ _ hN hCapacity (hReduced _ _) (hReduced _ _)]
    exact Nat.mod_lt _ hN
  · exact hReduced r c

/-- The actual read/arithmetic/write circuit refines a field-store update. -/
theorem subtractWordStore4_value {width N : ℕ} [NeZero N] (dst src : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) (hCapacity : 2 * N ≤ 2 ^ width)
    (hReduced : ∀ r c, wordNat (cells r c) < N) (r c : Fin 4) :
    wordValueMod N ((subtractWordStore4 N dst src cells).value r c) =
      if r = dst.row ∧ c = dst.col then
        wordValueMod N (cells dst.row dst.col) - wordValueMod N (cells src.row src.col)
      else wordValueMod N (cells r c) := by
  rw [subtractWordStore4_word]
  split
  · unfold wordValueMod
    rw [modSubWord_nat _ _ (NeZero.pos N) hCapacity (hReduced _ _) (hReduced _ _),
      ZMod.natCast_mod]
    simp [Nat.cast_sub (hReduced src.row src.col).le, sub_eq_add_neg]
  · rfl

/-- Canonical field inputs satisfy the invariant required by subsequent updates.
Encoding is an initial representation relation, with no free runtime conversion claimed. -/
theorem canonicalStore_reduced {N : ℕ} [NeZero N] (values : Fin 4 → Fin 4 → ZMod N)
    (r c : Fin 4) : wordNat (canonicalResidueWord (values r c)) < N := by
  rw [canonicalResidueWord_nat]
  exact (values r c).val_lt

theorem subtractCanonicalStore_value {N : ℕ} [NeZero N] (dst src : StoreAddress4)
    (values : Fin 4 → Fin 4 → ZMod N) (r c : Fin 4) :
    wordValueMod N ((subtractWordStore4 N dst src
      (fun r c => canonicalResidueWord (values r c))).value r c) =
      if r = dst.row ∧ c = dst.col then values dst.row dst.col - values src.row src.col
      else values r c := by
  rw [subtractWordStore4_value dst src _ (canonicalResidueWord_capacity N)
    (canonicalStore_reduced values)]
  simp [wordValueMod, canonicalResidueWord_nat]

/-! ### Concrete multiply-subtract coordinate updates -/

/-- Multiply existing stored words using every multiplier bit, including the
carry bit. No natural-number encoding is performed at runtime. -/
def modMulWords {width : ℕ} (N : ℕ) (x y : Word width) : Gated (Word width) :=
  modMulBits N x y.val

@[simp] theorem modMulWords_gates {width : ℕ} (N : ℕ) (x y : Word width) :
    (modMulWords N x y).gates = 29 * width * width := by
  simp [modMulWords, y.property]

theorem modMulWords_reduced {width N : ℕ} (x y : Word width)
    (hN : 0 < N) (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N) :
    wordNat (modMulWords N x y).value < N :=
  modMulBits_nat_lt x y.val hN hCapacity hx

theorem modMulWords_value {width N : ℕ} [NeZero N] (x y : Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N) :
    wordValueMod N (modMulWords N x y).value = wordValueMod N x * wordValueMod N y := by
  unfold modMulWords wordValueMod
  rw [modMulBits_nat _ _ (NeZero.pos N) hCapacity hx, ZMod.natCast_mod]
  simp [wordNat]

/-- Three old-store reads, one product, one subtraction and one selected write.
All addresses may alias. This is one coordinate update, not an entire row stage. -/
def mulSubtractWordStore4 {width : ℕ} (N : ℕ) (dst left right : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Fin 4 → Fin 4 → Word width) :=
  let x := readWordStore4 dst.rowLo dst.rowHi dst.colLo dst.colHi cells
  let y := readWordStore4 left.rowLo left.rowHi left.colLo left.colHi cells
  let z := readWordStore4 right.rowLo right.rowHi right.colLo right.colHi cells
  let product := modMulWords N y.value z.value
  let difference := modSubWord N x.value product.value
  let output := writeWordStore4 dst.rowLo dst.rowHi dst.colLo dst.colHi cells difference.value
  ⟨output.value, x.gates + y.gates + z.gates + product.gates + difference.gates + output.gates⟩

theorem mulSubtractWordStore4_word {width : ℕ} (N : ℕ) (dst left right : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) :
    (mulSubtractWordStore4 N dst left right cells).value r c =
      if r = dst.row ∧ c = dst.col then
        (modSubWord N (cells dst.row dst.col)
          (modMulWords N (cells left.row left.col) (cells right.row right.col)).value).value
      else cells r c := by
  simp only [mulSubtractWordStore4, writeWordStore4_value, readWordStore4_value,
    StoreAddress4.row, StoreAddress4.col]
  rfl

@[simp] theorem mulSubtractWordStore4_gates {width : ℕ} (N : ℕ)
    (dst left right : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) :
    (mulSubtractWordStore4 N dst left right cells).gates =
      29 * width * width + 207 * width + 29 := by
  simp only [mulSubtractWordStore4, readWordStore4_gates, modMulWords_gates,
    modSubWord_gates, writeWordStore4_gates]
  omega

theorem mulSubtractWordStore4_reduced {width N : ℕ} (dst left right : StoreAddress4)
    (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (r c : Fin 4) :
    wordNat ((mulSubtractWordStore4 N dst left right cells).value r c) < N := by
  rw [mulSubtractWordStore4_word]
  split
  · rw [modSubWord_nat _ _ hN hCapacity (hReduced _ _)
      (modMulWords_reduced _ _ hN hCapacity (hReduced _ _))]
    exact Nat.mod_lt _ hN
  · exact hReduced r c

theorem mulSubtractWordStore4_value {width N : ℕ} [NeZero N]
    (dst left right : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (r c : Fin 4) :
    wordValueMod N ((mulSubtractWordStore4 N dst left right cells).value r c) =
      if r = dst.row ∧ c = dst.col then
        wordValueMod N (cells dst.row dst.col) -
          wordValueMod N (cells left.row left.col) * wordValueMod N (cells right.row right.col)
      else wordValueMod N (cells r c) := by
  rw [mulSubtractWordStore4_word]
  split
  · have hp := modMulWords_reduced (cells left.row left.col) (cells right.row right.col)
      (NeZero.pos N) hCapacity (hReduced _ _)
    have hv := modMulWords_value (cells left.row left.col) (cells right.row right.col)
      hCapacity (hReduced _ _)
    unfold wordValueMod at *
    rw [modSubWord_nat _ _ (NeZero.pos N) hCapacity (hReduced _ _) hp,
      ZMod.natCast_mod]
    simpa [Nat.cast_sub hp.le, sub_eq_add_neg] using
      congrArg (fun v : ZMod N => (wordNat (cells dst.row dst.col) : ZMod N) + -v) hv
  · rfl

/-! ### Full row updates from original operands -/

/-- Update all four coordinates of one row from the old store. The scalar is
read once and shared; both row operands are read independently for each column.
All sixteen output muxes are charged. No sequential overwriting occurs. -/
def updateRowWordStore4 {width : ℕ} (N : ℕ) (dstLo dstHi pivotLo pivotHi : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) :
    Gated (Fin 4 → Fin 4 → Word width) :=
  let k := readWordStore4 scalar.rowLo scalar.rowHi scalar.colLo scalar.colHi cells
  let x := fun c => readFourWords dstLo dstHi (fun r => cells r c)
  let y := fun c => readFourWords pivotLo pivotHi (fun r => cells r c)
  let product := fun c => modMulWords N k.value (y c).value
  let difference := fun c => modSubWord N (x c).value (product c).value
  let selected := decodeAddress2 dstLo dstHi
  let output := fun r c => muxWord (selected.value r) (difference c).value (cells r c)
  ⟨fun r c => (output r c).value,
    k.gates + selected.gates +
      (∑ c : Fin 4, ((x c).gates + (y c).gates + (product c).gates + (difference c).gates)) +
      ∑ r : Fin 4, ∑ c : Fin 4, (output r c).gates⟩

theorem updateRowWordStore4_word {width : ℕ} (N : ℕ) (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) :
    (updateRowWordStore4 N dl dh pl ph scalar cells).value r c =
      if r = wordIndex2 dl dh then
        (modSubWord N (cells (wordIndex2 dl dh) c)
          (modMulWords N (cells scalar.row scalar.col) (cells (wordIndex2 pl ph) c)).value).value
      else cells r c := by
  simp [updateRowWordStore4, muxWord_value, decodeAddress2_value,
    readWordStore4_value, readFourWords_value, StoreAddress4.row, StoreAddress4.col]

@[simp] theorem updateRowWordStore4_gates {width : ℕ} (N : ℕ) (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) :
    (updateRowWordStore4 N dl dh pl ph scalar cells).gates =
      116 * width * width + 261 * width + 10 := by
  simp [updateRowWordStore4]
  ring

theorem updateRowWordStore4_reduced {width N : ℕ} (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (r c : Fin 4) :
    wordNat ((updateRowWordStore4 N dl dh pl ph scalar cells).value r c) < N := by
  rw [updateRowWordStore4_word]
  split
  · rw [modSubWord_nat _ _ hN hCapacity (hReduced _ _)
      (modMulWords_reduced _ _ hN hCapacity (hReduced _ _))]
    exact Nat.mod_lt _ hN
  · exact hReduced r c

theorem updateRowWordStore4_value {width N : ℕ} [NeZero N] (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (r c : Fin 4) :
    wordValueMod N ((updateRowWordStore4 N dl dh pl ph scalar cells).value r c) =
      if r = wordIndex2 dl dh then
        wordValueMod N (cells (wordIndex2 dl dh) c) -
          wordValueMod N (cells scalar.row scalar.col) * wordValueMod N (cells (wordIndex2 pl ph) c)
      else wordValueMod N (cells r c) := by
  rw [updateRowWordStore4_word]
  split
  · have hp := modMulWords_reduced (cells scalar.row scalar.col) (cells (wordIndex2 pl ph) c)
      (NeZero.pos N) hCapacity (hReduced _ _)
    have hv := modMulWords_value (cells scalar.row scalar.col) (cells (wordIndex2 pl ph) c)
      hCapacity (hReduced _ _)
    unfold wordValueMod at *
    rw [modSubWord_nat _ _ (NeZero.pos N) hCapacity (hReduced _ _) hp, ZMod.natCast_mod]
    simpa [Nat.cast_sub hp.le, sub_eq_add_neg] using
      congrArg (fun v : ZMod N => (wordNat (cells (wordIndex2 dl dh) c) : ZMod N) + -v) hv
  · rfl

theorem updateRowWordStore4_preserves_other {width : ℕ} (N : ℕ) (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4)
    (h : r ≠ wordIndex2 dl dh) :
    (updateRowWordStore4 N dl dh pl ph scalar cells).value r c = cells r c := by
  simp [updateRowWordStore4_word, h]

/-- A uniform quadratic bound for the complete row circuit, including store access. -/
theorem updateRowWordStore4_gates_le {width L : ℕ} (N : ℕ) (dl dh pl ph : Bool)
    (scalar : StoreAddress4) (cells : Fin 4 → Fin 4 → Word width)
    (hWidth : width ≤ L + 1) :
    (updateRowWordStore4 N dl dh pl ph scalar cells).gates ≤ 387 * (L + 1)^2 := by
  rw [updateRowWordStore4_gates]
  have hs : width * width ≤ (L + 1) * (L + 1) := Nat.mul_self_le_mul_self hWidth
  nlinarith

/-! ### Boolean first-nonzero column selection -/

/-- Priority mask from four zero flags, plus an all-zero flag. Shared prefix
ANDs and explicit XOR-with-true complements cost ten gates in total. -/
def priorityNonzero4 (z : Fin 4 → Bool) : Gated ((Fin 4 → Bool) × Bool) :=
  let n0 := emitXor (z 0) true
  let n1 := emitXor (z 1) true
  let n2 := emitXor (z 2) true
  let n3 := emitXor (z 3) true
  let p2 := emitAnd (z 0) (z 1)
  let p3 := emitAnd p2.value (z 2)
  let s1 := emitAnd (z 0) n1.value
  let s2 := emitAnd p2.value n2.value
  let s3 := emitAnd p3.value n3.value
  let empty := emitAnd p3.value (z 3)
  ⟨(![n0.value, s1.value, s2.value, s3.value], empty.value),
    n0.gates + n1.gates + n2.gates + n3.gates + p2.gates + p3.gates +
      s1.gates + s2.gates + s3.gates + empty.gates⟩

@[simp] theorem priorityNonzero4_gates (z : Fin 4 → Bool) :
    (priorityNonzero4 z).gates = 10 := rfl

theorem priorityNonzero4_selected (z : Fin 4 → Bool) (i : Fin 4) :
    (priorityNonzero4 z).value.1 i = true ↔
      z i = false ∧ ∀ j : Fin 4, j < i → z j = true := by
  fin_cases i <;> cases h0 : z 0 <;> cases h1 : z 1 <;>
    cases h2 : z 2 <;> cases h3 : z 3 <;>
    simp_all [priorityNonzero4, emitAnd, emitXor, Fin.forall_fin_succ]

theorem priorityNonzero4_empty (z : Fin 4 → Bool) :
    (priorityNonzero4 z).value.2 = true ↔ ∀ i, z i = true := by
  simp [priorityNonzero4, emitAnd, Fin.forall_fin_succ, and_assoc]

/-- Select the first nonzero row of an addressed column. Output is a one-hot
row mask plus a no-pivot flag; all column reads and zero tests are charged. -/
def pivotMaskWordStore4 {width : ℕ} (colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated ((Fin 4 → Bool) × Bool) :=
  let entries := fun r => readFourWords colLo colHi (cells r)
  let zeros := fun r => zeroWord (entries r).value
  let selected := priorityNonzero4 (fun r => (zeros r).value)
  ⟨selected.value, (∑ r : Fin 4, ((entries r).gates + (zeros r).gates)) + selected.gates⟩

@[simp] theorem pivotMaskWordStore4_gates {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (pivotMaskWordStore4 lo hi cells).gates = 40 * width + 14 := by
  simp [pivotMaskWordStore4]
  omega

theorem pivotMaskWordStore4_selected {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (i : Fin 4) :
    (pivotMaskWordStore4 lo hi cells).value.1 i = true ↔
      wordNat (cells i (wordIndex2 lo hi)) ≠ 0 ∧
        ∀ j : Fin 4, j < i → wordNat (cells j (wordIndex2 lo hi)) = 0 := by
  simp only [pivotMaskWordStore4, priorityNonzero4_selected, readFourWords_value]
  simp only [Bool.eq_false_iff, zeroWord_correct]
  simp only [ne_eq, zeroWord_correct]

theorem pivotMaskWordStore4_empty {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (pivotMaskWordStore4 lo hi cells).value.2 = true ↔
      ∀ i, wordNat (cells i (wordIndex2 lo hi)) = 0 := by
  simp only [pivotMaskWordStore4, priorityNonzero4_empty, readFourWords_value, zeroWord_correct]

theorem pivotMaskWordStore4_unique {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (i j : Fin 4)
    (hiSel : (pivotMaskWordStore4 lo hi cells).value.1 i = true)
    (hjSel : (pivotMaskWordStore4 lo hi cells).value.1 j = true) : i = j := by
  obtain ⟨hiNZ, hiBefore⟩ := (pivotMaskWordStore4_selected lo hi cells i).mp hiSel
  obtain ⟨hjNZ, hjBefore⟩ := (pivotMaskWordStore4_selected lo hi cells j).mp hjSel
  rcases lt_trichotomy i j with h | h | h
  · exact (hiNZ (hjBefore i h)).elim
  · exact h
  · exact (hjNZ (hiBefore j h)).elim
theorem reducedWord_zero_iff {width N : ℕ} [NeZero N] (w : Word width)
    (hw : wordNat w < N) : wordValueMod N w = 0 ↔ wordNat w = 0 := by
  constructor
  · intro h
    have hv := congrArg ZMod.val h
    simpa [wordValueMod, ZMod.val_natCast, Nat.mod_eq_of_lt hw] using hv
  · intro h
    simp [wordValueMod, h]

theorem pivotMaskWordStore4_field_selected {width N : ℕ} [NeZero N] (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (i : Fin 4) :
    (pivotMaskWordStore4 lo hi cells).value.1 i = true ↔
      wordValueMod N (cells i (wordIndex2 lo hi)) ≠ 0 ∧
        ∀ j : Fin 4, j < i → wordValueMod N (cells j (wordIndex2 lo hi)) = 0 := by
  simp only [pivotMaskWordStore4_selected, ne_eq,
    reducedWord_zero_iff _ (hReduced _ _)]

/-! ### Encoded pivot addresses and reads -/

/-- Encode the priority mask with two OR gates. The third output remains the
no-pivot flag; when set, address zero is a dummy address, not a valid pivot. -/
def priorityAddress4 (z : Fin 4 → Bool) : Gated ((Bool × Bool) × Bool) :=
  let mask := priorityNonzero4 z
  let lo := emitOr (mask.value.1 1) (mask.value.1 3)
  let hi := emitOr (mask.value.1 2) (mask.value.1 3)
  ⟨((lo.value, hi.value), mask.value.2), mask.gates + lo.gates + hi.gates⟩

@[simp] theorem priorityAddress4_gates (z : Fin 4 → Bool) :
    (priorityAddress4 z).gates = 12 := rfl

theorem priorityAddress4_selected (z : Fin 4 → Bool)
    (h : (priorityAddress4 z).value.2 = false) :
    (priorityNonzero4 z).value.1
      (wordIndex2 (priorityAddress4 z).value.1.1 (priorityAddress4 z).value.1.2) = true := by
  cases h0 : z 0 <;> cases h1 : z 1 <;> cases h2 : z 2 <;> cases h3 : z 3 <;>
    simp_all [priorityAddress4, priorityNonzero4, emitAnd, emitXor, emitOr, wordIndex2]

/-- Address the first nonzero row of the requested column. -/
def pivotAddressWordStore4 {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated ((Bool × Bool) × Bool) :=
  let entries := fun r => readFourWords lo hi (cells r)
  let zeros := fun r => zeroWord (entries r).value
  let address := priorityAddress4 (fun r => (zeros r).value)
  ⟨address.value, (∑ r : Fin 4, ((entries r).gates + (zeros r).gates)) + address.gates⟩

@[simp] theorem pivotAddressWordStore4_gates {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (pivotAddressWordStore4 lo hi cells).gates = 40 * width + 16 := by
  simp [pivotAddressWordStore4]
  omega

theorem pivotAddressWordStore4_empty {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (pivotAddressWordStore4 lo hi cells).value.2 = true ↔
      ∀ i, wordNat (cells i (wordIndex2 lo hi)) = 0 := by
  simp only [pivotAddressWordStore4, priorityAddress4, priorityNonzero4_empty,
    readFourWords_value, zeroWord_correct]

theorem pivotAddressWordStore4_first {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width)
    (h : (pivotAddressWordStore4 lo hi cells).value.2 = false) :
    let a := (pivotAddressWordStore4 lo hi cells).value.1
    wordNat (cells (wordIndex2 a.1 a.2) (wordIndex2 lo hi)) ≠ 0 ∧
      ∀ j : Fin 4, j < wordIndex2 a.1 a.2 → wordNat (cells j (wordIndex2 lo hi)) = 0 := by
  have hs := priorityAddress4_selected
    (fun r => (zeroWord (readFourWords lo hi (cells r)).value).value) h
  have ht := (priorityNonzero4_selected _ _).mp hs
  simpa only [pivotAddressWordStore4, readFourWords_value, Bool.eq_false_iff,
    ne_eq, zeroWord_correct] using ht

/-- Read the encoded address even in the empty case, retaining the no-pivot
flag. The unconditional read is charged; consumers must respect the flag. -/
def readPivotWordStore4 {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Word width × Bool) :=
  let a := pivotAddressWordStore4 lo hi cells
  let read := readWordStore4 a.value.1.1 a.value.1.2 lo hi cells
  ⟨(read.value, a.value.2), a.gates + read.gates⟩

@[simp] theorem readPivotWordStore4_gates {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (readPivotWordStore4 lo hi cells).gates = 85 * width + 16 := by
  simp only [readPivotWordStore4, pivotAddressWordStore4_gates, readWordStore4_gates]
  omega

theorem readPivotWordStore4_nonzero {width : ℕ} (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width)
    (h : (readPivotWordStore4 lo hi cells).value.2 = false) :
    wordNat (readPivotWordStore4 lo hi cells).value.1 ≠ 0 := by
  simpa only [readPivotWordStore4, readWordStore4_value] using
    (pivotAddressWordStore4_first lo hi cells h).1

theorem readPivotWordStore4_field_nonzero {width N : ℕ} [NeZero N] (lo hi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (h : (readPivotWordStore4 lo hi cells).value.2 = false) :
    wordValueMod N (readPivotWordStore4 lo hi cells).value.1 ≠ 0 := by
  have hr : wordNat (readPivotWordStore4 lo hi cells).value.1 < N := by
    simpa only [readPivotWordStore4, readWordStore4_value] using hReduced
      (wordIndex2 (pivotAddressWordStore4 lo hi cells).value.1.1
        (pivotAddressWordStore4 lo hi cells).value.1.2) (wordIndex2 lo hi)
  exact fun hz => readPivotWordStore4_nonzero lo hi cells h ((reducedWord_zero_iff _ hr).mp hz)

/-! ### Stored-word exponentiation and Fermat inversion -/

/-- LSB-first exponentiation on stored words. Every exponent bit charges a
square, a product and a word mux, even when that bit is a public constant.
Constant-one input wiring is free; no intermediate field re-encoding occurs. -/
def powWordBits {width : ℕ} (N : ℕ) : Word width → List Bool → Gated (Word width)
  | _, [] => ⟨ofNatWord width 1, 0⟩
  | x, bit :: bits =>
    let square := modMulWords N x x
    let tail := powWordBits N square.value bits
    let factor := muxWord bit x (ofNatWord width 1)
    let output := modMulWords N factor.value tail.value
    ⟨output.value, square.gates + tail.gates + factor.gates + output.gates⟩

@[simp] theorem powWordBits_gates {width : ℕ} (N : ℕ) (x : Word width) (bits : List Bool) :
    (powWordBits N x bits).gates = (58 * width * width + 3 * width) * bits.length := by
  induction bits generalizing x with
  | nil => simp [powWordBits]
  | cons bit bits ih =>
    simp only [powWordBits, modMulWords_gates, muxWord_gates, ih, List.length_cons]
    ring

theorem oneWord_nat {width N : ℕ} (hN : 1 < N) (hCapacity : 2 * N ≤ 2 ^ width) :
    wordNat (ofNatWord width 1) = 1 := by
  rw [ofNatWord_nat, Nat.mod_eq_of_lt (by omega)]

theorem powWordBits_reduced {width N : ℕ} (x : Word width) (bits : List Bool)
    (hN : 1 < N) (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N) :
    wordNat (powWordBits N x bits).value < N := by
  cases bits with
  | nil => simpa [powWordBits, oneWord_nat hN hCapacity] using hN
  | cons bit bits =>
    apply modMulWords_reduced _ _ (by omega) hCapacity
    rw [muxWord_value]
    cases bit <;> simp [hx, oneWord_nat hN hCapacity, hN]

theorem powWordBits_value {width N : ℕ} [NeZero N] (x : Word width) (bits : List Bool)
    (hN : 1 < N) (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N) :
    wordValueMod N (powWordBits N x bits).value = wordValueMod N x ^ decode bits := by
  induction bits generalizing x with
  | nil => simp [powWordBits, decode, wordValueMod, oneWord_nat hN hCapacity]
  | cons bit bits ih =>
    have hs := modMulWords_reduced x x (by omega) hCapacity hx
    have hf : wordNat (muxWord bit x (ofNatWord width 1)).value < N := by
      rw [muxWord_value]
      cases bit <;> simp [hx, oneWord_nat hN hCapacity, hN]
    change wordValueMod N (modMulWords N (muxWord bit x (ofNatWord width 1)).value
      (powWordBits N (modMulWords N x x).value bits).value).value = _
    rw [modMulWords_value _ _ hCapacity hf, ih _ hs,
      modMulWords_value _ _ hCapacity hx, muxWord_value]
    cases bit <;> simp [decode, wordValueMod, oneWord_nat hN hCapacity,
      pow_add, pow_mul, pow_two, mul_pow]

/-- Fixed public exponent N-2. Encoding the exponent specifies circuit wiring;
its construction/allocation is not included in the emitted gate count. -/
def fermatInverseWord {width : ℕ} (N : ℕ) (x : Word width) : Gated (Word width) :=
  powWordBits N x (encode (Nat.size (N - 2)) (N - 2))

@[simp] theorem fermatInverseWord_gates {width : ℕ} (N : ℕ) (x : Word width) :
    (fermatInverseWord N x).gates =
      (58 * width * width + 3 * width) * Nat.size (N - 2) := by
  simp [fermatInverseWord, encode_length]

theorem fermatInverseWord_reduced {width N : ℕ} [Fact N.Prime] (x : Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N) :
    wordNat (fermatInverseWord N x).value < N :=
  powWordBits_reduced x _ (Fact.out : N.Prime).one_lt hCapacity hx

theorem fermatInverseWord_value {width N : ℕ} [NeZero N] [Fact N.Prime] (x : Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hx : wordNat x < N)
    (hNonzero : wordValueMod N x ≠ 0) :
    wordValueMod N (fermatInverseWord N x).value = (wordValueMod N x)⁻¹ := by
  rw [fermatInverseWord, powWordBits_value x _ (Fact.out : N.Prime).one_lt hCapacity hx,
    encode_mod, Nat.mod_eq_of_lt (Nat.lt_size_self (N - 2))]
  apply eq_inv_of_mul_eq_one_left
  rw [← pow_succ]
  have hN : 2 ≤ N := (Fact.out : N.Prime).two_le
  have he : N - 2 + 1 = N - 1 := by omega
  rw [he]
  exact ZMod.pow_card_sub_one_eq_one hNonzero
theorem fermatInverseWord_gates_le_cubic {width N L : ℕ} (x : Word width)
    (hWidth : width ≤ L + 1) (hBits : Nat.size N ≤ L) :
    (fermatInverseWord N x).gates ≤ 61 * (L + 1)^3 := by
  rw [fermatInverseWord_gates]
  have hk : Nat.size (N - 2) ≤ L + 1 :=
    le_trans (Nat.size_le_size (Nat.sub_le N 2)) (by omega)
  have hs := Nat.mul_self_le_mul_self hWidth
  calc
    _ ≤ (58 * (L + 1) * (L + 1) + 3 * (L + 1)) * (L + 1) :=
      Nat.mul_le_mul (by nlinarith) hk
    _ ≤ 61 * (L + 1)^3 := by nlinarith

/-! ### Flagged elimination-scalar computation -/

/-- Compute the row entry divided by the first nonzero column pivot. Both
reads, inversion and multiplication execute unconditionally. A final charged
mux returns zero when the retained no-pivot flag is true. -/
def eliminationScalarWordStore4 {width : ℕ} (N : ℕ) (rowLo rowHi colLo colHi : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Word width × Bool) :=
  let pivot := readPivotWordStore4 colLo colHi cells
  let entry := readWordStore4 rowLo rowHi colLo colHi cells
  let inverse := fermatInverseWord N pivot.value.1
  let quotient := modMulWords N entry.value inverse.value
  let output := muxWord pivot.value.2 (ofNatWord width 0) quotient.value
  ⟨(output.value, pivot.value.2),
    pivot.gates + entry.gates + inverse.gates + quotient.gates + output.gates⟩

@[simp] theorem eliminationScalarWordStore4_gates {width : ℕ} (N : ℕ)
    (rl rh cl ch : Bool) (cells : Fin 4 → Fin 4 → Word width) :
    (eliminationScalarWordStore4 N rl rh cl ch cells).gates =
      (58 * width * width + 3 * width) * Nat.size (N - 2) +
        29 * width * width + 133 * width + 16 := by
  simp only [eliminationScalarWordStore4, readPivotWordStore4_gates,
    readWordStore4_gates, fermatInverseWord_gates, modMulWords_gates, muxWord_gates]
  omega

theorem eliminationScalarWordStore4_flag {width : ℕ} (N : ℕ) (rl rh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (eliminationScalarWordStore4 N rl rh cl ch cells).value.2 = true ↔
      ∀ i, wordNat (cells i (wordIndex2 cl ch)) = 0 := by
  simpa only [eliminationScalarWordStore4, readPivotWordStore4] using
    pivotAddressWordStore4_empty cl ch cells

theorem eliminationScalarWordStore4_empty {width : ℕ} (N : ℕ) (rl rh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width)
    (h : (eliminationScalarWordStore4 N rl rh cl ch cells).value.2 = true) :
    (eliminationScalarWordStore4 N rl rh cl ch cells).value.1 = ofNatWord width 0 := by
  change (readPivotWordStore4 cl ch cells).value.2 = true at h
  simp only [eliminationScalarWordStore4, muxWord_value, h, ↓reduceIte]

theorem eliminationScalarWordStore4_reduced {width N : ℕ} (rl rh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N) :
    wordNat (eliminationScalarWordStore4 N rl rh cl ch cells).value.1 < N := by
  simp only [eliminationScalarWordStore4, muxWord_value]
  split
  · simpa only [ofNatWord_nat, Nat.zero_mod] using hN
  · apply modMulWords_reduced _ _ hN hCapacity
    simpa only [readWordStore4_value] using hReduced (wordIndex2 rl rh) (wordIndex2 cl ch)

theorem readPivotWordStore4_reduced {width N : ℕ} (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hReduced : ∀ r c, wordNat (cells r c) < N) :
    wordNat (readPivotWordStore4 cl ch cells).value.1 < N := by
  simpa only [readPivotWordStore4, readWordStore4_value] using hReduced
    (wordIndex2 (pivotAddressWordStore4 cl ch cells).value.1.1
      (pivotAddressWordStore4 cl ch cells).value.1.2) (wordIndex2 cl ch)

theorem eliminationScalarWordStore4_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (rl rh cl ch : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (hCapacity : 2 * N ≤ 2 ^ width) (hReduced : ∀ r c, wordNat (cells r c) < N)
    (h : (eliminationScalarWordStore4 N rl rh cl ch cells).value.2 = false) :
    wordValueMod N (eliminationScalarWordStore4 N rl rh cl ch cells).value.1 =
      wordValueMod N (cells (wordIndex2 rl rh) (wordIndex2 cl ch)) /
        wordValueMod N (readPivotWordStore4 cl ch cells).value.1 := by
  change (readPivotWordStore4 cl ch cells).value.2 = false at h
  have hx : wordNat (readWordStore4 rl rh cl ch cells).value < N := by
    simpa only [readWordStore4_value] using hReduced (wordIndex2 rl rh) (wordIndex2 cl ch)
  simp only [eliminationScalarWordStore4, muxWord_value, h, Bool.false_eq_true, ↓reduceIte]
  rw [modMulWords_value _ _ hCapacity hx,
    fermatInverseWord_value _ hCapacity (readPivotWordStore4_reduced cl ch cells hReduced)
      (readPivotWordStore4_field_nonzero cl ch cells hReduced h), readWordStore4_value]
  rfl

theorem eliminationScalarWordStore4_gates_le_cubic {width N L : ℕ}
    (rl rh cl ch : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (hWidth : width ≤ L + 1) (hBits : Nat.size N ≤ L) :
    (eliminationScalarWordStore4 N rl rh cl ch cells).gates ≤ 239 * (L + 1)^3 := by
  have hi := fermatInverseWord_gates_le_cubic
    (readPivotWordStore4 cl ch cells).value.1 hWidth hBits
  rw [fermatInverseWord_gates] at hi
  rw [eliminationScalarWordStore4_gates]
  have hs := Nat.mul_self_le_mul_self hWidth
  have hsc : (L + 1)^2 ≤ (L + 1)^3 := by nlinarith
  nlinarith

/-! ### Scalar-connected guarded row clearing -/

/-- Compute four coordinate differences from existing scalar and row wires. -/
def scaledRowWords {width : ℕ} (N : ℕ) (k : Word width)
    (x y : Fin 4 → Word width) : Gated (Fin 4 → Word width) :=
  let p := fun c => modMulWords N k (y c)
  let d := fun c => modSubWord N (x c) (p c).value
  ⟨fun c => (d c).value, ∑ c : Fin 4, ((p c).gates + (d c).gates)⟩

@[simp] theorem scaledRowWords_gates {width : ℕ} (N : ℕ) (k : Word width)
    (x y : Fin 4 → Word width) :
    (scaledRowWords N k x y).gates = 116 * width * width + 96 * width + 4 := by
  simp [scaledRowWords]
  ring

theorem scaledRowWords_value {width N : ℕ} [NeZero N] (k : Word width)
    (x y : Fin 4 → Word width) (hc : 2 * N ≤ 2^width)
    (hk : wordNat k < N) (hx : ∀ c, wordNat (x c) < N) (c : Fin 4) :
    wordValueMod N ((scaledRowWords N k x y).value c) =
      wordValueMod N (x c) - wordValueMod N k * wordValueMod N (y c) := by
  have hp := modMulWords_reduced k (y c) (NeZero.pos N) hc hk
  have hv := modMulWords_value k (y c) hc hk
  unfold scaledRowWords wordValueMod at *
  rw [modSubWord_nat _ _ (NeZero.pos N) hc (hx c) hp, ZMod.natCast_mod]
  simpa [Nat.cast_sub hp.le, sub_eq_add_neg] using
    congrArg (fun v : ZMod N => (wordNat (x c) : ZMod N) + -v) hv

/-- Enable only the destination row, excluding the pivot and empty-column cases. -/
def clearRowEnable (dl dh pl ph empty : Bool) : Gated (Fin 4 → Bool) :=
  let dst := decodeAddress2 dl dh
  let pivot := decodeAddress2 pl ph
  let valid := emitXor empty true
  let nonpivot := fun r => emitXor (pivot.value r) true
  let target := fun r => emitAnd (dst.value r) (nonpivot r).value
  let enabled := fun r => emitAnd (target r).value valid.value
  ⟨fun r => (enabled r).value, dst.gates + pivot.gates + valid.gates +
    ∑ r : Fin 4, ((nonpivot r).gates + (target r).gates + (enabled r).gates)⟩

@[simp] theorem clearRowEnable_gates (dl dh pl ph empty : Bool) :
    (clearRowEnable dl dh pl ph empty).gates = 25 := by
  simp [clearRowEnable, emitXor, emitAnd]

theorem clearRowEnable_value (dl dh pl ph empty : Bool) (r : Fin 4) :
    (clearRowEnable dl dh pl ph empty).value r = true ↔
      r = wordIndex2 dl dh ∧ r ≠ wordIndex2 pl ph ∧ empty = false := by
  simp [clearRowEnable, emitXor, emitAnd, decodeAddress2_value, and_assoc]

/-- Concrete one-row clearing. The second pivot search is deliberately charged;
sharing it with the scalar circuit is a future optimization. -/
def clearOneRowWordStore4 {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Fin 4 → Fin 4 → Word width) :=
  let a := pivotAddressWordStore4 cl ch cells
  let k := eliminationScalarWordStore4 N dl dh cl ch cells
  let x := fun c => readFourWords dl dh (fun r => cells r c)
  let y := fun c => readFourWords a.value.1.1 a.value.1.2 (fun r => cells r c)
  let d := scaledRowWords N k.value.1 (fun c => (x c).value) (fun c => (y c).value)
  let enabled := clearRowEnable dl dh a.value.1.1 a.value.1.2 a.value.2
  let output := fun r c => muxWord (enabled.value r) (d.value c) (cells r c)
  ⟨fun r c => (output r c).value, a.gates + k.gates +
    (∑ c : Fin 4, ((x c).gates + (y c).gates)) + d.gates + enabled.gates +
    ∑ r : Fin 4, ∑ c : Fin 4, (output r c).gates⟩

@[simp] theorem clearOneRowWordStore4_gates {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (clearOneRowWordStore4 N dl dh cl ch cells).gates =
      (58*width*width+3*width)*Nat.size (N - 2) + 145*width*width + 389*width + 61 := by
  simp [clearOneRowWordStore4]
  ring

theorem clearOneRowWordStore4_word {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) :
    let a := (pivotAddressWordStore4 cl ch cells).value
    (clearOneRowWordStore4 N dl dh cl ch cells).value r c =
      if r = wordIndex2 dl dh ∧ r ≠ wordIndex2 a.1.1 a.1.2 ∧ a.2 = false then
        (scaledRowWords N (eliminationScalarWordStore4 N dl dh cl ch cells).value.1
          (fun c => cells (wordIndex2 dl dh) c)
          (fun c => cells (wordIndex2 a.1.1 a.1.2) c)).value c
      else cells r c := by
  simp only [clearOneRowWordStore4, muxWord_value, clearRowEnable_value, readFourWords_value]

theorem clearOneRowWordStore4_empty {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width)
    (h : (pivotAddressWordStore4 cl ch cells).value.2 = true) (r c : Fin 4) :
    (clearOneRowWordStore4 N dl dh cl ch cells).value r c = cells r c := by
  simp [clearOneRowWordStore4_word, h]

theorem clearOneRowWordStore4_preserves_pivot {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (c : Fin 4) :
    let a := (pivotAddressWordStore4 cl ch cells).value.1
    (clearOneRowWordStore4 N dl dh cl ch cells).value (wordIndex2 a.1 a.2) c =
      cells (wordIndex2 a.1 a.2) c := by
  simp [clearOneRowWordStore4_word]

theorem clearOneRowWordStore4_clears {width N : ℕ} [NeZero N] [Fact N.Prime]
    (dl dh cl ch : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (hc : 2*N ≤ 2^width) (hr : ∀ r c, wordNat (cells r c) < N)
    (hValid : (pivotAddressWordStore4 cl ch cells).value.2 = false)
    (hOther : wordIndex2 dl dh ≠ wordIndex2 (pivotAddressWordStore4 cl ch cells).value.1.1
      (pivotAddressWordStore4 cl ch cells).value.1.2) :
    wordValueMod N ((clearOneRowWordStore4 N dl dh cl ch cells).value
      (wordIndex2 dl dh) (wordIndex2 cl ch)) = 0 := by
  rw [clearOneRowWordStore4_word]
  simp only [hOther, hValid, ne_eq, not_false_eq_true, and_self, ↓reduceIte]
  rw [scaledRowWords_value _ _ _ hc
    (eliminationScalarWordStore4_reduced dl dh cl ch cells (NeZero.pos N) hc hr)
    (fun c => hr _ c), eliminationScalarWordStore4_value dl dh cl ch cells hc hr hValid]
  have hn := readPivotWordStore4_field_nonzero cl ch cells hr hValid
  have hv : (readPivotWordStore4 cl ch cells).value.1 =
      cells (wordIndex2 (pivotAddressWordStore4 cl ch cells).value.1.1
        (pivotAddressWordStore4 cl ch cells).value.1.2) (wordIndex2 cl ch) := by
    simp only [readPivotWordStore4, readWordStore4_value]
  rw [← hv, div_mul_cancel₀ _ hn, sub_self]
theorem clearOneRowWordStore4_reduced {width N : ℕ} (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N)
    (hc : 2 * N ≤ 2 ^ width) (hr : ∀ r c, wordNat (cells r c) < N) (r c : Fin 4) :
    wordNat ((clearOneRowWordStore4 N dl dh cl ch cells).value r c) < N := by
  rw [clearOneRowWordStore4_word]
  split
  · simp only [scaledRowWords]
    rw [modSubWord_nat _ _ hN hc (hr _ _)
      (modMulWords_reduced _ _ hN hc
        (eliminationScalarWordStore4_reduced dl dh cl ch cells hN hc hr))]
    exact Nat.mod_lt _ hN
  · exact hr r c

theorem clearOneRowWordStore4_preserves_other {width : ℕ} (N : ℕ) (dl dh cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) (h : r ≠ wordIndex2 dl dh) :
    (clearOneRowWordStore4 N dl dh cl ch cells).value r c = cells r c := by
  simp [clearOneRowWordStore4_word, h]

/-! ### Complete clearing-stage refinement -/

def fixedRowLo (r : Fin 4) : Bool := ![false, true, false, true] r
def fixedRowHi (r : Fin 4) : Bool := ![false, false, true, true] r
@[simp] theorem fixedRow_index (r : Fin 4) : wordIndex2 (fixedRowLo r) (fixedRowHi r) = r := by
  fin_cases r <;> rfl

/-- Four guarded row circuits operate on the same original store. Howell's
kernel projection also zeros the pivot row, so a charged final mask does that
only when a pivot exists. Static row labels are wiring constants. -/
def clearStageWordStore4 {width : ℕ} (N : ℕ) (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) : Gated (Fin 4 → Fin 4 → Word width) :=
  let a := pivotAddressWordStore4 cl ch cells
  let rows := fun r => clearOneRowWordStore4 N (fixedRowLo r) (fixedRowHi r) cl ch cells
  let decoded := decodeAddress2 a.value.1.1 a.value.1.2
  let valid := emitXor a.value.2 true
  let mask := fun r => emitAnd (decoded.value r) valid.value
  let output := fun r c => muxWord (mask r).value (ofNatWord width 0) ((rows r).value r c)
  ⟨fun r c => (output r c).value,
    a.gates + (∑ r : Fin 4, (rows r).gates) + decoded.gates + valid.gates +
      (∑ r : Fin 4, (mask r).gates) + ∑ r : Fin 4, ∑ c : Fin 4, (output r c).gates⟩

@[simp] theorem clearStageWordStore4_gates {width : ℕ} (N : ℕ) (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) :
    (clearStageWordStore4 N cl ch cells).gates =
      4 * ((58*width*width+3*width)*Nat.size (N-2)) + 580*width*width + 1644*width + 271 := by
  simp [clearStageWordStore4, emitXor, emitAnd]
  ring

theorem clearStageWordStore4_word {width : ℕ} (N : ℕ) (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (r c : Fin 4) :
    let a := (pivotAddressWordStore4 cl ch cells).value
    (clearStageWordStore4 N cl ch cells).value r c =
      if r = wordIndex2 a.1.1 a.1.2 ∧ a.2 = false then ofNatWord width 0
      else (clearOneRowWordStore4 N (fixedRowLo r) (fixedRowHi r) cl ch cells).value r c := by
  simp [clearStageWordStore4, muxWord_value, emitAnd, emitXor, decodeAddress2_value]

theorem pivotAddressWordStore4_howell {width N : ℕ} [NeZero N] [Fact N.Prime] (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hr : ∀ r c, wordNat (cells r c) < N) :
    let a := (pivotAddressWordStore4 cl ch cells).value
    PrimeHowell.pivot (fun r c => wordValueMod N (cells r c)) (wordIndex2 cl ch) =
      if a.2 then none else some (wordIndex2 a.1.1 a.1.2) := by
  dsimp only
  cases he : (pivotAddressWordStore4 cl ch cells).value.2 with
  | true =>
    simp only [↓reduceIte]
    rw [PrimeHowell.pivot, Fin.find?_eq_none_iff]
    have hz := (pivotAddressWordStore4_empty cl ch cells).mp he
    intro i
    simp [wordValueMod, hz i]
  | false =>
    simp only [Bool.false_eq_true, ↓reduceIte]
    rw [← Option.mem_def, PrimeHowell.pivot, Fin.mem_find?_iff]
    have hf := pivotAddressWordStore4_first cl ch cells he
    simp only [decide_eq_true_eq, ne_eq, not_not]
    exact ⟨fun h => hf.1 ((reducedWord_zero_iff _ (hr _ _)).mp h),
      fun j hj => (reducedWord_zero_iff _ (hr _ _)).mpr (hf.2 j hj)⟩

theorem clearStageWordStore4_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cl ch : Bool) (cells : Fin 4 → Fin 4 → Word width)
    (hc : 2 * N ≤ 2 ^ width) (hr : ∀ r c, wordNat (cells r c) < N) (r c : Fin 4) :
    wordValueMod N ((clearStageWordStore4 N cl ch cells).value r c) =
      PrimeHowell.clearStage (fun r c => wordValueMod N (cells r c)) (wordIndex2 cl ch) r c := by
  have hp := pivotAddressWordStore4_howell cl ch cells hr
  cases he : (pivotAddressWordStore4 cl ch cells).value.2 with
  | true =>
    simp only [he, ↓reduceIte] at hp
    rw [PrimeHowell.clearStage, hp]
    rw [clearStageWordStore4_word]
    simp only [he, Bool.true_eq_false, and_false, ↓reduceIte]
    rw [clearOneRowWordStore4_empty N _ _ cl ch cells he]
  | false =>
    simp only [he, Bool.false_eq_true, ↓reduceIte] at hp
    rw [PrimeHowell.clearStage, hp]
    have hn := readPivotWordStore4_field_nonzero cl ch cells hr he
    have hv : (readPivotWordStore4 cl ch cells).value.1 =
        cells (wordIndex2 (pivotAddressWordStore4 cl ch cells).value.1.1
          (pivotAddressWordStore4 cl ch cells).value.1.2) (wordIndex2 cl ch) := by
      simp only [readPivotWordStore4, readWordStore4_value]
    rw [hv] at hn
    rw [clearStageWordStore4_word]
    by_cases hrow : r = wordIndex2 (pivotAddressWordStore4 cl ch cells).value.1.1
      (pivotAddressWordStore4 cl ch cells).value.1.2
    · simp only [hrow, he, and_self, ↓reduceIte]
      simp only [PrimeHowell.clearMap_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul,
        mul_inv_cancel₀ hn, one_mul, sub_self]
      simp [wordValueMod, ofNatWord_nat]
    · simp only [hrow, false_and, ↓reduceIte]
      rw [clearOneRowWordStore4_word]
      simp only [fixedRow_index, hrow, ne_eq, not_false_eq_true, he, and_self, ↓reduceIte]
      rw [scaledRowWords_value _ _ _ hc
        (eliminationScalarWordStore4_reduced _ _ cl ch cells (NeZero.pos N) hc hr)
        (fun c => hr _ c), eliminationScalarWordStore4_value _ _ cl ch cells hc hr he]
      simp only [fixedRow_index, hv]
      simp [PrimeHowell.clearMap_apply, div_eq_mul_inv]

theorem clearStageWordStore4_reduced {width N : ℕ} (cl ch : Bool)
    (cells : Fin 4 → Fin 4 → Word width) (hN : 0 < N) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) (r c : Fin 4) :
    wordNat ((clearStageWordStore4 N cl ch cells).value r c) < N := by
  rw [clearStageWordStore4_word]
  split
  · simpa only [ofNatWord_nat, Nat.zero_mod] using hN
  · exact clearOneRowWordStore4_reduced _ _ _ _ cells hN hc hr r c

/-! ### Complete Boolean Howell recovery -/

def twoStageWordStore4 {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → Word width) :
    Gated (Fin 4 → Fin 4 → Word width) :=
  let first := clearStageWordStore4 N false false cells
  let second := clearStageWordStore4 N true false first.value
  ⟨second.value, first.gates + second.gates⟩

theorem twoStageWordStore4_reduced {width N : ℕ} (cells : Fin 4 → Fin 4 → Word width)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hr : ∀ r c, wordNat (cells r c) < N) :
    ∀ r c, wordNat ((twoStageWordStore4 N cells).value r c) < N := by
  simp only [twoStageWordStore4]
  exact clearStageWordStore4_reduced true false _ hN hc
    (clearStageWordStore4_reduced false false cells hN hc hr)

theorem twoStageWordStore4_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    (fun r c => wordValueMod N ((twoStageWordStore4 N cells).value r c)) =
      PrimeHowell.twoStage (fun r c => wordValueMod N (cells r c)) := by
  have hf : (fun r c => wordValueMod N ((clearStageWordStore4 N false false cells).value r c)) =
      PrimeHowell.clearStage (fun r c => wordValueMod N (cells r c)) 0 := by
    funext r c
    exact clearStageWordStore4_value false false cells hc hr r c
  funext r c
  simp only [twoStageWordStore4]
  rw [clearStageWordStore4_value true false _ hc
    (clearStageWordStore4_reduced false false cells (NeZero.pos N) hc hr), hf]
  rfl

/-- Final scalar recovery on already-cleared rows. Arithmetic is unconditional;
the output zero mux and failure flag explicitly handle missing pivots. -/
def recoverWordStore4 {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → Word width) :
    Gated (Word width × Bool) :=
  let a := pivotAddressWordStore4 true true cells
  let x := readWordStore4 a.value.1.1 a.value.1.2 false true cells
  let y := readWordStore4 a.value.1.1 a.value.1.2 true true cells
  let neg := modSubWord N (ofNatWord width 0) x.value
  let inv := fermatInverseWord N y.value
  let quotient := modMulWords N neg.value inv.value
  let output := muxWord a.value.2 (ofNatWord width 0) quotient.value
  ⟨(output.value, a.value.2), a.gates + x.gates + y.gates + neg.gates + inv.gates +
    quotient.gates + output.gates⟩

/-- Interpret circuit wires as an optional field result. This interpretation
is a specification boundary, not an uncharged executable Option conversion. -/
def decodeOptionalWord {width : ℕ} (N : ℕ) (result : Word width × Bool) : Option (ZMod N) :=
  if result.2 then none else some (wordValueMod N result.1)

theorem recoverWordStore4_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    decodeOptionalWord N (recoverWordStore4 N cells).value =
      match PrimeHowell.pivot (fun r c => wordValueMod N (cells r c)) 3 with
      | none => none
      | some i => some (-(wordValueMod N (cells i 2)) / wordValueMod N (cells i 3)) := by
  have hp := pivotAddressWordStore4_howell true true cells hr
  change PrimeHowell.pivot (fun r c => wordValueMod N (cells r c)) 3 = _ at hp
  rw [hp]
  cases he : (pivotAddressWordStore4 true true cells).value.2 with
  | true => simp [decodeOptionalWord, recoverWordStore4, he]
  | false =>
    let a := (pivotAddressWordStore4 true true cells).value.1
    let x := (readWordStore4 a.1 a.2 false true cells).value
    let y := (readWordStore4 a.1 a.2 true true cells).value
    have hx : wordNat x < N := by
      simpa only [x, readWordStore4_value] using hr (wordIndex2 a.1 a.2) (wordIndex2 false true)
    have hy : wordNat y < N := by
      simpa only [y, readWordStore4_value] using hr (wordIndex2 a.1 a.2) (wordIndex2 true true)
    have hz : wordNat (ofNatWord width 0) < N := by
      simpa only [ofNatWord_nat, Nat.zero_mod] using NeZero.pos N
    have hn : wordValueMod N y ≠ 0 := readPivotWordStore4_field_nonzero true true cells hr he
    have hneg : wordNat (modSubWord N (ofNatWord width 0) x).value < N := by
      rw [modSubWord_nat _ _ (NeZero.pos N) hc hz hx]
      exact Nat.mod_lt _ (NeZero.pos N)
    have hvneg : wordValueMod N (modSubWord N (ofNatWord width 0) x).value = -wordValueMod N x := by
      unfold wordValueMod
      rw [modSubWord_nat _ _ (NeZero.pos N) hc hz hx, ZMod.natCast_mod]
      simp [ofNatWord_nat, Nat.cast_sub hx.le]
    simp only [decodeOptionalWord, recoverWordStore4, he, Bool.false_eq_true, ↓reduceIte,
      muxWord_value]
    change some (wordValueMod N (modMulWords N (modSubWord N (ofNatWord width 0) x).value
      (fermatInverseWord N y).value).value) = _
    rw [modMulWords_value _ _ hc hneg, hvneg, fermatInverseWord_value y hc hy hn]
    simp only [x, y, readWordStore4_value, div_eq_mul_inv]
    rfl

/-- Complete four-row Boolean Howell circuit on already-materialized words. -/
def fieldHowellWordStore4 {width : ℕ} (N : ℕ) (cells : Fin 4 → Fin 4 → Word width) :
    Gated (Word width × Bool) :=
  let rows := twoStageWordStore4 N cells
  let result := recoverWordStore4 N rows.value
  ⟨result.value, rows.gates + result.gates⟩

theorem fieldHowellWordStore4_value {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    decodeOptionalWord N (fieldHowellWordStore4 N cells).value =
      PrimeHowell.fieldHowell (fun r c => wordValueMod N (cells r c)) := by
  simp only [fieldHowellWordStore4]
  rw [recoverWordStore4_value _ hc (twoStageWordStore4_reduced cells (NeZero.pos N) hc hr)]
  have hv := twoStageWordStore4_value cells hc hr
  change (match PrimeHowell.pivot (fun r c => wordValueMod N ((twoStageWordStore4 N cells).value r c)) 3 with
    | none => none
    | some i => some (-((fun r c => wordValueMod N ((twoStageWordStore4 N cells).value r c)) i 2) /
        ((fun r c => wordValueMod N ((twoStageWordStore4 N cells).value r c)) i 3))) = _
  rw [hv]
  simp only [PrimeHowell.fieldHowell]
  split <;> simp_all only

@[simp] theorem fieldHowellWordStore4_gates {width : ℕ} (N : ℕ)
    (cells : Fin 4 → Fin 4 → Word width) :
    (fieldHowellWordStore4 N cells).gates =
      9 * ((58*width*width+3*width)*Nat.size (N-2)) + 1189*width*width + 3445*width + 559 := by
  simp [fieldHowellWordStore4, twoStageWordStore4, recoverWordStore4]
  ring
theorem fieldHowellWordStore4_spec {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    PrimeHowell.FieldHowellSpec (fun r c => wordValueMod N (cells r c))
      (decodeOptionalWord N (fieldHowellWordStore4 N cells).value) := by
  rw [fieldHowellWordStore4_value cells hc hr]
  exact PrimeHowell.fieldHowell_spec _

theorem fieldHowellWordStore4_gates_le_cubic {width N L : ℕ}
    (cells : Fin 4 → Fin 4 → Word width) (hw : width ≤ L + 1) (hb : Nat.size N ≤ L) :
    (fieldHowellWordStore4 N cells).gates ≤ 5742 * (L + 1)^3 := by
  have hi := fermatInverseWord_gates_le_cubic (cells 0 0) hw hb
  rw [fermatInverseWord_gates] at hi
  rw [fieldHowellWordStore4_gates]
  have hs := Nat.mul_self_le_mul_self hw
  have hsc : (L + 1)^2 ≤ (L + 1)^3 := by nlinarith
  nlinarith

/-! ### Canonical integer Howell interface -/

theorem recoverWordStore4_reduced {width N : ℕ} (cells : Fin 4 → Fin 4 → Word width)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hr : ∀ r c, wordNat (cells r c) < N) :
    wordNat (recoverWordStore4 N cells).value.1 < N := by
  simp only [recoverWordStore4, muxWord_value]
  split
  · simpa only [ofNatWord_nat, Nat.zero_mod] using hN
  · apply modMulWords_reduced _ _ hN hc
    rw [modSubWord_nat _ _ hN hc
      (by simpa only [ofNatWord_nat, Nat.zero_mod] using hN)
      (by simpa only [readWordStore4_value] using hr _ (wordIndex2 false true))]
    exact Nat.mod_lt _ hN

theorem fieldHowellWordStore4_reduced {width N : ℕ} (cells : Fin 4 → Fin 4 → Word width)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hr : ∀ r c, wordNat (cells r c) < N) :
    wordNat (fieldHowellWordStore4 N cells).value.1 < N := by
  simp only [fieldHowellWordStore4]
  exact recoverWordStore4_reduced _ hN hc (twoStageWordStore4_reduced cells hN hc hr)

/-- Integer interpretation of result wires. This does not execute modular
reduction; reduced-output correctness justifies reading the natural word value.
Runtime decoding, integer allocation and Option construction are not gate costs. -/
def decodeIntegerWord {width : ℕ} (result : Word width × Bool) : Option ℤ :=
  if result.2 then none else some (wordNat result.1 : ℤ)

theorem decodeIntegerWord_eq_map {width N : ℕ} [NeZero N] (result : Word width × Bool)
    (hr : wordNat result.1 < N) :
    decodeIntegerWord result = (decodeOptionalWord N result).map (fun z => (z.val : ℤ)) := by
  have hv : (wordValueMod N result.1).val = wordNat result.1 := by
    simp only [wordValueMod, ZMod.val_natCast, Nat.mod_eq_of_lt hr]
  cases h : result.2 <;>
    simp only [decodeIntegerWord, decodeOptionalWord, h, Bool.false_eq_true,
      ↓reduceIte, Option.map_some, Option.map_none, hv]

theorem fieldHowellWordStore4_integer {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    decodeIntegerWord (fieldHowellWordStore4 N cells).value =
      PrimeHowell.primeHowell (fun r c => wordValueMod N (cells r c)) := by
  rw [decodeIntegerWord_eq_map _ (fieldHowellWordStore4_reduced cells (NeZero.pos N) hc hr),
    fieldHowellWordStore4_value cells hc hr]
  rfl

theorem fieldHowellWordStore4_integer_spec {width N : ℕ} [NeZero N] [Fact N.Prime]
    (cells : Fin 4 → Fin 4 → Word width) (hc : 2*N ≤ 2^width)
    (hr : ∀ r c, wordNat (cells r c) < N) :
    ECDLP.L114.HowellSpec (fun r c => wordValueMod N (cells r c))
      (decodeIntegerWord (fieldHowellWordStore4 N cells).value) := by
  rw [fieldHowellWordStore4_integer cells hc hr]
  exact PrimeHowell.primeHowell_spec _

/-- Canonical input specialization. The count covers the Boolean circuit after
input materialization. It excludes encoding, construction and output decoding. -/
def canonicalHowellWordCircuit {N : ℕ} [NeZero N] (values : Fin 4 → Fin 4 → ZMod N) :
    Gated (Word (Nat.size N + 1) × Bool) :=
  fieldHowellWordStore4 N (fun r c => canonicalResidueWord (values r c))

theorem canonicalHowellWordCircuit_integer {N : ℕ} [NeZero N] [Fact N.Prime]
    (values : Fin 4 → Fin 4 → ZMod N) :
    decodeIntegerWord (canonicalHowellWordCircuit values).value = PrimeHowell.primeHowell values := by
  rw [canonicalHowellWordCircuit, fieldHowellWordStore4_integer _
    (canonicalResidueWord_capacity N) (canonicalStore_reduced values)]
  simp [wordValueMod, canonicalResidueWord_nat]

theorem canonicalHowellWordCircuit_spec {N : ℕ} [NeZero N] [Fact N.Prime]
    (values : Fin 4 → Fin 4 → ZMod N) :
    ECDLP.L114.HowellSpec values (decodeIntegerWord (canonicalHowellWordCircuit values).value) := by
  rw [canonicalHowellWordCircuit_integer]
  exact PrimeHowell.primeHowell_spec values

theorem canonicalHowellWordCircuit_gates_le {N L : ℕ} [NeZero N]
    (values : Fin 4 → Fin 4 → ZMod N) (hBits : Nat.size N ≤ L) :
    (canonicalHowellWordCircuit values).gates ≤ 5742 * (L + 1)^3 := by
  exact fieldHowellWordStore4_gates_le_cubic _ (by omega) hBits

/-! ### Actual circuit families along growing schedules -/

/-- The actual emitted-gate count of a family of canonical four-row circuits.
The first parameter permits arity-dependent inputs; each store still has four rows. -/
def canonicalHowellFamilyGates (modulus : ℕ → ℕ → ℕ)
    [∀ m L, NeZero (modulus m L)]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L)) (m L : ℕ) : ℕ :=
  (canonicalHowellWordCircuit (values m L)).gates

/-- A two-bit floor makes the all-length schedule interface meaningful even
at L=0 or L=1. Requiring a prime modulus to fit in zero bits would be vacuous. -/
theorem canonicalHowellFamilyGates_le_polynomial (modulus : ℕ → ℕ → ℕ)
    [∀ m L, NeZero (modulus m L)]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L))
    (hBits : ∀ m L, Nat.size (modulus m L) ≤ max L 2) (m L : ℕ) :
    canonicalHowellFamilyGates modulus values m L ≤ LengthPolynomialCost 155034 3 m L := by
  have h := canonicalHowellWordCircuit_gates_le (values m L) (hBits m L)
  have hf : max L 2 + 1 ≤ 3 * (L + 1) := by omega
  have hp : (max L 2 + 1)^3 ≤ (3 * (L + 1))^3 := Nat.pow_le_pow_left hf 3
  change (canonicalHowellWordCircuit (values m L)).gates ≤ 155034 * (L + 1)^3
  calc
    _ ≤ 5742 * (max L 2 + 1)^3 := h
    _ ≤ 5742 * (3 * (L + 1))^3 := Nat.mul_le_mul_left _ hp
    _ = _ := by ring

theorem canonicalHowellFamilyGates_along_schedule (modulus : ℕ → ℕ → ℕ)
    [∀ m L, NeZero (modulus m L)]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L))
    (hBits : ∀ m L, Nat.size (modulus m L) ≤ max L 2) (schedule : ℕ → ℕ) :
    AlongScheduleSubexponential (canonicalHowellFamilyGates modulus values) schedule := by
  exact alongScheduleSubexponential_of_le
    (canonicalHowellFamilyGates_le_polynomial modulus values hBits)
    (lengthPolynomialCost_along_schedule 155034 3 schedule)

/-- The implemented circuit, rather than a hypothetical operation-price
ledger, supplies this gate-only production-schedule obligation. -/
theorem canonicalHowellFamilyGates_along_production_schedule (modulus : ℕ → ℕ → ℕ)
    [∀ m L, NeZero (modulus m L)]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L))
    (hBits : ∀ m L, Nat.size (modulus m L) ≤ max L 2) :
    AlongScheduleSubexponential (canonicalHowellFamilyGates modulus values)
      ProductionGrowingSchedule :=
  canonicalHowellFamilyGates_along_schedule modulus values hBits ProductionGrowingSchedule

/-- Semantic correctness holds for each scheduled circuit independently of
any unresolved runtime-cost interpretation. -/
theorem canonicalHowellFamily_scheduled_spec (modulus : ℕ → ℕ → ℕ)
    [∀ m L, NeZero (modulus m L)] [∀ m L, Fact (modulus m L).Prime]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L)) (L : ℕ) :
    ECDLP.L114.HowellSpec (values (ProductionGrowingSchedule L) L)
      (decodeIntegerWord (canonicalHowellWordCircuit
        (values (ProductionGrowingSchedule L) L)).value) :=
  canonicalHowellWordCircuit_spec _

/-- A runtime bridge must still be supplied for a chosen machine. Input/output conversion, circuit construction and allocation belong in
boundaryWork; simulationWork bounds the charge for evaluating each gate. -/
theorem canonicalHowellFamily_runtime_along_production_schedule
    (modulus : ℕ → ℕ → ℕ) [∀ m L, NeZero (modulus m L)]
    (values : (m L : ℕ) → Fin 4 → Fin 4 → ZMod (modulus m L))
    (hBits : ∀ m L, Nat.size (modulus m L) ≤ max L 2)
    (runtime boundaryWork simulationWork : ℕ → ℕ → ℕ)
    (hRuntime : ∀ m L, runtime m L ≤ boundaryWork m L +
      simulationWork m L * canonicalHowellFamilyGates modulus values m L)
    (hBoundary : AlongScheduleSubexponential boundaryWork ProductionGrowingSchedule)
    (hSimulation : AlongScheduleSubexponential simulationWork ProductionGrowingSchedule) :
    AlongScheduleSubexponential runtime ProductionGrowingSchedule := by
  apply alongScheduleSubexponential_of_le hRuntime
  apply PrimeHowellBitCost.alongScheduleSubexponential_add hBoundary
  exact alongScheduleSubexponential_mul hSimulation
    (canonicalHowellFamilyGates_along_production_schedule modulus values hBits)
end TensorBoundaryBounds.PrimeModularGates
