import MachineBooleanNetlist
import FactoringAux.Trial.Bits
import ECDLP.L61_Challenge

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

def canonicalWordBits : List Bool → Counted (List Bool)
  | [] => ⟨[],1⟩
  | bit :: bits =>
    let tail := canonicalWordBits bits
    ⟨if bit = false ∧ tail.value = [] then [] else bit :: tail.value,tail.steps+4⟩

theorem canonicalWordBits_value (bits : List Bool) :
    (canonicalWordBits bits).value = Computability.encodeNat (PrimeModularGates.decode bits) := by
  induction bits with
  | nil => rfl
  | cons bit bits ih =>
    simp only [canonicalWordBits,ih,Factoring.Aux.Trial.encodeNat_eq_nil_iff,PrimeModularGates.decode]
    rw [Nat.add_comm bit.toNat,Factoring.Aux.Trial.encodeNat_two_mul_add]

theorem canonicalWordBits_steps (bits : List Bool) :
    (canonicalWordBits bits).steps = 4*bits.length+1 := by
  induction bits with
  | nil => rfl
  | cons bit bits ih => simp only [canonicalWordBits,ih,List.length_cons]; omega

theorem canonicalWordBits_length (bits : List Bool) :
    (canonicalWordBits bits).value.length ≤ bits.length := by
  induction bits with
  | nil => rfl
  | cons bit bits ih =>
    simp only [canonicalWordBits,List.length_cons]
    split <;> simp only [List.length_nil,List.length_cons] <;> omega

def writeInputBlock : List Bool → List Bool → Counted (List Bool)
  | [], suffix => ⟨false :: suffix,1⟩
  | bit :: bits, suffix =>
    let tail := writeInputBlock bits suffix
    ⟨true :: bit :: tail.value,tail.steps+3⟩

theorem writeInputBlock_value (bits suffix : List Bool) :
    (writeInputBlock bits suffix).value = ECDLP.L61.block bits ++ suffix := by
  induction bits with
  | nil => rfl
  | cons bit bits ih => simp only [writeInputBlock,ih,ECDLP.L61.block_cons,List.cons_append]

theorem writeInputBlock_steps (bits suffix : List Bool) :
    (writeInputBlock bits suffix).steps = 3*bits.length+1 := by
  induction bits with
  | nil => rfl
  | cons bit bits ih => simp only [writeInputBlock,ih,List.length_cons]; omega

def writeWordBlock (bits suffix : List Bool) : Counted (List Bool) :=
  let canonical := canonicalWordBits bits
  let encoded := writeInputBlock canonical.value suffix
  ⟨encoded.value,canonical.steps+encoded.steps+1⟩

theorem writeWordBlock_value (bits suffix : List Bool) :
    (writeWordBlock bits suffix).value =
      ECDLP.L61.block (Computability.encodeNat (PrimeModularGates.decode bits)) ++ suffix := by
  simp only [writeWordBlock,writeInputBlock_value,canonicalWordBits_value]

theorem writeWordBlock_steps_le (bits suffix : List Bool) :
    (writeWordBlock bits suffix).steps ≤ 7*bits.length+3 := by
  have h := canonicalWordBits_length bits
  simp only [writeWordBlock,writeInputBlock_steps,canonicalWordBits_steps]
  omega

def writeWordBlocks {width : ℕ} : {n : ℕ} →
    (Fin n → PrimeModularGates.Word width) → List Bool → Counted (List Bool)
  | 0, _, suffix => ⟨suffix,1⟩
  | _+1, words, suffix =>
    let tail := writeWordBlocks (fun i => words i.succ) suffix
    let head := writeWordBlock (words 0).val tail.value
    ⟨head.value,tail.steps+head.steps+1⟩

theorem writeWordBlocks_value {width n : ℕ} (words : Fin n → PrimeModularGates.Word width)
    (suffix : List Bool) :
    (writeWordBlocks words suffix).value =
      (List.ofFn (fun i => ECDLP.L61.block (Computability.encodeNat (PrimeModularGates.wordNat (words i))))).flatten ++ suffix := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [writeWordBlocks,writeWordBlock_value,ih,List.ofFn_succ,List.flatten_cons,List.append_assoc,
      PrimeModularGates.wordNat]

theorem writeWordBlocks_steps_le {width n : ℕ} (words : Fin n → PrimeModularGates.Word width)
    (suffix : List Bool) :
    (writeWordBlocks words suffix).steps ≤ n*(7*width+4)+1 := by
  induction n with
  | zero => simp [writeWordBlocks]
  | succ n ih =>
    have ht := ih (fun i => words i.succ)
    have hh := writeWordBlock_steps_le (words 0).val (writeWordBlocks (fun i => words i.succ) suffix).value
    rw [(words 0).property] at hh
    simp only [writeWordBlocks]
    nlinarith

def encodeQueryInput {width : ℕ} (words : Fin 5 → PrimeModularGates.Word width) : Counted (List Bool) :=
  let body := writeWordBlocks words []
  let prefixed := writeInputBlock [] body.value
  ⟨prefixed.value,body.steps+prefixed.steps+1⟩

theorem encodeQueryInput_value {width : ℕ} (words : Fin 5 → PrimeModularGates.Word width) :
    (encodeQueryInput words).value = ECDLP.L61.encB
      (PrimeModularGates.wordNat (words 0),PrimeModularGates.wordNat (words 1),
       PrimeModularGates.wordNat (words 2),PrimeModularGates.wordNat (words 3),
       PrimeModularGates.wordNat (words 4),[]) := by
  simp only [encodeQueryInput,writeInputBlock_value,writeWordBlocks_value,ECDLP.L61.encB,
    List.ofFn_succ,List.ofFn_zero,List.flatten_cons,List.flatten_nil,List.append_nil,
    List.flatMap_cons,List.flatMap_nil]
  rfl

theorem encodeQueryInput_steps_le {width : ℕ} (words : Fin 5 → PrimeModularGates.Word width) :
    (encodeQueryInput words).steps ≤ 35*width+23 := by
  have h := writeWordBlocks_steps_le words []
  simp only [encodeQueryInput,writeInputBlock_steps,List.length_nil]
  omega

def encodeFiniteQuery {width : ℕ} (p a b : PrimeModularGates.Word width)
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width) : Counted (Option (List Bool)) :=
  if r.1 then
    let encoded := encodeQueryInput ![p,a,b,r.2.1,r.2.2]
    ⟨some encoded.value,encoded.steps+1⟩
  else ⟨none,1⟩

theorem encodeFiniteQuery_value {width : ℕ} (p a b : PrimeModularGates.Word width)
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width) :
    (encodeFiniteQuery p a b r).value = if r.1 then some (ECDLP.L61.encB
      (PrimeModularGates.wordNat p,PrimeModularGates.wordNat a,PrimeModularGates.wordNat b,
       PrimeModularGates.wordNat r.2.1,PrimeModularGates.wordNat r.2.2,[])) else none := by
  simp only [encodeFiniteQuery]
  split
  · rw [encodeQueryInput_value]
    rfl
  · rfl

theorem encodeFiniteQuery_steps_le {width : ℕ} (p a b : PrimeModularGates.Word width)
    (r : Bool × PrimeModularGates.Word width × PrimeModularGates.Word width) :
    (encodeFiniteQuery p a b r).steps ≤ 35*width+24 := by
  have h := encodeQueryInput_steps_le ![p,a,b,r.2.1,r.2.2]
  simp only [encodeFiniteQuery]
  split <;> dsimp only <;> omega

end TensorBoundaryBounds.BooleanNetlist
