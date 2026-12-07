import MachinePointRecordInvariant

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

theorem splitBitPrefix_value_length (shape : List Unit) (bits front tail : List Bool)
    (h : (splitBitPrefix shape bits).value = some (front,tail)) : front.length = shape.length := by
  induction shape generalizing bits front tail with
  | nil => simp only [splitBitPrefix,Option.some.injEq,Prod.mk.injEq] at h; rw [← h.1]; rfl
  | cons u shape ih =>
    cases bits with
    | nil => simp [splitBitPrefix] at h
    | cons b bits =>
      simp only [splitBitPrefix] at h
      cases he : (splitBitPrefix shape bits).value with
      | none => simp [he] at h
      | some pair =>
        simp only [he,Option.map_some,Option.some.injEq,Prod.mk.injEq] at h
        rw [← h.1]
        have hl := ih bits pair.1 pair.2 he
        simp only [List.length_cons,hl]

def parsePointRecord (shape : List Unit) (bits : List Bool) :
    Counted (Option (Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)) :=
  match bits with
  | [] => ⟨none,1⟩
  | finite :: bits =>
    let first := splitBitPrefix shape bits
    match hfirst : first.value with
    | none => ⟨none,first.steps+2⟩
    | some (xs,rest) =>
      let second := splitBitPrefix shape rest
      match hsecond : second.value with
      | none => ⟨none,first.steps+second.steps+3⟩
      | some (_, _ :: _) => ⟨none,first.steps+second.steps+3⟩
      | some (ys,[]) =>
        ⟨some (finite,⟨xs,splitBitPrefix_value_length shape bits xs rest hfirst⟩,
          ⟨ys,splitBitPrefix_value_length shape rest ys [] hsecond⟩),first.steps+second.steps+3⟩

theorem parsePointRecord_words (shape : List Unit) (finite : Bool)
    (X Y : PrimeModularGates.Word shape.length) :
    parsePointRecord shape (finite :: (X.val ++ Y.val)) =
      ⟨some (finite,X,Y),4*shape.length+5⟩ := by
  have hsecond : splitBitPrefix shape Y.val = ⟨some (Y.val,[]),2*shape.length+1⟩ := by
    simpa only [List.append_nil] using splitBitPrefix_append shape Y.val [] Y.property
  have hfirst := splitBitPrefix_append shape X.val Y.val X.property
  simp only [parsePointRecord]
  split
  · rename_i he
    rw [hfirst] at he
    contradiction
  · rename_i xs rest he
    have hp : (X.val,Y.val) = (xs,rest) := by simpa only [hfirst,Option.some.injEq] using he
    cases hp
    split
    · rename_i he2
      simp [hsecond] at he2
    · rename_i ys z zs he2
      simp [hsecond] at he2
    · rename_i ys he2
      have hy : Y.val = ys := by simpa only [hsecond,Option.some.injEq,Prod.mk.injEq,and_true] using he2
      subst ys
      simp only [hfirst,hsecond]
      congr 1
      omega

theorem parsePointRecord_steps_le (shape : List Unit) (bits : List Bool) :
    (parsePointRecord shape bits).steps ≤ 4*shape.length+5 := by
  cases bits with
  | nil => simp [parsePointRecord]
  | cons finite bits =>
    have h1 := splitBitPrefix_steps_le shape bits
    simp only [parsePointRecord]
    split
    · dsimp only; omega
    · rename_i xs rest he
      have h2 := splitBitPrefix_steps_le shape rest
      split <;> dsimp only <;> omega

def runPointBinaryParsed (shape : List Unit) (N : ℕ) (a b : Bool)
    (words : Fin 7 → PrimeModularGates.Word shape.length) :
    Counted (Option (Bool × PrimeModularGates.Word shape.length × PrimeModularGates.Word shape.length)) :=
  let run := runPointBinaryWords N a b words
  match run.value with
  | none => ⟨none,run.steps+1⟩
  | some bits =>
    let parsed := parsePointRecord shape bits
    ⟨parsed.value,run.steps+parsed.steps+1⟩

theorem runPointBinaryParsed_output (shape : List Unit) (N : ℕ) (a b : Bool)
    (words : Fin 7 → PrimeModularGates.Word shape.length) (finite : Bool)
    (X Y : PrimeModularGates.Word shape.length)
    (hout : (runPointBinaryWords N a b words).value = some (finite :: (X.val ++ Y.val))) :
    runPointBinaryParsed shape N a b words =
      ⟨some (finite,X,Y),(runPointBinaryWords N a b words).steps+4*shape.length+6⟩ := by
  simp only [runPointBinaryParsed,hout,parsePointRecord_words]
  generalize hs : (runPointBinaryWords N a b words).steps = steps
  congr 1

theorem runPointBinaryParsed_steps_le (shape : List Unit) (N : ℕ) (a b : Bool)
    (words : Fin 7 → PrimeModularGates.Word shape.length) :
    (runPointBinaryParsed shape N a b words).steps ≤
      (runPointBinaryWords N a b words).steps+4*shape.length+6 := by
  simp only [runPointBinaryParsed]
  split
  · dsimp only; omega
  · rename_i bits he
    have h := parsePointRecord_steps_le shape bits
    dsimp only
    omega

theorem runPointBinaryParsed_point_add (shape : List Unit) {N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a b : Bool) (words : Fin 7 → PrimeModularGates.Word shape.length)
    (hone : words 5 = PrimeModularGates.ofNatWord shape.length 1)
    (hmod : words 6 = PrimeModularGates.ofNatWord shape.length N)
    (hc : 2*N ≤ 2^shape.length)
    (hr : ∀ i : Fin 7, i.val < 5 → PrimeModularGates.wordNat (words i) < N)
    (hcoeff : PrimeModularGates.wordValueMod N (words 4) = W.a₄)
    (hA : a = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 0))
      (PrimeModularGates.wordValueMod N (words 2)))
    (hB : b = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 1))
      (PrimeModularGates.wordValueMod N (words 3))) :
    let P : W.Point := if h : a = true then Point.some _ _ (hA h) else 0
    let Q : W.Point := if h : b = true then Point.some _ _ (hB h) else 0
    ∃ (finite : Bool) (X Y : PrimeModularGates.Word shape.length),
      (runPointBinaryParsed shape N a b words).value = some (finite,X,Y) ∧
      PrimeModularGates.wordNat X < N ∧ PrimeModularGates.wordNat Y < N ∧
      if finite = true then
        ∃ hOut : W.Nonsingular (PrimeModularGates.wordValueMod N X) (PrimeModularGates.wordValueMod N Y),
          Point.some _ _ hOut = P+Q
      else P+Q = 0 := by
  dsimp only
  obtain ⟨finite,X,Y,hout,hx,hy,hs⟩ := runPointBinaryWords_closed_point_add W hW a b words hone hmod hc hr hcoeff hA hB
  have hp := runPointBinaryParsed_output shape N a b words finite X Y hout
  exact ⟨finite,X,Y,congrArg Counted.value hp,hx,hy,hs⟩

end TensorBoundaryBounds.BooleanNetlist
