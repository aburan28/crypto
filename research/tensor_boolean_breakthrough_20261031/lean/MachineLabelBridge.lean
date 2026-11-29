import MachineOracleBridge
import ECDLP.L92_Count

/-!
# Executable labels for decomposition-machine output

`ECDLP.strings` writes every factor-base point as a fixed-width big-endian
x-coordinate followed by one y-sign bit.  This module gives that representation
an executable decoder and uses the direct row label `2 * x + sign`.  The row
space has size `2 * B`; unlike `factorBaseEquivFin`, it does not depend on an
arbitrary finite equivalence or classical choice.

The final point-valued row map is deliberately semantic: invalid labels map to
zero and valid labels choose their unique short-Weierstrass point.  The parser
itself is executable.  A separate machine-cost refinement for the list
operations and point reconstruction remains an end-to-end obligation.
-/

namespace TensorBoundaryBounds

open scoped BigOperators

/-- Interpret a big-endian list of bits as a natural number. -/
def decodeBigEndian (bits : List Bool) : ℕ :=
  Nat.ofDigits 2 (bits.reverse.map Bool.toNat)

/-- The exact fixed-width big-endian encoding used for x-coordinates in
`ECDLP.strings`. -/
def encodeBigEndian (width value : ℕ) : List Bool :=
  (List.range width).reverse.map value.testBit

private theorem testBit_toNat (value i : ℕ) :
    (value.testBit i).toNat = value / 2 ^ i % 2 := by
  rw [Nat.testBit_eq_decide_div_mod_eq]
  have reduced_lt_two : value / 2 ^ i % 2 < 2 :=
    Nat.mod_lt _ (by norm_num)
  by_cases one : value / 2 ^ i % 2 = 1
  · simp [one]
  · have zero : value / 2 ^ i % 2 = 0 := by omega
    simp [zero]

private theorem getD_digitsAppend (width value i : ℕ) (i_lt : i < width) :
    (Nat.digitsAppend 2 width value).getD i 0 =
      (Nat.digits 2 value).getD i 0 := by
  rw [List.getD_eq_getElem?_getD, List.getD_eq_getElem?_getD]
  by_cases inside : i < (Nat.digits 2 value).length
  · rw [Nat.digitsAppend, List.getElem?_append_left inside]
  · have digits_le : (Nat.digits 2 value).length ≤ i := by omega
    have padding_index :
        i - (Nat.digits 2 value).length <
          width - (Nat.digits 2 value).length :=
      Nat.sub_lt_sub_right digits_le i_lt
    rw [Nat.digitsAppend, List.getElem?_append_right digits_le]
    simp [padding_index, List.getElem?_eq_none digits_le]

private theorem digitsAppend_eq_testBits (width value : ℕ)
    (value_lt : value < 2 ^ width) :
    Nat.digitsAppend 2 width value =
      (List.range width).map fun i => (value.testBit i).toNat := by
  apply List.ext_getElem
  · rw [Nat.length_digitsAppend (by omega) width value_lt]
    simp
  · intro i leftBound rightBound
    rw [← List.getD_eq_getElem _ 0 leftBound,
      getD_digitsAppend width value i (by simpa using rightBound),
      Nat.getD_digits value i (by omega)]
    simpa using (testBit_toNat value i).symm

/-- The executable decoder is a left inverse of the exact machine encoding on
the whole advertised fixed-width range. -/
theorem decodeBigEndian_encodeBigEndian (width value : ℕ)
    (value_lt : value < 2 ^ width) :
    decodeBigEndian (encodeBigEndian width value) = value := by
  change Nat.ofDigits 2
    (((((List.range width).reverse.map value.testBit)).reverse).map Bool.toNat) = value
  simp [List.map_reverse, Function.comp_def]
  rw [← digitsAppend_eq_testBits width value value_lt]
  simpa [Nat.digitsAppend] using Nat.ofDigits_digits 2 value

/-- Strict decoder for one machine point block: exactly `width` x-bits and one
sign bit are required. -/
def decodePointChunk (width : ℕ) (bits : List Bool) : Option (ℕ × Bool) :=
  if length_ok : bits.length = width + 1 then
    some (decodeBigEndian (bits.take width), bits.get ⟨width, by omega⟩)
  else
    none

/-- One point block in exactly the format used by `ECDLP.strings`. -/
def encodePointChunk (width value : ℕ) (sign : Bool) : List Bool :=
  encodeBigEndian width value ++ [sign]

theorem encodePointChunk_length (width value : ℕ) (sign : Bool) :
    (encodePointChunk width value sign).length = width + 1 := by
  simp [encodePointChunk, encodeBigEndian]

/-- Exact point-block round trip. -/
theorem decodePointChunk_encodePointChunk (width value : ℕ) (sign : Bool)
    (value_lt : value < 2 ^ width) :
    decodePointChunk width (encodePointChunk width value sign) =
      some (value, sign) := by
  simp [decodePointChunk, encodePointChunk, encodeBigEndian, List.map_reverse]
  simpa [encodeBigEndian, List.map_reverse] using
    decodeBigEndian_encodeBigEndian width value value_lt

/-- Numeric row label read directly from the machine block. -/
def canonicalLabelNat (x : ℕ) (sign : Bool) : ℕ :=
  2 * x + sign.toNat

theorem canonicalLabelNat_lt (B x : ℕ) (sign : Bool) (x_lt : x < B) :
    canonicalLabelNat x sign < 2 * B := by
  cases sign <;> simp [canonicalLabelNat] <;> omega

/-- Direct row label in a `2B`-row space. -/
def canonicalLabel (B x : ℕ) (sign : Bool) (x_lt : x < B) : Fin (2 * B) :=
  ⟨canonicalLabelNat x sign, canonicalLabelNat_lt B x sign x_lt⟩

/-- Decode one fixed-width point block and reject coordinates outside the
factor-base interval. -/
def decodeCanonicalLabel (B width : ℕ) (bits : List Bool) :
    Option (Fin (2 * B)) := do
  let point ← decodePointChunk width bits
  if x_lt : point.1 < B then
    some (canonicalLabel B point.1 point.2 x_lt)
  else
    none

theorem decodeCanonicalLabel_encodePointChunk (B width x : ℕ) (sign : Bool)
    (x_lt : x < B) (width_covers : x < 2 ^ width) :
    decodeCanonicalLabel B width (encodePointChunk width x sign) =
      some (canonicalLabel B x sign x_lt) := by
  rw [decodeCanonicalLabel, decodePointChunk_encodePointChunk width x sign width_covers]
  simp [x_lt]

/-- Strict parser for the complete flattened machine witness.  It consumes
exactly `arity` blocks and rejects both truncation and trailing data. -/
def decodeMachineLabels (B width : ℕ) :
    ℕ → List Bool → Option (List (Fin (2 * B)))
  | 0, bits => if bits.isEmpty then some [] else none
  | arity + 1, bits => do
      let first ← decodeCanonicalLabel B width (bits.take (width + 1))
      let rest ← decodeMachineLabels B width arity (bits.drop (width + 1))
      some (first :: rest)

/-- Flatten a list of canonical point pairs in the machine's exact block
format. -/
def encodeMachineLabels {B : ℕ} (width : ℕ) (points : List (Fin B × Bool)) :
    List Bool :=
  (points.map fun point => encodePointChunk width point.1.val point.2).flatten

/-- The full parser round trip.  Its only numeric premise says the chosen bit
width covers the entire x-coordinate interval. -/
theorem decodeMachineLabels_encodeMachineLabels {B width : ℕ}
    (points : List (Fin B × Bool)) (base_covers : B ≤ 2 ^ width) :
    decodeMachineLabels B width points.length
        (encodeMachineLabels width points) =
      some (points.map fun point =>
        canonicalLabel B point.1.val point.2 point.1.isLt) := by
  induction points with
  | nil => simp [decodeMachineLabels, encodeMachineLabels]
  | cons point points inductionHypothesis =>
      have point_covers : point.1.val < 2 ^ width :=
        point.1.isLt.trans_le base_covers
      simp only [encodeMachineLabels] at inductionHypothesis
      simp [encodeMachineLabels, decodeMachineLabels,
        encodePointChunk_length, decodeCanonicalLabel_encodePointChunk,
        point.1.isLt, point_covers, inductionHypothesis]

/-- A point's direct numeric row label. -/
def pointLabelNat {p : ℕ} (W : WeierstrassCurve (ZMod p))
    (P : W.toAffine.Point) : ℕ :=
  canonicalLabelNat (ECDLP.L92.encP W P).1 (ECDLP.L92.encP W P).2

theorem encP_eq_of_pointLabelNat_eq {p : ℕ}
    (W : WeierstrassCurve (ZMod p)) {P Q : W.toAffine.Point}
    (sameLabel : pointLabelNat W P = pointLabelNat W Q) :
    ECDLP.L92.encP W P = ECDLP.L92.encP W Q := by
  unfold pointLabelNat at sameLabel
  generalize pEncoding : ECDLP.L92.encP W P = encodedP at sameLabel ⊢
  generalize qEncoding : ECDLP.L92.encP W Q = encodedQ at sameLabel ⊢
  rcases encodedP with ⟨px, ps⟩
  rcases encodedQ with ⟨qx, qs⟩
  change canonicalLabelNat px ps = canonicalLabelNat qx qs at sameLabel
  cases ps <;> cases qs <;>
    simp [canonicalLabelNat] at sameLabel ⊢ <;> omega

/-- Semantic factor-base row map for the direct labels.  A valid label has a
unique nonzero point on a short Weierstrass curve; invalid spare labels map to
zero. -/
noncomputable def pointOfCanonicalLabel {p : ℕ}
    (W : WeierstrassCurve (ZMod p)) (B : ℕ)
    (label : Fin (2 * B)) : W.toAffine.Point := by
  classical
  exact if existsPoint : ∃ P : W.toAffine.Point,
      P ≠ 0 ∧ (ECDLP.L92.encP W P).1 < B ∧
        pointLabelNat W P = label.val then
    existsPoint.choose
  else
    0

/-- Direct labels decode to the original nonzero short-Weierstrass point. -/
theorem pointOfCanonicalLabel_canonical {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p))
    (a1_zero : W.a₁ = 0) (a3_zero : W.a₃ = 0)
    (B : ℕ) (P : W.toAffine.Point) (P_nonzero : P ≠ 0)
    (x_lt : (ECDLP.L92.encP W P).1 < B) :
    pointOfCanonicalLabel W B
        (canonicalLabel B (ECDLP.L92.encP W P).1
          (ECDLP.L92.encP W P).2 x_lt) = P := by
  classical
  have existsPoint : ∃ Q : W.toAffine.Point,
      Q ≠ 0 ∧ (ECDLP.L92.encP W Q).1 < B ∧
        pointLabelNat W Q =
          (canonicalLabel B (ECDLP.L92.encP W P).1
            (ECDLP.L92.encP W P).2 x_lt).val :=
    ⟨P, P_nonzero, x_lt, rfl⟩
  rw [pointOfCanonicalLabel, dif_pos existsPoint]
  let Q := existsPoint.choose
  have Q_spec := existsPoint.choose_spec
  apply ECDLP.L92.encP_inj W a1_zero a3_zero Q_spec.1 P_nonzero
  apply encP_eq_of_pointLabelNat_eq W
  exact Q_spec.2.2

theorem encP_fst_eq_xco_val {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p)) (P : W.toAffine.Point) :
    (ECDLP.L92.encP W P).1 = (ECDLP.L43.xco W.toAffine P).val := by
  cases P <;> rfl

/-- Direct labels for a checked decomposition tuple. -/
def canonicalDecTupleLabels {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p)) (B n : ℕ)
    (R : W.toAffine.Point) (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R) :
    Fin (n + 1) → Fin (2 * B) := fun j =>
  canonicalLabel B (ECDLP.L92.encP W (t j)).1
    (ECDLP.L92.encP W (t j)).2 (by
      rw [encP_fst_eq_xco_val]
      exact ((ECDLP.L46.mem_Dec (fun x : ZMod p => x.val < B) n R t).1
        membership).1 j |>.2)

theorem pointOfCanonicalLabel_decTuple {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p))
    (a1_zero : W.a₁ = 0) (a3_zero : W.a₃ = 0)
    (B n : ℕ) (R : W.toAffine.Point)
    (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R)
    (j : Fin (n + 1)) :
    pointOfCanonicalLabel W B
      (canonicalDecTupleLabels W B n R t membership j) = t j := by
  apply pointOfCanonicalLabel_canonical W a1_zero a3_zero
  exact ((ECDLP.L46.mem_Dec (fun x : ZMod p => x.val < B) n R t).1
    membership).1 j |>.1

/-- The direct `2B` labels satisfy the exact row equation required by the v2
collector.  No arbitrary factor-base enumeration occurs. -/
theorem canonicalDecTupleLabels_sum {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p))
    (a1_zero : W.a₁ = 0) (a3_zero : W.a₃ = 0)
    (B n : ℕ) (R : W.toAffine.Point)
    (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R) :
    ∑ j, pointOfCanonicalLabel W B
      (canonicalDecTupleLabels W B n R t membership j) = R := by
  rw [Finset.sum_congr rfl (fun j _ =>
    pointOfCanonicalLabel_decTuple W a1_zero a3_zero
      B n R t membership j)]
  exact ((ECDLP.L46.mem_Dec (fun x : ZMod p => x.val < B) n R t).1
    membership).2.2

/-- The finite coordinate/sign data underlying a checked decomposition. -/
def decTupleEncodingData {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p)) (B n : ℕ)
    (R : W.toAffine.Point) (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R) :
    List (Fin B × Bool) :=
  List.ofFn fun j =>
    (⟨(ECDLP.L92.encP W (t j)).1, by
      rw [encP_fst_eq_xco_val]
      exact ((ECDLP.L46.mem_Dec (fun x : ZMod p => x.val < B) n R t).1
        membership).1 j |>.2⟩,
      (ECDLP.L92.encP W (t j)).2)

theorem encodeMachineLabels_decTuple_eq_strOf {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p)) (B n : ℕ)
    (R : W.toAffine.Point) (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R) :
    encodeMachineLabels (Nat.size B)
        (decTupleEncodingData W B n R t membership) =
      ECDLP.L44.strOf p (Nat.size B)
        (fun i => ECDLP.L30.coord _ (t i)) := by
  unfold encodeMachineLabels decTupleEncodingData ECDLP.L44.strOf
  rw [List.map_ofFn]
  congr 1
  apply List.ofFn_inj.mpr
  funext i
  simp only [Function.comp_apply]
  unfold encodePointChunk encodeBigEndian ECDLP.L44.chunk
    ECDLP.L92.encP ECDLP.L92.xyP
  cases t i <;> rfl

/-- Parsing the exact flattened bitstring of a checked decomposition returns
the same direct labels used by the sound row theorem. -/
theorem decodeMachineLabels_decTuple {p : ℕ} [Fact p.Prime]
    (W : WeierstrassCurve (ZMod p)) (B n : ℕ)
    (R : W.toAffine.Point) (t : Fin (n + 1) → W.toAffine.Point)
    (membership :
      t ∈ ECDLP.L46.Dec W.toAffine (fun x => x.val < B) n R) :
    decodeMachineLabels B (Nat.size B) (n + 1)
        (encodeMachineLabels (Nat.size B)
          (decTupleEncodingData W B n R t membership)) =
      some (List.ofFn (canonicalDecTupleLabels W B n R t membership)) := by
  have base_covers : B ≤ 2 ^ Nat.size B := (Nat.lt_size_self B).le
  have parsed := decodeMachineLabels_encodeMachineLabels
    (decTupleEncodingData W B n R t membership) base_covers
  have data_length :
      (decTupleEncodingData W B n R t membership).length = n + 1 := by
    simp [decTupleEncodingData]
  rw [data_length] at parsed
  have labels_eq :
      (decTupleEncodingData W B n R t membership).map (fun point =>
        canonicalLabel B point.1.val point.2 point.1.isLt) =
        List.ofFn (canonicalDecTupleLabels W B n R t membership) := by
    rw [decTupleEncodingData, List.map_ofFn]
    apply List.ofFn_inj.mpr
    funext j
    apply Fin.ext
    rfl
  rw [labels_eq] at parsed
  exact parsed

/-- Every genuine member of the upstream decomposition language parses to a
sound collector row in the direct `2B` label space. -/
theorem decodeMachineLabels_of_mem_strings {p : ℕ} [Fact p.Prime]
    (n a b : ℕ) (R : (ECDLP.L51.Wc p a b).toAffine.Point)
    (R_nonzero : R ≠ 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    (s : List Bool)
    (member : s ∈ ECDLP.strings (n + 1)
      (p, a, b, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, [])) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    ∃ labels : Fin (n + 1) → Fin (2 * B),
      decodeMachineLabels B (Nat.size B) (n + 1) s =
          some (List.ofFn labels) ∧
        ∑ j, pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B
          (labels j) = R := by
  dsimp only
  have coord_cast : ECDLP.L30.coord _ R =
      (((ECDLP.L30.coord _ R).1.val : ZMod p),
        ((ECDLP.L30.coord _ R).2.val : ZMod p)) := by
    simp
  obtain ⟨t, membership, hprefix, encoded⟩ :=
    (ECDLP.L51.mem_strings n a b
      (ECDLP.L30.coord _ R).1.val (ECDLP.L30.coord _ R).2.val []
      nonsingular R_nonzero coord_cast s).1 member
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let labels :=
    canonicalDecTupleLabels (ECDLP.L51.Wc p a b) B n R t membership
  refine ⟨labels, ?_, ?_⟩
  · have parsed := decodeMachineLabels_decTuple
      (ECDLP.L51.Wc p a b) B n R t membership
    rw [encodeMachineLabels_decTuple_eq_strOf, encoded] at parsed
    exact parsed
  · exact canonicalDecTupleLabels_sum
      (ECDLP.L51.Wc p a b) rfl rfl B n R t membership

/-- In particular, the exact bitstring returned by the upstream `lexLeast`
machine parses to a sound collector row. -/
theorem decodeMachineLabels_of_lexLeast {p : ℕ} [Fact p.Prime]
    (n a b : ℕ) (R : (ECDLP.L51.Wc p a b).toAffine.Point)
    (R_nonzero : R ≠ 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    (s : List Bool)
    (answer : ECDLP.lexLeast (n + 1)
      (p, a, b, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, []) = some s) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    ∃ labels : Fin (n + 1) → Fin (2 * B),
      decodeMachineLabels B (Nat.size B) (n + 1) s =
          some (List.ofFn labels) ∧
        ∑ j, pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B
          (labels j) = R := by
  apply decodeMachineLabels_of_mem_strings n a b R R_nonzero nonsingular s
  exact lexLeast_some_mem_strings (n + 1)
    (p, a, b, (ECDLP.L30.coord _ R).1.val,
      (ECDLP.L30.coord _ R).2.val, []) s answer

end TensorBoundaryBounds
