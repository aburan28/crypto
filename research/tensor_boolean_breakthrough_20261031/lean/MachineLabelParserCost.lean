import ECDLP.L102_Loops
import MachineLabelBridge
import FactoringAux.Trial.Bits
import FactoringAux.EngineIn
/-!
Checked forward array parsing of one canonical point label.

Generic Factoring.Aux laws are upstream candidates. The compiled endpoint
matches decodeCanonicalLabel, including malformed lengths and rejected values,
under explicit array/list and scalar-metadata representation hypotheses.
Zero encodes rejection and label+1 encodes success. Costs use the existing
Ex/Cmd model; transcript construction, metadata loading, complete collector
execution and bit-stack simulation remain separate obligations.
-/

namespace Factoring.Aux.Trial
theorem valL_eq_ofDigits (bits : List Bool) :
    valL bits = Nat.ofDigits 2 (bits.map Bool.toNat) := by
  induction bits with
  | nil => rfl
  | cons b bs ih => simp only [valL_cons,List.map_cons,Nat.ofDigits_cons,ih]
end Factoring.Aux.Trial
namespace TensorBoundaryBounds
open Factoring.Aux.Trial
theorem decodeBigEndian_eq_valFrom (bits : List Bool) :
    decodeBigEndian bits = valFrom 0 bits := by
  have h := valFrom_reverse bits.reverse 0
  simpa only [List.reverse_reverse,Nat.mul_zero,Nat.zero_add,
    valL_eq_ofDigits,decodeBigEndian] using h.symm
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux.Trial
theorem decodeBigEndian_append_sign (bits : List Bool) (sign : Bool) :
    decodeBigEndian (bits ++ [sign]) = canonicalLabelNat (decodeBigEndian bits) sign := by
  rw [decodeBigEndian_eq_valFrom, valFrom_append_single,
    ← decodeBigEndian_eq_valFrom]
  rfl

theorem decodePointChunk_append_sign (bits : List Bool) (sign : Bool) :
    decodePointChunk bits.length (bits ++ [sign]) = some (decodeBigEndian bits, sign) := by
  simp [decodePointChunk]

theorem decodeCanonicalLabel_append_sign (B : ℕ) (bits : List Bool) (sign : Bool) :
    (decodeCanonicalLabel B bits.length (bits ++ [sign])).map Fin.val =
      if decodeBigEndian (bits ++ [sign]) < 2*B then
        some (decodeBigEndian (bits ++ [sign])) else none := by
  rw [decodeCanonicalLabel, decodePointChunk_append_sign]
  simp only [decodeBigEndian_append_sign]
  have hiff : canonicalLabelNat (decodeBigEndian bits) sign < 2*B ↔ decodeBigEndian bits < B := by
    cases sign <;> simp [canonicalLabelNat]; omega
  by_cases h : decodeBigEndian bits < B
  · simp [h, hiff.mpr h, canonicalLabel]
  · simp [h, mt hiff.mp h]
end TensorBoundaryBounds

namespace TensorBoundaryBounds
theorem decodeCanonicalLabel_whole_value (B width : ℕ) (bits : List Bool) :
    (decodeCanonicalLabel B width bits).map Fin.val =
      if bits.length = width+1 then
        if decodeBigEndian bits < 2*B then some (decodeBigEndian bits) else none
      else none := by
  induction bits using List.reverseRecOn with
  | nil => simp [decodeCanonicalLabel, decodePointChunk]
  | append_singleton bits sign ih =>
    by_cases h : bits.length = width
    · subst width
      simpa using decodeCanonicalLabel_append_sign B bits sign
    · simp [decodeCanonicalLabel, decodePointChunk, h]
end TensorBoundaryBounds


namespace Factoring.Aux
theorem iterF_eq_valFrom_range (f : ℕ → Bool) (v n : ℕ) :
    iterF (fun j s => 2 * s + (f j).toNat) v n =
      Trial.valFrom v ((List.range n).map f) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [iterF, ih, List.range_succ, List.map_append, List.map_cons,
      List.map_nil, Trial.valFrom_append_single]

namespace Ex
def forwardBits (k offset a x y : ℕ) : Ex :=
  .iter x y (.var k) (.lit 0)
    (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x))))

theorem eval_forwardBits (k offset a x y : ℕ)
    (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (forwardBits k offset a x y) =
      Trial.valFrom 0 ((List.range (σ k)).map
        (fun j => decide (A a (σ offset + j) ≠ 0))) := by
  have body (j s : ℕ) :
      eval (Function.update (Function.update σ x j) y s) A
        (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x)))) =
      2 * s + (decide (A a (σ offset + j) ≠ 0)).toNat := by
    simp [eval, eval_bitRd, Function.update, hxy, hox, hoy]
    split <;> simp_all
  change iterF _ 0 (σ k) = _
  simp_rw [body]
  exact iterF_eq_valFrom_range _ _ _
end Ex
end Factoring.Aux

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_forwardBits_spec (k offset a x y d tmp : ℕ)
    (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp)
    (hd : d < tmp) (st : St) :
    Wr (comp (forwardBits k offset a x y) d tmp) st d tmp
      (Trial.valFrom 0 ((List.range (st.sc k)).map
        (fun j => decide (st.ar a (st.sc offset + j) ≠ 0))))
      (cost st.sc st.ar (forwardBits k offset a x y)) := by
  have hv : VB tmp (forwardBits k offset a x y) := by
    simp [forwardBits, bitRd, VB, hk, ho, hx, hy]
  have h := comp_spec (forwardBits k offset a x y) d tmp st hv hd
  rw [eval_forwardBits k offset a x y hxy hox hoy] at h
  exact h
end Factoring.Aux.Ex

namespace Factoring.Aux
theorem iterF_bits_lt_pow (f : ℕ → Bool) (n : ℕ) :
    iterF (fun j s => 2*s+(f j).toNat) 0 n < 2^n := by
  rw [iterF_eq_valFrom_range]
  have h := Trial.valFrom_reverse ((List.range n).map f).reverse 0
  simp only [List.reverse_reverse, Nat.mul_zero, Nat.zero_add] at h
  rw [h]
  simpa using Trial.valL_lt (((List.range n).map f).reverse)
namespace Ex
theorem cost_forwardBits (k offset a x y : ℕ)
    (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (forwardBits k offset a x y) ≤
      16 + σ k * (10 * 2^(σ k) + 2*σ k + 53) := by
  have body (j s : ℕ) :
      eval (Function.update (Function.update σ x j) y s) A
        (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x)))) =
      2*s + (decide (A a (σ offset+j) ≠ 0)).toNat := by
    simp [eval, eval_bitRd, Function.update, hxy, hox, hoy]
    split <;> simp_all
  have cb (j s : ℕ) :
      cost (Function.update (Function.update σ x j) y s) A
        (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x)))) ≤
      10*s+2*j+48 := by
    simp [cost, bitRd, eval, Function.update, hxy, hox, hoy]
    split <;> omega
  change 16 + (∑ j ∈ Finset.range (σ k),
    (cost (Function.update (Function.update σ x j) y
      (iterF (fun j s => eval (Function.update (Function.update σ x j) y s) A
        (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x))))) 0 j)) A
      (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x)))) + 5)) ≤ _
  simp_rw [body]
  have hs := Finset.sum_le_sum
    (f := fun j => cost (Function.update (Function.update σ x j) y
      (iterF (fun j s => 2*s+(decide (A a (σ offset+j) ≠ 0)).toNat) 0 j)) A
      (.add (.mul (.lit 2) (.var y)) (bitRd a (.add (.var offset) (.var x)))) + 5) (s := Finset.range (σ k))
    (g := fun _ => 10 * 2^(σ k) + 2*σ k + 53)
    (fun j hj => by
      have hjn := Finset.mem_range.mp hj
      have hb := iterF_bits_lt_pow (fun j => decide (A a (σ offset+j) ≠ 0)) j
      have hp : 2^j ≤ 2^(σ k) := Nat.pow_le_pow_right (by omega) (by omega)
      have hc := cb j (iterF (fun j s => 2*s+(decide (A a (σ offset+j) ≠ 0)).toNat) 0 j)
      omega)
  simpa using Nat.add_le_add_left hs 16
end Ex
end Factoring.Aux

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_forwardBits_cost (k offset a x y d tmp : ℕ)
    (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp)
    (hd : d < tmp) (st : St) :
    Wr (comp (forwardBits k offset a x y) d tmp) st d tmp
      (Trial.valFrom 0 ((List.range (st.sc k)).map
        (fun j => decide (st.ar a (st.sc offset + j) ≠ 0))))
      (16 + st.sc k * (10 * 2^(st.sc k) + 2*st.sc k + 53)) := by
  have h := compiled_forwardBits_spec k offset a x y d tmp hxy hox hoy hk ho hx hy hd st
  exact ⟨h.1, h.2.1, h.2.2.1,
    h.2.2.2.trans (cost_forwardBits k offset a x y hxy hox hoy st.sc st.ar)⟩
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
/-- Zero denotes rejection; accepted values are returned plus one. -/
def checkedSizedValue (k len limit v : ℕ) (e : Ex) : Ex :=
  ifEq (.var k) (.var len)
    (.lett v e (.ifLt (.var v) (.var limit) (.add (.var v) (.lit 1)) (.lit 0)))
    (.lit 0)

theorem eval_checkedSizedValue (k len limit v : ℕ) (e : Ex)
    (hlim : limit ≠ v) (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (checkedSizedValue k len limit v e) =
      if σ k = σ len then
        if eval σ A e < σ limit then eval σ A e + 1 else 0
      else 0 := by
  rw [checkedSizedValue, eval_ifEq]
  simp [eval, Function.update, hlim]

theorem cost_checkedSizedValue (k len limit v : ℕ) (e : Ex)
    (hlim : limit ≠ v) (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (checkedSizedValue k len limit v e) ≤ cost σ A e + 52 := by
  simp only [checkedSizedValue, ifEq, cost, eval]
  simp only [Function.update_apply, hlim, ite_false, ite_true]
  split_ifs <;> omega

theorem eval_checkedForwardBits (k len limit v offset a x y : ℕ)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (checkedSizedValue k len limit v (forwardBits k offset a x y)) =
      let value := Trial.valFrom 0 ((List.range (σ k)).map
        (fun j => decide (A a (σ offset+j) ≠ 0)))
      if σ k = σ len then if value < σ limit then value+1 else 0 else 0 := by
  rw [eval_checkedSizedValue k len limit v _ hlim,
    eval_forwardBits k offset a x y hxy hox hoy]
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_checkedForwardBits (k len limit v offset a x y d tmp : ℕ)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (hl : len < tmp) (hb : limit < tmp) (hv : v < tmp)
    (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp) (hd : d < tmp) (st : St) :
    Wr (comp (checkedSizedValue k len limit v (forwardBits k offset a x y)) d tmp) st d tmp
      (let value := Trial.valFrom 0 ((List.range (st.sc k)).map
        (fun j => decide (st.ar a (st.sc offset+j) ≠ 0)))
       if st.sc k = st.sc len then if value < st.sc limit then value+1 else 0 else 0)
      (68 + st.sc k * (10*2^(st.sc k)+2*st.sc k+53)) := by
  have hVB : VB tmp (checkedSizedValue k len limit v (forwardBits k offset a x y)) := by
    simp [checkedSizedValue, ifEq, forwardBits, bitRd, VB, hk, hl, hb, hv, ho, hx, hy]
  have h := comp_spec (checkedSizedValue k len limit v (forwardBits k offset a x y)) d tmp st hVB hd
  rw [eval_checkedForwardBits k len limit v offset a x y hlim hxy hox hoy] at h
  have hc := cost_checkedSizedValue k len limit v (forwardBits k offset a x y) hlim st.sc st.ar
  have hf := cost_forwardBits k offset a x y hxy hox hoy st.sc st.ar
  refine ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans ?_⟩
  omega
end Factoring.Aux.Ex
namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex
theorem eval_checkedForwardBits_decoder (B width k len limit v offset a x y : ℕ)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) (bits : List Bool)
    (hk : σ k = width+1) (hl : σ len = bits.length) (hb : σ limit = 2*B)
    (hm : ∀ j (hj : j < bits.length), decide (A a (σ offset+j) ≠ 0) = bits[j]) :
    eval σ A (checkedSizedValue k len limit v (forwardBits k offset a x y)) =
      ((decodeCanonicalLabel B width bits).map (fun z => z.val+1)).getD 0 := by
  have hr : (List.range bits.length).map (fun j => decide (A a (σ offset+j) ≠ 0)) = bits := by
    apply List.ext_getElem
    · simp
    · intro i hi hi'
      simpa using hm i hi'
  have hd := decodeCanonicalLabel_whole_value B width bits
  have htag : ((decodeCanonicalLabel B width bits).map (fun z => z.val+1)).getD 0 =
      (((decodeCanonicalLabel B width bits).map Fin.val).map (fun n => n+1)).getD 0 := by
    simp [Function.comp_def]
  rw [htag, hd, eval_checkedForwardBits k len limit v offset a x y hlim hxy hox hoy]
  simp only [hk, hl, hb]
  by_cases he : bits.length = width+1
  · rw [← he, hr, ← decodeBigEndian_eq_valFrom]
    simp only [ite_true]
    split_ifs <;> rfl
  · have hn : width+1 ≠ bits.length := Ne.symm he
    simp [he, hn]
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem compiled_checkedForwardBits_decoder (B width k len limit v offset a x y d tmp : ℕ)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (hl : len < tmp) (hb : limit < tmp) (hv : v < tmp)
    (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp) (hd : d < tmp)
    (st : St) (bits : List Bool)
    (hw : st.sc k = width+1) (hn : st.sc len = bits.length) (hB : st.sc limit = 2*B)
    (hm : ∀ j (hj : j < bits.length), decide (st.ar a (st.sc offset+j) ≠ 0) = bits[j]) :
    Wr (comp (checkedSizedValue k len limit v (forwardBits k offset a x y)) d tmp) st d tmp
      (((decodeCanonicalLabel B width bits).map (fun z => z.val+1)).getD 0)
      (68 + (width+1) * (10*2^(width+1)+2*(width+1)+53)) := by
  have h := compiled_checkedForwardBits k len limit v offset a x y d tmp
    hlim hxy hox hoy hk hl hb hv ho hx hy hd st
  rw [← eval_checkedForwardBits k len limit v offset a x y hlim hxy hox hoy,
    eval_checkedForwardBits_decoder B width k len limit v offset a x y
      hlim hxy hox hoy st.sc st.ar bits hw hn hB hm, hw] at h
  exact h
end TensorBoundaryBounds

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_forwardBits_coordinate_cost (B k offset a x y d tmp : ℕ)
    (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp)
    (hd : d < tmp) (st : St) (hw : st.sc k = Nat.size B) :
    Wr (comp (forwardBits k offset a x y) d tmp) st d tmp
      (Trial.valFrom 0 ((List.range (st.sc k)).map
        (fun j => decide (st.ar a (st.sc offset + j) ≠ 0))))
      (16 + Nat.size B * (20*B + 2*Nat.size B + 63)) := by
  have h := compiled_forwardBits_cost k offset a x y d tmp hxy hox hoy hk ho hx hy hd st
  have hp := ECDLP.L102.pow_size_le B
  have hc : 16 + st.sc k * (10*2^(st.sc k)+2*st.sc k+53) ≤
      16 + Nat.size B * (20*B+2*Nat.size B+63) := by
    rw [hw]
    apply Nat.add_le_add_left
    apply Nat.mul_le_mul_left
    omega
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans hc⟩
end Factoring.Aux.Ex
