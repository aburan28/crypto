import MachineLabelParserCost

/-! Read actual array metadata before parsing a single block. Whole-witness framing is implemented separately by guardedLabelArray. -/

namespace Factoring.Aux.Ex
/-- Read the stored array length before checking and decoding one point block. -/
def arrayLabelParser (k len limit v offset a x y : ℕ) : Ex :=
  .lett len (.rd a (.lit 0)) (checkedSizedValue k len limit v (forwardBits k offset a x y))

theorem cost_arrayLabelParser (k len limit v offset a x y : ℕ)
    (hkl : k ≠ len) (hlim : limit ≠ v) (hxy : x ≠ y)
    (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (arrayLabelParser k len limit v offset a x y) ≤
      83 + σ k*(10*2^(σ k)+2*σ k+53) := by
  have hc := cost_checkedSizedValue k len limit v (forwardBits k offset a x y)
    hlim (Function.update σ len (A a 0)) A
  have hf := cost_forwardBits k offset a x y hxy hox hoy
    (Function.update σ len (A a 0)) A
  simp only [Function.update_apply, hkl, ite_false] at hf
  change 3 + cost (Function.update σ len (A a 0)) A
    (checkedSizedValue k len limit v (forwardBits k offset a x y)) + 12 ≤ _
  omega
end Factoring.Aux.Ex

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem eval_arrayLabelParser_decoder (B width k len limit v offset a x y : ℕ)
    (hkl : k ≠ len) (hbl : limit ≠ len) (hol : offset ≠ len)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) (bits : List Bool)
    (hk : σ k = width+1) (hl : A a 0 = bits.length) (hb : σ limit = 2*B)
    (hm : ∀ j (hj : j < bits.length), decide (A a (σ offset+j) ≠ 0) = bits[j]) :
    eval σ A (arrayLabelParser k len limit v offset a x y) =
      ((decodeCanonicalLabel B width bits).map (fun z => z.val+1)).getD 0 := by
  change eval (Function.update σ len (A a 0)) A
    (checkedSizedValue k len limit v (forwardBits k offset a x y)) = _
  apply eval_checkedForwardBits_decoder B width k len limit v offset a x y
    hlim hxy hox hoy _ A bits
  · simpa [Function.update, hkl] using hk
  · simpa using hl
  · simpa [Function.update, hbl] using hb
  · simpa [Function.update, hol] using hm

theorem compiled_arrayLabelParser_decoder (B width k len limit v offset a x y d tmp : ℕ)
    (hkl : k ≠ len) (hbl : limit ≠ len) (hol : offset ≠ len)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hk : k < tmp) (hl : len < tmp) (hb : limit < tmp) (hv : v < tmp)
    (ho : offset < tmp) (hx : x < tmp) (hy : y < tmp) (hd : d < tmp)
    (st : St) (bits : List Bool)
    (hw : st.sc k = width+1) (hn : st.ar a 0 = bits.length) (hB : st.sc limit = 2*B)
    (hm : ∀ j (hj : j < bits.length), decide (st.ar a (st.sc offset+j) ≠ 0) = bits[j]) :
    Wr (comp (arrayLabelParser k len limit v offset a x y) d tmp) st d tmp
      (((decodeCanonicalLabel B width bits).map (fun z => z.val+1)).getD 0)
      (83+(width+1)*(10*2^(width+1)+2*(width+1)+53)) := by
  have hVB : VB tmp (arrayLabelParser k len limit v offset a x y) := by
    simp [arrayLabelParser, checkedSizedValue, ifEq, forwardBits, bitRd, VB,
      hk, hl, hb, hv, ho, hx, hy]
  have h := comp_spec (arrayLabelParser k len limit v offset a x y) d tmp st hVB hd
  rw [eval_arrayLabelParser_decoder B width k len limit v offset a x y
    hkl hbl hol hlim hxy hox hoy st.sc st.ar bits hw hn hB hm] at h
  have hc := cost_arrayLabelParser k len limit v offset a x y hkl hlim hxy hox hoy st.sc st.ar
  rw [hw] at hc
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans hc⟩
end TensorBoundaryBounds
