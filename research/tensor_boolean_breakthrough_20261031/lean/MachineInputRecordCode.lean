import MachineHistoryRecordLoader

open scoped BigOperators

namespace Factoring.Aux.Copied.PLib
theorem outOf_eq_of_header_bits (mu : Memory) (code : List Bool)
    (hlen : mu 0 = code.length)
    (hbits : ∀ j (hj : j < code.length), decide (mu (j+1) ≠ 0) = code[j]) :
    outOf mu = code := by
  apply List.ext_getElem
  · simp [outOf, hlen]
  · intro j hj hc
    simp only [outOf, List.getElem_ofFn]
    exact hbits j hc
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem nextRecord_code (source input k : ℕ) (hne : source ≠ input)
    (st : St) (code : List Bool)
    (hlen : st.ar source (st.sc (k+2)) = code.length)
    (hbits : ∀ j (hj : j < code.length),
      decide (st.ar source (st.sc (k+2)+(j+1)) ≠ 0) = code[j]) :
    outOf ((Cmd.run (nextRecord source input k) st).1.ar input) = code := by
  have hf := nextRecord_output source input k hne st
  apply outOf_eq_of_header_bits
  · exact hf.1.trans hlen
  · intro j hj
    rw [hf.2.1 (j+1) (by rw [hlen]; omega)]
    exact hbits j hj
end Factoring.Aux.Copied.PLib

