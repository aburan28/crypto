import ECDLPPointwiseDriver
import ECDLP.L77_Top

/-! Pointwise arbitrary-state driver endpoint inherited from L77.driver_out_from. Input-memory and zero-register contracts remain explicit. -/

namespace ECDLP.L61
open ECDLP Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem driver_out_pointwise_from (m : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc m x) (okInst m x) T)
    (st : St) (h0 : st.sc 0 = (encB x).length) (hA : st.ar 0 = startingMemory (encB x))
    (e2 : st.sc 2 = 0) (e5 : st.sc 5 = 0) (e7 : st.sc 7 = 0) (e8 : st.sc 8 = 0) :
    outOf ((Cmd.run (drvZ m c) st).1.ar 2) = encOut (lexLeast m x) ∧
      (Cmd.run (drvZ m c) st).2 ≤ drvBound m (encB x).length T := by
  have hs : ECDLP.L77.ZSpecAt (fun y => y = x) m c (fun _ => T) := by
    refine ⟨hkeep, ?_⟩
    intro y s τ hy hlen harr hτ hbits hok
    subst y
    exact ho.val s τ hlen harr hτ hbits hok
  exact ECDLP.L77.driver_out_from m c (fun _ => T) (fun y => y = x) hs x rfl
    st h0 hA e2 e5 e7 e8
end ECDLP.L61
