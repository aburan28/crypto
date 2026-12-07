import FactoringAux.Copied.PlibLogic

open scoped BigOperators

namespace Factoring.Aux.Copied.PLib.Cmd
theorem run_loop_ar_preserved (b i : ℕ) (body : Cmd) (a : ℕ)
    (h : ∀ st, (run body st).1.ar a = st.ar a) (st : St) :
    (run (.loop b i body) st).1.ar a = st.ar a := by
  exact loop_inv (fun _ s => s.ar a = st.ar a) rfl
    (fun _ s _ hs => by rw [h]; simpa using hs)
end Factoring.Aux.Copied.PLib.Cmd

