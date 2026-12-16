import Frames
import ECDLPv2.L132_Final

namespace CounterFloor
open ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L80
open Turing Computability Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Specialize the gate from ECDLP.L132.countingRate_ge2 at r = 6. -/
noncomputable def gate : Cmd := gateCmd 1400 1 (hookCmd 7) 10 775

theorem gateSpec :
    ∃ Tg : ℕ → ℕ, GateSpec Gx gate 10 Tg ∧
      (∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, Tg L ≤ C * 2 ^ (L/k)) := by
  obtain ⟨Tg, spec, bound⟩ := gate_hook' 1400 1 le_rfl le_rfl (by decide) Gx2
    (hookCmd 7) 10 775 le_rfl (Th 7) (hook_spec 7 (by decide))
  exact ⟨Tg, spec, bound (Th_subexp 7)⟩

/-- The parser only needs the input registers and the three zero scalars
preserved by the gate. This is the valid branch of ECDLP.L115.cntTop_out. -/
private theorem parsed (x : ECDLP.Inst) (s : St)
    (h0 : s.sc 0 = (encB x).length) (ha : s.ar 0 = startingMemory (encB x))
    (h2 : s.sc 2 = 0) (h7 : s.sc 7 = 0) (h8 : s.sc 8 = 0) :
    Conf x (pre x) (CostBridge.next (.loop 0 1 parseBody) s) := by
  obtain ⟨p, a, b, u, v, π⟩ := x
  let tail := [p,a,b,u,v].flatMap fun n => block (encodeNat n)
  obtain ⟨len, bits, keep0, keepA, _⟩ := parse_run π tail s ha h0 h2 h7 h8
  exact ⟨keep0.trans h0, keepA.trans ha, len, bits⟩

private theorem passOfSpec (G : Cmd) (Tg : ℕ → ℕ) (spec : GateSpec Gx G 10 Tg)
    (x : ECDLP.Inst) (hx : Gx x) :
    let s := CostBridge.next G (St.init (encB x))
    s.sc 10 ≠ 0 ∧ Conf x (pre x) (CostBridge.next (.loop 0 1 parseBody) s) := by
  obtain ⟨h0, ha, h2, _, h7, h8, flag, _⟩ := spec.spec x
  exact ⟨fun zero => flag.mp zero hx, parsed x (CostBridge.next G (St.init (encB x)))
    h0 ha h2 h7 h8⟩

/-- Every valid input passes the first flag and reaches the configuration
for its own prefix. No positive-count or prefix-length assumption is used. -/
theorem gatePass (x : ECDLP.Inst) (hx : Gx x) :
    let s := CostBridge.next gate (St.init (encB x))
    s.sc 10 ≠ 0 ∧ Conf x (pre x) (CostBridge.next (.loop 0 1 parseBody) s) :=
  passOfSpec gate gateSpec.choose gateSpec.choose_spec.1 x hx

end CounterFloor
#print axioms CounterFloor.gateSpec
#print axioms CounterFloor.gatePass
