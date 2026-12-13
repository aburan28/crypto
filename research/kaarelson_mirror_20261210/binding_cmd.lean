import ECDLP.L61_Main

/-!
# Iteration 55: the Lean binding for the native Cmd interpreter (H1 foundation)

The same seven synthetic Cmds as `engine_cmd.rs`, run by Lean's `Cmd.run`
(`#eval`) on the same states. The native interpreter must agree on the final
registers + source cost (binding_cmd.txt records both sides).

- c1 = seq (setK 0 5) (incr 0)                       -> sc0 = 6,  cost 3
- c2 = ifZero 1 (setK 0 10) (setK 0 20)  [zero st]   -> sc0 = 10, cost 2
- c3 = loop 3 20 (incr 21)               [sc3 = 3]   -> sc20 = 2, sc21 = 3, cost 7
- c4 = decr 5                             [zero st]  -> sc5 = 0,  cost 1
- c5 = seq (seq (setK 7 7) (wr 2 0 0 7)) (rd 4 2 0 0)
                                                      -> ar2[0] = 7, sc4 = 7, cost 5
- c6 = seq (setK 20 0) (seq (rd 21 0 20 0)
       (ifZero 21 (setK 3 100) (setK 3 200))) [ar0[0] = 1]
                                                      -> sc21 = 1, sc3 = 200, cost 6
- c7 = seq (setK 22 2) (ifLt 0 22 (setK 3 7) (setK 3 8))
                                                      -> sc3 = 7,  cost 4

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
Build: lake env lean binding_cmd.lean (from the upstream lean project).
-/

open Factoring.Aux.Copied.PLib

def stZero : St := ⟨fun _ => 0, fun _ _ => 0⟩

-- Sparse state for c6: ar 0 0 = 1.
def stSparse : St := ⟨fun _ => 0, fun a i => if a = 0 ∧ i = 0 then 1 else 0⟩

-- State for c3: sc 3 = 3 (the loop bound b).
def stLoop : St := ⟨fun x => if x = 3 then 3 else 0, fun _ _ => 0⟩

def c1 : Cmd := .seq (.setK 0 5) (.incr 0)
def c2 : Cmd := .ifZero 1 (.setK 0 10) (.setK 0 20)
def c3 : Cmd := .loop 3 20 (.incr 21)
def c4 : Cmd := .decr 5
def c5 : Cmd := .seq (.seq (.setK 7 7) (.wr 2 0 0 7)) (.rd 4 2 0 0)
def c6 : Cmd :=
  .seq (.setK 20 0)
    (.seq (.rd 21 0 20 0) (.ifZero 21 (.setK 3 100) (.setK 3 200)))
def c7 : Cmd := .seq (.setK 22 2) (.ifLt 0 22 (.setK 3 7) (.setK 3 8))

-- c1: expect cost 3, sc0 = 6.
#eval (Cmd.run c1 stZero).2
#eval (Cmd.run c1 stZero).1.sc 0
-- c2: expect cost 2, sc0 = 10.
#eval (Cmd.run c2 stZero).2
#eval (Cmd.run c2 stZero).1.sc 0
-- c3: expect cost 7, sc20 = 2, sc21 = 3.
#eval (Cmd.run c3 stLoop).2
#eval (Cmd.run c3 stLoop).1.sc 20
#eval (Cmd.run c3 stLoop).1.sc 21
-- c4: expect cost 1, sc5 = 0.
#eval (Cmd.run c4 stZero).2
#eval (Cmd.run c4 stZero).1.sc 5
-- c5: expect cost 5, ar2[0] = 7, sc4 = 7.
#eval (Cmd.run c5 stZero).2
#eval (Cmd.run c5 stZero).1.ar 2 0
#eval (Cmd.run c5 stZero).1.sc 4
-- c6: expect cost 6, sc21 = 1, sc3 = 200.
#eval (Cmd.run c6 stSparse).2
#eval (Cmd.run c6 stSparse).1.sc 21
#eval (Cmd.run c6 stSparse).1.sc 3
-- c7: expect cost 4, sc3 = 7.
#eval (Cmd.run c7 stZero).2
#eval (Cmd.run c7 stZero).1.sc 3
