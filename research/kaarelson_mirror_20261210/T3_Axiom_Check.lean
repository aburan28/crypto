import ECDLP.L104_Final

/-!
# Iteration 65: axiom check of the unconditional audit statement

`ECDLP.L104R.subexponentialRate_all : ∀ m, ECDLP.SubexponentialRateStmt m` is
the paper's audit statement (the challenge theorem `ECDLP.subexponentialRate`),
proved WITHOUT hypotheses in `L104_Final.lean` (the original `Solution.lean`
proof was a `sorry`, per `L35_Challenge.lean:8`). This file checks that the
proof carries no `sorryAx` / user axioms, and prints the statement.

`SubexponentialRateStmt (m)` (L35_Challenge.lean:72): for every fixed `m`, one
`TM2ComputableInTime enc encOut (lexLeast m)` machine with finite alphabets
whose time is `≤ C_k * 2^(L/k)` for every `k ≥ 1` — i.e. time `p^{o(1)}`.
-/

open ECDLP

#print axioms ECDLP.L104R.subexponentialRate_all
#print axioms ECDLP.L104R.subexp_ge2
#print axioms ECDLP.L104.subexponentialRate_engF
#print axioms ECDLP.L104.engFullHF_val
#print axioms ECDLP.L104.engFullHF_cost
#print axioms ECDLP.L104.oracleF_spec
#print axioms ECDLP.L104.mergeF_data
-- the statement itself, for the record
#check @ECDLP.L104R.subexponentialRate_all
