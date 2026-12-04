import SimulatorBound
import SimulatorGame
import SimulatorLemmaD
import SimulatorLemmaB
import SimulatorLemmaC
import SimulatorRun
import SimulatorModel
import SimulatorHbad

/-!
# Self-check for the simulator-bound formalization

Prints the axioms used by the main theorems (expected: only standard
constructive plumbing — `propext`, `Classical.choice`, `Quot.sound`, or
fewer) and runs runtime sanity checks on small instances.
-/

#print axioms SimulatorBound.simulator_bound
#print axioms SimulatorBound.probability_corollary
#print axioms SimulatorBound.countP_bad_grid_le
#print axioms SimulatorBound.countP_out_grid_le

-- Sanity check: a 3-coin, 5-scalar grid; succ = "scalar equals out coin"
-- with bad = none (K = 0): the bound is tight (3 successes, (0+1)*3 = 3).
#eval (SimulatorBound.grid [0, 1, 2] [0, 1, 2, 3, 4]).countP
  (fun p => p.1 % 5 == p.2)

#eval (SimulatorBound.grid [0, 1, 2] [0, 1, 2, 3, 4]).countP
  (fun p => p.1 % 5 == p.2) ≤ (0 + 1) * 3

-- A larger grid runtime check: 40 coins, 97 scalars, succ random-ish.
#eval (SimulatorBound.grid (List.range 40) (List.range 97)).countP
  (fun p => (p.1 * 31 + 7) % 97 == p.2)
#eval (SimulatorBound.grid (List.range 40) (List.range 97)).countP
  (fun p => (p.1 * 31 + 7) % 97 == p.2) ≤ (1 + 1) * 40

/-!
# Self-check for the game encoding (Lemma A)

`SimulatorGame.Spec.lemmaA` proves the label invariant for any spec
satisfying the homomorphism laws. Expected axioms: standard constructive
plumbing only.
-/
#print axioms SimulatorGame.Spec.lemmaA

/-!
# Self-check for Lemma D

`SimulatorLemmaD.lemmaD` grounds the `hbad` hypothesis: the OR of `k`
invertible linear conditions over a duplicate-free residue list holds
for at most `k` scalars. Expected axioms: standard plumbing only.
-/
#print axioms SimulatorLemmaD.lemmaD
#print axioms SimulatorLemmaD.LinCond.fiber_unique
#print axioms SimulatorLemmaD.countP_any_le_of_fiber

/-!
# Self-check for Lemma B

`SimulatorLemmaB.GroupSpec.lemmaB_value_eq` and `lemmaB_zero` prove the
token structure: same-curve point equality iff formal labels agree mod N,
and identity iff the label vanishes. Expected axioms: standard only.
-/
#print axioms SimulatorLemmaB.GroupSpec.lemmaB_value_eq
#print axioms SimulatorLemmaB.GroupSpec.lemmaB_zero
#print axioms SimulatorLemmaB.GroupSpec.scale_gen_injective

/-!
# Self-check for Lemma C (coupling core)

`SimulatorLemmaC.coupling`: on a coincidence-free label list, the true
process's token transcript equals the master process's. Expected
axioms: standard only.
-/
#print axioms SimulatorLemmaC.coupling
#print axioms SimulatorLemmaC.eqv_pairwise
#print axioms SimulatorLemmaC.assignAux_congr

/-!
# Self-check for the adaptive run (Lemma C, adaptive form)

`SimulatorRun.run_coupling_model`: an adversary querying inside a
coincidence-free list produces the same transcript against the true
and master processes. Expected axioms: standard only.
-/
#print axioms SimulatorRun.run_coupling_model
#print axioms SimulatorRun.runAux_congr
#print axioms SimulatorRun.run_congr

/-!
# Self-check for the model instantiation

`SimulatorModel.simulator_bound_model`: the assembled grid bound, with
`hbad` (the coincidence count) the single remaining hypothesis.
`SimulatorModel.hsucc_model` grounds the counting theorem's hsucc
hypothesis. Expected axioms: standard only.
-/
#print axioms SimulatorModel.simulator_bound_model
#print axioms SimulatorModel.hsucc_model
#print axioms SimulatorModel.coincFreeB_iff
#print axioms SimulatorModel.badB_true_iff

/-!
# Self-check for hbad and the assembled lemma

`SimulatorHbad.hbad_model` grounds the last hypothesis;
`SimulatorHbad.simulator_bound_full` and `probability_full` are the
assembled simulation lemma — grid and division forms. Expected axioms:
standard only.
-/
#print axioms SimulatorHbad.hbad_model
#print axioms SimulatorHbad.simulator_bound_full
#print axioms SimulatorHbad.probability_full
#print axioms SimulatorHbad.desc_fiber
#print axioms SimulatorHbad.badB_desc
