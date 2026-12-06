# Class-group bridge simulation lemma (2026-12-04)

Advances the recorded next step of LEAD-STR-class-group-ecdlp-bridge: the
simulation lemma for a curve-aware generic group with free class-group
action.  Outcome (all [pcc:unverified], see THEORY.md):

- the NAIVE formulation ("free uncounted class action, Omega(sqrt N)
  GROUP operations") is REFUTED, by the loop-scalar scan: closed class
  walks act as scalar multiplications on labels, so scanning loop
  scalars tests one candidate d per free move with zero group
  operations; the toy finds every random d this way on a real 5-curve
  class over F_61;
- the CORRECTED formulation (class moves counted as oracle calls) HOLDS:
  every handle carries a formal label, every encoding collision yields
  exactly one linear condition on d, and a Shoup-style pair count bounds
  success by O(B^2/N) for total budget B — the toy's mixed walk matches
  the plain birthday at equal total budget (medians 35 vs 38);
- consequently any sub-sqrt(N) bridge must be non-generic, consistent
  with the non-Galois selector lane's closed classification
  (research/p192_ray_nongalois_20261203/).

Follow-up round: the lambda-density law (H = F_r^x on all four tested
classes; single-walk coverage grows polynomially in walk length; full
coverage via products at O(r) move-sequences) and the no-gain sweep (no
move probability beats the plain-walk total; the pure-move endpoint pays
the full birthday with zero group operations).  See THEORY.md section 7.

Full proof of the corrected lemma (master-process coupling, adaptivity
handled, explicit (B^2/2 + B + 4)/(N-1) + 1/(N-1) bound): PROOF.md; the
counting core, Lemma A (the game's label invariant, for any spec
satisfying the homomorphism laws), Lemma B (token structure: point
equality iff formal-label congruence, identity iff vanishing, via
exact-order generator injectivity), Lemma D (the linear-condition
fiber bound: arithmetic core on propext only; the OR-composition
grounding hbad with K := number of conditions), and Lemma C's
combinatorial core (the coupling: on the coincidence-free event, the
true and master token transcripts coincide — generic assignment fold,
shared fresh-token sequence, `propext` only) are ALL FORMALIZED in
core Lean 4 with zero dependencies (lean/, `lake build`); the adaptive
run-induction itself is ALSO machine-checked (`lean/SimulatorRun.lean`:
`run_coupling_model`, `propext` only — an adversary querying inside a
coincidence-free list produces the same transcript against both
processes), `hsucc` is GROUNDED with the full grid bound assembled
(`lean/SimulatorModel.lean`: `hsucc_model` proves the counting
theorem's hsucc hypothesis for the model, and `simulator_bound_model`
instantiates `simulator_bound` — successes over the (coins x scalars)
grid ≤ (K+1)·|coins|), and `hbad` is GROUNDED as well
(`lean/SimulatorHbad.lean`: the descriptor decomposition, the two
val-to-LinCond conversions through the machine-checked `fiber_unique`,
and `hbad_model` — Us.countP badB ≤ |L|² + |L|) — so
**`simulator_bound_full` and `probability_full` are the COMPLETE
simulation lemma, machine-checked end-to-end** (grid form
`(K+1)·|coins|`, division form `(K+1)/|Us|`), under the label-side
hypotheses (labels in range, inverse witnesses carried in `Setup`); the
B^2/N law validated empirically at N = 9007 by birthday_scaling.sage.

Reproduction: `sage toy_simulator.sage` (4 s), `sage lambda_density.sage`
(7 s), `sage birthday_scaling.sage` (5 min, N ~ 10^4 instance), and
`cd lean && lake build` (~2 s cold, zero dependencies, offline).  Hashes
in RESULTS_HASHES.txt.
