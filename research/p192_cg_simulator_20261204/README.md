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

Reproduction: `sage toy_simulator.sage` (4 s, writes
SIMULATOR_TOY_RESULTS.json).  Hashes in RESULTS_HASHES.txt.
