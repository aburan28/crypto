# LEAD-MORE-local-search-semaev

## Lead record

- **Family**: incomplete SAT solving / local search.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: GSAT/WalkSAT relation finding on digit-presented Semaev systems.
- **Repository distinction**: complete SAT/CDCL encodings are present; this
  lead prices randomized local search, failed tries and exact fallback as a
  separate relation finder.

## Mechanism and hypothesis

GSAT and WalkSAT can find satisfying assignments of some structured formulas
without systematic search.  A digit-presented decomposition instance might
have a favorable local-search landscape even when CDCL is expensive.

Local search cannot establish absence.  Present queries need exact witness checks;
absent queries require CDCL or another complete method.  All unsuccessful
flips and tries are charged.

## Frozen experiment

1. Freeze equivalent CNF encodings for present and absent decomposition systems,
   with planted satisfying assignments known only to the fixture generator.
2. Run GSAT and mixed-random-walk WalkSAT under frozen flip, try, noise and
   restart schedules.  Use the same variable map and preprocessing as CDCL.
3. Verify every proposed assignment against the CNF and original curve system.
   Send unresolved present queries and every absent query to the same exact
   CDCL fallback.
4. Compare against CDCL alone and random assignment sampling.  Count flips,
   tries, restarts, clause evaluations, fallback conflicts/propagations and all
   verification work.
5. Positive control: a planted formula with a known local-search-friendly
   basin.  Negative control: an unsatisfiable formula that must be handled by
   the complete fallback.

## Decision conditions

- **Positive**: fully charged candidate/baseline cost is at most 0.90 on three
  consecutive sizes and fresh holdouts, including every failed try and exact
  fallback, with all answers checked.
- **Negative for this protocol**: local-search success probability is too low
  for a gain, or performance is indistinguishable from random sampling and A/A.
- **Obstructed**: local minima, restarts or complete fallback make total cost
  exceed CDCL despite occasional fast hits.
- **Inconclusive**: the planted local-search control fails or the CNF encoding
  is not equivalent to the polynomial system.

## What this cannot establish

An incomplete solver's timeout is not evidence of unsatisfiability.  A few
fast planted hits do not establish a useful relation yield or scaling trend.
