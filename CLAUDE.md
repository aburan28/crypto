# sat-pdp: working rules

## Always measure the gap to Pollard rho

Every experiment that adds or changes a decomposer, an encoding, a solver setting or
attack parameters must report the gap between the full attack and Pollard rho on the
same curve. Solver-internal metrics (conflicts, decisions, conflicts per candidate) may
be reported as well, but never instead of the gap.

- Register the decomposer in `DECOMPOSERS` in `pdpsat/rhogap.py` and add its cells to
  `GRID`. Run `python3 -m pdpsat.rhogap grid`, then
  `python3 -m pdpsat.rhogap report > results/RHOGAP.md`.
- Report both units: curve additions (counted on both sides) and wall time. For SAT/CNF
  decomposers the additions undercount the attack, so the time gap is the honest one.
- Report the gap at several field sizes, so the trend is visible: a gap that grows with
  the field means the method never beats rho.
- A timeout is a lower bound on the time gap; say so.
- Every write-up (README sections, `results/*.md`, PR descriptions, chat summaries)
  states the gap next to any speed-up it claims.
