<!-- Renamed from CLAUDE.md on import into isogeny-labs/crypto (2026-12-13): historical lane rules, not instructions here; AGENTS.md governs. -->

# sat-pdp: working rules

## Measure every change against the index-calculus baseline

Every experiment that adds or changes a decomposer, an encoding, a solver setting or
attack parameters must report its speedup over the index-calculus baseline: index
calculus as usually stated (interval factor base, exhaustive decomposition, a fresh
aG + bQ per target, |F| + 9 relations; `ic-baseline` in `pdpsat/rhogap.py`). Solver
metrics (conflicts, decisions) may be reported as well, never instead of the speedup.

- Register the decomposer in `DECOMPOSERS` in `pdpsat/rhogap.py`, add its cells to
  `GRID` or `TUNED`, run them, then `python3 -m pdpsat.icgap grid` and
  `python3 -m pdpsat.icgap report > results/ICGAP.md`.
- Report two speedups: at the same (ell, m) as the baseline, and tuned against tuned
  (each side at its own parameters, chosen on separate tuning curves).
- Report both units: curve additions (counted on both sides) and wall time. For SAT/CNF
  decomposers the additions undercount the attack, so the time speedup is the honest one.
- Report several field sizes, so the trend is visible.
- A timeout bounds the speedup; say so.
- Every write-up (README sections, `results/*.md`, PR descriptions, chat summaries)
  states the speedup over the baseline next to any claim.

## Pollard rho: deferred

Comparison with Pollard rho is deferred for now at the owner's request. The harness
stays (`pdpsat/rhogap.py`, `results/rho_baseline.json`, `results/RHOGAP.md`) for when
it is wanted again; do not lead write-ups with it.
