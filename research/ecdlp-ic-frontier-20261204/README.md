# Prime-field ECDLP index-calculus frontier (2026-12-04)

Notes and scripts from the cube-root / low-memory index-calculus investigation.
Negative and conditional results; no solver or speedup is claimed.

- `AUDIT_BARRIER.md` — audit of the cold relation-collision conservation theorem:
  rigorous only for translate-union joins, a sqrt(2) discrepancy between §1 and
  §3.1, and a design-circular alpha = 0.5 fit (`target_U = sqrt(R_goal*n*0.50)`).
- `MNT_NEXT.md` — MNT k=3 cubic-torus IC: construction reproduced bit-identically;
  the L_p[1/3] reading is not measured (4.04x observed vs 77.8x predicted).
- `MITM_BENCH.md` — 6-sum decomposition finder: exponent 0.487 at p = 2^20..2^32
  with B = 3p^{1/6}, i.e. birthday, a p^{1/3} gap to the n^{1/6} oracle budget.
- `DISPERSION_SWEEP.md` — additive energy of 13 queryable factor bases at
  31/36/42 bits: all at the random baseline (E/E0 = 1.000-1.002); only the
  known-log anchor grid is structured (1330x) and it is membership-hard.
- `GOAL_LOWMEM_CUBEROOT.md` — goal statement, known bounds, and state.
- `scripts/` — the code behind the notes (Sage, C, Python).

Analytic summary: every table-based or LP-grid index calculus floors at
Theta(n^{1/2}); the 2/5 and 1/3 exponents require an m-sum decomposition oracle
at cost n^{1/m}, which is not known outside the galactic tensor-contraction
engine.
