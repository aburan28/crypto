# NEXT — tw >= b/2 campaign

1. [DONE] Rank/lopsided arithmetic; Lean audit clean (`Lopsided.lean`,
   `LOPSIDED.md`).
2. [DONE] Range bound: `iB + t >= R`; closes the `iB < R/2` half
   (`RANGE.md`, corrected).
3. [DONE] Summary injection lemma: the summary must distinguish the `2^{iA}`
   A-side projections, so `t >= iA` (`Lopsided.summary_injective`,
   `SUMMARY.md`). The strong summary bound is false without an
   arithmetic-width clause; the verbatim-summary construction is the
   counterexample.
4. [TOP] The remaining gap is the B-side arithmetic width: prove that the
   group-law multiplication inside the B-side sub-circuit has treewidth
   `>= b/2` (the known floor is b/4; measured constructions ~2b), or build a
   B-side group-law circuit of width `< b/2` to refute. Concrete routes:
   (a) extend the b/4 product floor to the *partial-input* group-law
   subcircuit (B lacks iA bits of P1 but has the summary);
   (b) exploit the summary: B computes `P1 + P2` from `(summary, P1_rest,
   P2)`; if the summary is minimal (`t = iA`), B must invert the group law
   with `iA` bits missing — prove that needs width `>= b/2`.
5. If (4) fails, measure `(iA, iB, iS, t)` on the b=8/12 encodings to see
   whether any separator has `iB >= R/2` and `t < b/2`, and inspect its
   B-side width.
