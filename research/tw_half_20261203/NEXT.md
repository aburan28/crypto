# NEXT — tw >= b/2 campaign

1. [DONE] Rank/lopsided arithmetic; Lean audit clean (`Lopsided.lean`).
2. [DONE] Range bound: `iB + t >= R`; closes the `iB < R/2` half
   (`RANGE.md`, corrected).
3. [DONE] Summary injection lemma: `t >= iA`; the strong summary bound is
   false without an arithmetic-width clause (`SUMMARY.md`).
4. [DONE] Separator audit at b=8 (`SEPARATOR_AUDIT.md`): every balanced
   min-fill bag has `iS = 0`; the small bags put all interface bits on one
   side. xonly has `t = 5 < B/2 = 12` but is the sparse fixed-target case;
   semaev t=5 > 4 and s3-universal t=5 > 4.5. Max bags 74/79/81, so the
   actual tw is far above B/2; the arithmetic sub-circuit dominates.
5. [TOP] Arithmetic width: prove the B-side group-law multiplication has
   width `>= B/2`, or find an encoding/decomposition with max bag `< B/2`
   (which would refute). Concrete: run the audit at b=12 across all
   relations and multipliers; use the lower bounds to bracket the exact tw.
   If every max bag is `>= B/2`, that is not a proof (upper bounds), so the
   proof must be the arithmetic-width lower bound; if a max bag is `< B/2`,
   inspect it as a counterexample.
6. Fallback: extend the b/4 product floor to the partial-input group-law
   subcircuit (the route listed in `SUMMARY.md`).
