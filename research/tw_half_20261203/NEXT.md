# NEXT — tw >= b/2 campaign

1. [DONE] Rank/lopsided arithmetic: `2t + iS >= b`, `3t >= b`, and
   `iS = 0 => 2t >= b`; Lean audit clean. Files: `Lopsided.lean`,
   `LOPSIDED.md`.
2. [DONE] Range bound: the output side sees only `iB + t` bits, so
   `iB + t >= R = log2|Image|`. It closes the `iB < R/2` half of the
   lopsided escape. Files: `RANGE.md` (corrected draft).
3. [TOP] The `iB >= R/2` half. The function-graph rank bound `t >= iB`
   fails when the output and B-inputs share a side. Two routes:
   (a) prove the summary lemma: an `iA`-bit sub-circuit's summary needs
   `>= b/2 - iA` bits to let the rest compute the group law, unless the
   B-side arithmetic sub-circuit already has width `>= b/2`;
   (b) bypass it: prove a direct lower bound for the width of the group-law
   multiplication in the B-side sub-circuit (the b/4 floor is the known
   bound; b/2 would finish).
4. Measure the summary sizes in the existing encodings at b=8/12: for each
   min-fill separator, record (iA, iB, iS, t) and check whether any separator
   has `iB >= R/2` and `t < b/2`. If one does, inspect whether the B-side
   sub-circuit's width is still `>= b/2` (the escape hatch).
5. If the summary lemma is false, build the counterexample network and measure
   its treewidth; a `t < b/2` construction refutes the theorem.
