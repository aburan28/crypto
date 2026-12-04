# NEXT — tw >= b/2 campaign

1. [DONE] Rank/lopsided arithmetic; range bound; summary injection; separator
   audit at b=8/12. The lopsided escape is input-unbalanced bags / sparse
   fixed-target relations, not iS>0.
2. [DONE] Fixed-bipartition proof (`FIXED_BIPARTITION.md`): fix A = P1,
   B = (P2,P3). Every tree decomposition has a bag separating A and B; the
   solution matrix has rank |FB| = 2^{b/2}; rank <= 2^{bag} gives
   tw >= b/2. The small input-unbalanced bags do not separate A and B, so
   the escape is impossible. Rank verified at b=8/10/12 (point 18/18, 64/64;
   x-only 9/9, 18/18, 32/32). Lean `rank_bag_lower`, audit clean.
3. Scope: the compute/function model. The fixed-target predicate has rank 1
   and remains outside the theorem (prior uniform circuit lower bound).
4. Remaining refinement: prove the row independence for a general
   small-x point factor base (a translate-intersection parity statement), and
   pin the additive constant from the factor-base density.
