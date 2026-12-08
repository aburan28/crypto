# NEXT — tw >= b/2 campaign

1. [DONE] Rank/lopsided arithmetic; range bound; summary injection; separator
   audit at b=8/12. The lopsided escape is input-unbalanced bags / sparse
   fixed-target relations, not iS>0.
2. [CORRECTED] Terminal-separator bound (`FIXED_BIPARTITION.md`): the
   translation matrix has rank |FB| = 2^{b/2}, and any vertex separator of the
   fixed terminal sets A = P1, B = (P2,P3) has size >= b/2. This is NOT a
   treewidth bound: a path with A/B interleaved has tw 1 and terminal
   separator 3; m disjoint XOR triangles have tw 2 and matrix rank 2^m. The
   compute-model `tw >= b/2` claim is withdrawn; the EC-specific conjecture is
   open. Lean `rank_bag_lower` is the conditional arithmetic only.
3. Scope: the compute/function model. The fixed-target predicate has rank 1
   and remains outside the theorem (prior uniform circuit lower bound).
4. Remaining refinement: prove the row independence for a general
   small-x point factor base (a translate-intersection parity statement), and
   pin the additive constant from the factor-base density.
