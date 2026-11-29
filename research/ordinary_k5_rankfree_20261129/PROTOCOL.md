# Frozen five-term ordinary-prime control

Frozen before implementation or scientific execution on 2026-11-29. This is a functional control of the relation-to-log reduction in Kaarelson v2, Theorem 4, on a public ordinary prime-field fixture. It makes no speedup or `PCC-*` claim.

## Instance and relation law

- Use the unchanged public `research/primefield_ic_e2e_20261129/toy.json`: `p=101`, `A=6`, `B=9`, group order `q=83`, `G=(0,3)`, `Q=(42,35)`. Verify primality, nonsingularity, group order, `G`/`Q` membership, ordinarity (`p+1-q` not divisible by `p`), and nonexceptional `j` (`j != 0,1728` modulo `p`) before collection. Never read a target scalar from input.
- Fix `m=5`. Let `X=ceil(p^(1/5))`, computed by exact integer powers. The factor base consists of **every** affine `E(F_p)` point with canonical integer `0 <= x < X`, including both signs where distinct, ordered by `(x, sign-bit)` with sign-bit `[(p-1)/2 < y]`. This matches the paper's x bound and sign label; no large-prime columns are used.
- The exhaustive stand-in oracle enumerates all ordered five-tuples of factor-base points once. Keep a tuple only if every partial sum before the next addition is nonzero, its x-coordinate differs from the next point's x-coordinate, and the full sum is nonzero. Map each result point to the lexicographically least surviving `(x,sign)` tuple. Charge all `B^5` tuple attempts, group operations, table bytes, and build time to the cold run.

## Target-tagged solve

- Use SplitMix64 seed `0x7033315f6d340101`; for each query, take `alpha=next()%83`, `beta=next()%83`, and `R=alpha*G+beta*Q`. Query the table, recording every successful row as a five-entry nonnegative multiplicity vector over the signed factor base. Cap at 10,000 queries or 30 seconds cold wall.
- Reduce rows modulo 83 with an incremental pivot basis. On a dependent row, its propagated tags satisfy `A*G+B*Q=O`. If `B != 0`, output `d=-A/B mod 83` only after checking `d*G=Q`. Keep collecting after a dependency with `B=0`. No factor-base logarithms, full-column-rank assumption, or separate target descent are allowed.
- Retain one JSONL transcript record per successful relation, plus result JSON containing the instance checks, tuple/generic/table counts, query/row/dependency counts, arithmetic work counters, cold wall/CPU time, peak RSS, source/fixture/transcript hashes, and recovered scalar or null. Report table bytes as UTF-8 length of a canonical sorted JSON list of `[result_x,result_y,labels]` entries, with compact separators. Preserve null and failed runs.

## Independent replay and interpretation

- A separate verifier must implement its own finite-field point arithmetic, enumerate the factor base and generic tuples, check the table's lexicographic rule, replay every public query/row/tag and the modular dependency, and verify the final scalar. Its source hash and verdict are retained.
- This control uses an exhaustive `B^5` all-target table, not the formal `p^{o(1)}` counting engine. Report its full cold cost and the exponent of its table construction. A toy solve cannot establish a below-rho cost, an asymptotic claim, or security impact. If the factor base does not cover enough points, report the capped null result with the same accounting.
