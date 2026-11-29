# Frozen ordinary B677 five-term MITM control

Frozen 2026-11-29 before implementation or producer execution. This is a charged functional and cost control for an ordinary, nonexceptional **prime-field** curve. It is not a claim of a speedup or an implementation of Kaarelson's `p^{o(1)}` decomposition engine.

## Public instance and admission

Input is the committed coordinate-only `../primefield_ic_e2e_20261129/b677.json` (`p=2147483647`, `A=847514846`, `B=2087444724`, `q=2147446831`, with public `G,Q`, no scalar field). Check primality of `p,q`, nonsingularity, `j` not 0 or 1728, `qG=qQ=O`, the Hasse interval and `q>4 sqrt(p)` to certify `#E(F_p)=q`, nonzero trace, and embedding degree greater than 128. The producer must not use a supplied or precomputed target logarithm. The verifier may use public point multiplication and exact replay, not a target scalar oracle.

The exact factor base comprises both signed points with `0 <= x < ceil(p^(1/5))`, ordered by `(x, sign)`, where sign is 0 for `y <= (p-1)/2` and 1 otherwise. The factor-base row has **one column per x**: sign 0 adds `+1`, sign 1 adds `-1` modulo `q`. This quotients known negation identities from the start. Record the base size, x-column count, and whether `G` is in the base.

## Deterministic charged relation oracle

Build a table by enumerating every ordered triple of signed base indices lexicographically. Before each addition after the first, require the preceding partial sum to be nonidentity and its x-coordinate to differ from the incoming point's x-coordinate; exclude identity final sums. Store **all** generic triples under their group sum, preserving lex order. Hash a canonical JSON line `[i,j,k,[x,y]]` for every stored triple in enumeration order, and record the total line bytes, attempted triples, stored triples, distinct sums, cold build wall/CPU, group additions, peak RSS.

Precompute all ordered pair sums `(i,j)` in lex order. For each public query, generate `alpha,beta` from successive SplitMix64 words starting at `0x7033315f6d340101` and set `R=alpha G+beta Q`. Count every query. Skip identity and repeated nonidentity `R` before relation lookup. For each pair, count a probe and look up `R-(P_i+P_j)` in the triple table. Check every candidate triple with the generic five-term partial-sum rule. Admit the lexicographically least valid five-tuple, if any. Record candidate checks and pair probes, including failed queries. Verify its sum equals `R`, then append its signed x-column row and public tags to the transcript.

Maintain modular row elimination over `F_q`, preserving a dependency certificate. On the first dependency with nonzero target coefficient, derive `d=-A/B mod q`; accept only if `dG=Q` and the certificate involves at least two distinct result points. Otherwise continue. Stop at 5,000 queries, 120 seconds cold wall, or 512 MiB peak RSS, retaining a null result and the stop reason if no recovery. Report full cold wall/CPU, peak RSS, group additions, scalar calls, table/pair build, all query/row/rank/dependency counts and the certificate. No retry or seed change is permitted after seeing the result.

## Independent replay and interpretation

Implement the verifier separately from the producer. It must recompute the public curve checks, signed base, triple-table hash and pair order, the complete SplitMix64 query stream and distinct filter, the lexicographically least generic witness for each admitted query, every row, modular rank, certificate and `dG=Q`. Preserve any first failure and subsequent fix without changing the producer output. Retain source/protocol/fixture/transcript/result/verdict hashes and raw output. Compare charged operations with the public same-curve rho diagnostic only as a cost context, not a matched timing or exponent claim. The exhaustive tuple count is `B^3` setup plus `B^2` pair probes per query; it does not instantiate the formal fast oracle.
