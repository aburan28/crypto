# Cycle 2 · decision tests

Parent is the [short seed lemma](../G6-seeds.md). The prior notebook is at local commit 57e19cb. Use independent, uniformly labelled seed points. The threshold is cold expected work per verified hit below √r, with b the input bit scale and r comparable to p. First try to obtain a sublinear exponent from the precise contraction theorem. Failure of a sufficient hypothesis only rules out the particular cost certificate.

1. G7. Construct a bit expansion and a verifier in which a predicate recomputes a slice of an entire selected point. Check them against direct signed enumeration on complete tiny panels with zero steps and infinity. Include negative tests for malformed witnesses. Predict that projection can lower edge growth to about b^(20/19) while missing the sufficient threshold b√log b. Vary integer arity, address width and slice width.
2. G8. Challenge full-address lookup by allowing arbitrary local acceptance tests on the address and output bits. Predict that for independent uniform affine seeds the point graph has too many locally consistent nonmembers at large address widths. Count the exact closure under local tests on small groups, allow seed-dependent choice of supports, then try auxiliary wires. A local exact description beating the degree obstruction would falsify it.
3. G9. Let the selector refine one hidden entry at a time. Check bounds against optimal adaptive policies on tiny cases. Test whether cheap exact refinements supplied by an oracle erase the earlier obstruction. Charge the work of locating candidates separately.
4. G10. Remove the explicit shift table of G5. Test a compressed decoder for an interval of shifts. Price precomputation, all queries including misses, and any common work. Look for a lower bound via the number of shifts certified per table record and probe.
5. G11. Follow at least two levels of actual child results. Scale positives, relax the failed hypothesis of a negative, and distinguish a structural barrier from a failure of proof. Keep both the observed decision and subsequent child in the ledger.
6. G12. Derive the strongest claims a second way. Include held-out inputs, mutation tests, operation and memory costs, and rank the next mathematical questions. Keep the prior p=3329 panel out of model selection.

## G10 and G11 refinement, before the shift experiments

The field difference and the group difference are both restricted. Test a simultaneous majorant for these two restrictions. For field width w≤p/4 and any nonempty offset set T and helper set U, write l=|T+U| and u=|U|. Predict Σ_{v∈T} α_v ≤ 4wl/p + 8d²(p/r)√(l/u) + d²/r. Test all small T with U=T and two structured, aperiodic and hidden-index controls. First remove the interval assumption on T, then remove it on the coordinate differences. Stress the formula on a held-out curve using direct affine counts. A bound violation, including a factor-of-r error, invalidates the work conclusion.

## Follow-up tests after G10

G11a. Allow each candidate query to stop on its first matching shift. Test the identity for the expected number of probes using a full tally on independent point pairs. Try to falsify the lower bound with a table shared across all restarts.

G11b. Permit noninterval coordinate cells by using a small sumset of field differences. Then permit multiple coordinate functions. Check x and y jointly, as well as a control where the second feature equals the first. The latter violates linear independence and must not be silently accepted under a mixed character bound.

G12. Recount the graph incidences on a different toy curve. Compare the posterior policy to an explicit decision tree. Check the shift inequality through a separate incidence argument and direct held-out affine differences. Reassess the full cost per usable relation.
