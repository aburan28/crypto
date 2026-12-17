# When could a dependence first appear?

15 December 2026 · [#8392](https://github.com/isogeny-labs/crypto/pull/8392) · Proposed analysis before calculation · [pcc:unverified]

On the fixed P-61 alphabet, [#8391](../p61_dickson_yield_20261215/REPORT.md) bounded rank **after** collecting 487 hits. Here give the observer all compatible rows at each hit. Allow retrospective changes and any subset, with at most one row used per draw. Test how soon **any** dependence could be possible. Also price empty queries under the complete-scan rules of [#8378](../p61_dickson_cover_20261215/REPORT.md). No new sampling, external inputs, point searches, benchmark or S3 dependency. [pcc:unverified]

## Approach and checks

- Use all signed integer vectors on 486 coordinates of odd norm at most seven except pure sevens. The coordinate field for rank is the supplied order field. Count candidate ordered tuples in the full formal catalog before charging the probability of drawing their specified endpoints. A coordinate used by a single row forbids a full-support relation. Compare with the earlier covered-tuple analysis in [#8374](../p61_early_dependency_20261215/REPORT.md).
- For each tuple size count the possible incidence patterns by degrees on both sides. Check column sign restrictions over the prime field, in particular cycles of columns touching exactly two rows. Account for repeated columns, unequal magnitudes and unused axes. Test whether the signed estimate can rule out a dependence by 150 hits with error below 1% conditional on the central support lower limit. Report a failure as well. No inferred probabilities of ranks on the observed panel.
- Keep the statistical limits separate. Obtain an independent lower bound in units of **draws** using the nonidentity domain directly. Price misses, including the possibility of early termination. Distinguish this from the scheduling of the successful query or the cost of computing any probe.
- Use integer and rational calculations with outward rounding. Cross-check tiny catalogs and all signs on small explicit patterns, arithmetic recurrences, failure cases and prefix bounds. Include both the assumptions and the missing steps needed to infer a complete timing. All results are proposals for review. [pcc:unverified]
