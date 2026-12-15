# Cross-check of the endpoint-conditioned genus table audit

The second algorithm gives the exact same22conditional label masks as the
first algorithm, not merely the same numerator. It iterates each of126null
labelings and compares published/omitted extrema for all14280undirected
feature/window/aggregation vectors, accepting either direction only when
that direction separates in every stream. It does not sort candidates or
construct a selected-rank mask from a rule. The original algorithm instead
builds684attainable strict-rank masks from28560directed rules and intersects
them with the endpoint-null set.

Both retain22/126=11/63and reproduce684/4480for the different count-only
null. Four tests, build and full audit exit0with warnings denied. Source
and original evidence remain versioned: reduce.rs/evidence001are unchanged;
reduce-v2.rs/evidence002hold this cross-check. This remains one producer
using two algorithms, not a separate reviewer or independent curve proof.
No new rules, observations, source arithmetic, curves or label choices.
