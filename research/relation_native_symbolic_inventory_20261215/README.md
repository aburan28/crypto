# Native symbolic-work inventory

This is the first discriminator for lead L1 in
[`relation_structural_leads_20261215`](../relation_structural_leads_20261215/README.md).
It observes the original first-divisor selection and successful checked exponent
shifts in Root's exhaustive and pair-graph native certification. It never returns
a cached reduction answer, bypasses coefficient updates, or extends deadlines.
Observation can itself consume deadline and memory budget.

The optional `relation-native-symbolic-inventory` feature is off by default.
Each collecting closure owns a thread-local census; each native certification
owns a separate immutable-basis scope. Exact monomial keys and selected divisor
indices are retained, with occurrence counts. Requested shifted support and
successfully completed shifts are separate quantities. Budget, overflow,
scope-order, and inconsistent-divisor failures censor the census without
accepting a proof or changing an algebraic answer. No collection survives a
panic or shares keys with a later call.

The helper crate's standalone tests establish only its own bookkeeping and
refusal behavior. Root compilation, actual Root observations, full native/caller
qualification, and any performance comparison are separate, pending stages.
Repeated symbolic work would justify testing a cache; counts alone do not show
that lookup and storage cost less than recomputation.

`PLAN.json` retains the fixed six systems, source identities and resource caps.
`UNIT_PLAN.json` describes the first executable check. `METADATA_ARCHIVE.json`
records verified reversible archival of six obsolete temporary Git indexes;
no prior scientific artifact or active index was removed. No comparative clock
or speedup is recorded here. The original 15× objective remains open.
