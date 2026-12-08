# Prime-field m3 projected-AllSAT B8

The [source-linked result](../../research/m61_m3_projected_allsat_20261208/RESULTS.md)
and [local PDF copy](RESULTS.pdf) report the frozen p131071/B8 screen of an
exact signed-three-point Boolean circuit with semantic-only projected AllSAT
blocking. CaDiCaL exhausted the absent target, and CryptoMiniSat exhausted the
planted target after one relation. The complementary two cells timed out at
the unchanged 120-second hard cap, so the registered gate stopped before the
rank stream, B16 and held-out B32. `[pcc:unverified]`

The outcome flow is retained as [editable SVG](m3-b8-outcome-flow.svg) and a
[150-dpi PNG](m3-b8-outcome-flow.png). The separate
[run-report PDF](RUN_REPORT.pdf) records the frozen boundary, execution order,
formula shape, exact truth/native controls, custody, accounting caveat and
operational incidents.

The [primary censored benchmark record](../records/20261208T0551Z-m61-m3-projected-allsat-b8.json)
binds all 58 current evidence files and 18 exact-count metrics. Its sole
successful `commands` entry is a post-run JSON custody check, not the
scientific launcher. The scientific executable hashes, limits, exact child
arguments, call order and raw outcomes remain in the pre/post-call manifests
and command records.

The [earlier closed record](../records/20261208T0547Z-m61-m3-projected-allsat-b8.json)
preserves the same successful custody indexing with an `unstated` host
isolation field. Closed records are immutable, so the primary record was
created from a later clean commit with the explicit shared-host isolation
boundary instead of rewriting that metadata.

The native 2+1 reference returned the same planted/absent sets as the isolated
grader. Its exact normalized two-target cost is one 112-addition/112-entry
shared table plus 32 query additions and 32 probes. Its recorded wall readings
rebuilt setup per target and are not a shared-table timing comparison. No
solver/native wall ratio is claimed.

All raw entries remain committed in Git with `uploaded: false` at the user's
direction; no S3 call was attempted. The host was a shared five-vCPU Intel
Xeon Platinum 8573C Cloud machine, while every scientific child used one
solver thread and a 2 GiB cap. Wall readings are diagnostic. This is a scoped
representation result, not an asymptotic solver bound, complete-index-calculus
result or ECDLP speed claim. `[pcc:unverified]`
