# Auxiliary RR5 recovery boundary

This executable consumes supplied signed relations. It reconstructs the actual
auxiliary factor base, validates a full prime-order target group, feeds every
row to the existing rank/recovery adapter, and checks any recovered scalar
with the separate `auxiliary-two-isogeny` group-law implementation. It does not
collect relations, search for a scalar, or call F4.

The dependency snapshot is `bcd25017ba85f8926d9b9e2b6ce585bd9bcf2c91`.
Build this crate as an overlay on that snapshot, just like the collector CLI;
`build.rs` rejects a different dependency HEAD or changed tracked inputs.
The [bundle builder](../../../taskq/deploy/eks-karpenter/auxiliary-rr5/build-bundle)
records the integration commit separately from the historical CLI commit
`6d93975e09bf7cfffdd404df6735bf8f88171ab4` and the dependency commit.

The request schema is `auxiliary-rr5-recovery-request/v1`. Unknown fields,
including scalar hints, are rejected. The curve has `p,a,b,n,g`, the auxiliary
input has `generator,anchor,depth`, and `target` is an explicit coordinate pair
or `null`. Each supplied row has `terms` (signed base index/multiplicity pairs)
and canonical coefficients `a,b` for `sum(c_i P_i) = [a]G + [b]Q`.
Indices refer to the exact ordered `base_points` emitted by this program.

Limits: 65,536 input bytes, 1,024 rows, at most four signed terms per row,
and one through sixteen actual base points. The inherited adapter additionally
limits the sum of absolute multiplicities to four. Fields are restricted to
7, 31, 127 and 8191. Target metadata must pass the existing prime-field,
nonsingularity, prime-order, nonzero-generator, `[n]G=O` and Hasse-uniqueness
checks. Validating a point on this full prime-order group establishes its
subgroup membership; it does not establish a particular decomposition chart.

`--check` requires an empty `rows` array. It validates the target and builds the
base, without recovery. `--replay` processes all supplied rows, retains each
rejection and the accepted prefix, and reports rank, duplicate/dependent row
counters and any scalar. A failed independent replay remains in the output.
The original request is echoed for interpretation; retain its original bytes,
stderr and exit status as well.

Exit 0 means a successful input check, or a replay with no rejected rows and a
successful independent scalar check. Exit 3 means incomplete recovery, a
rejected row, or failed scalar replay; its JSON is still useful evidence.
Exit 2 is a usage/input/setup error; exit 1 is an output failure. Identity
targets are explicit software controls and recover zero without collection.

`fixture-f127.json` is a public toy input-check fixture. From a qualified bundle:

```sh
./auxiliary-rr5-recovery --check < fixture-f127.json
./auxiliary-rr5-recovery --replay < fixture-f127.json
```

The second invocation has no supplied relations and should exit 3 with no
scalar. The test suite also uses known small multiples solely to construct
supplied-row software controls. Those rows are not outputs of a collector and
provide no measurement of relation yield or index-calculus performance.

Counts remain diagnostics. Output marks `costs_complete:false` and names
unpriced setup, parsing/IO, inherited operations and independent replay.
Collection has not occurred. In particular, these counts cannot supply the
goal's cold end-to-end comparison. The next integration must charge all setup,
failed collection attempts, replay, rank/linear algebra and scalar recovery,
and compare complete methods on identical targets against the applicable baselines.

The construction and total-cost requirements follow Petit–Kosters–Messeng,
[PKC 2016, sections 3.2/3.4](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf),
the existing `../auxiliary-rr5` adapter, and the pinned native
`relation_adapter.rs`. Low-degree auxiliary-isogeny chains are prior work.

The December 11 [software receipt](VALIDATION.json) binds the exact integration,
CLI and dependency commits: eight collector CLI tests and six recovery tests
passed in the bundle build. Executable controls produced the documented input,
incomplete, rejection and successful known-answer statuses. Replacement and
wrong-snapshot controls were refused. Raw logs, requests, outputs and source
inventories are preserved in `evidence/software-qualification.tar.xz`, with
member hashes in `SHA256SUMS`. No supported-target F4 call occurred.

`evidence/pr7744-coverage.json` and `pr7744-manifest.json` are unchanged historical
closeout records. Their original local-publication wording describes when they
were created. This PR carries the append-only ledger entries; the newer
exclusion check links the repository copy of the incomplete-coverage evidence.
