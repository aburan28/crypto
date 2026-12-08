# Fixed-filter saturation control

Date: 2026-12-04 UTC. This is a posthoc supply audit of
the committed complete m8 toy census, not a relation extractor or a
matched-rho benchmark. No `PCC-*` claim is made.

## Prior evidence and question

The [m8 census](../m61_dickson_m8_census_20261204/REPORT.md) enumerates all
1,385 signed distinct-column eight-term rows summing to the residual on
E40/F8191. The [coordinate-filter experiment](../m61_dickson_m8_coordinate_filter_20261204/REPORT.md)
used 18 fixed partitions and found 25 unique rows at K=512. Its M61
277,897-partition projection multiplied the per-partition mean while noting
deduplication; this audit checks the stronger finite-supply ceiling.
The filter is a coordinate predicate, not the additive bucket required by
[Wagner 2002](https://www.di.ens.fr/~fouque/ens-rennes/gbp.pdf).

## Frozen input and producer

- Curve `y²=x³−3x+40` over F8191, group order 8024, 18 committed D32 base
  columns, residual R=(2228,404), prime subgroup modulus 59.
- Compressed census path:
  `../m61_dickson_m8_census_20261204/evidence/p8191_b32_20261204T0422Z_packed/packed/census.json.gz`,
  SHA-256 `30a16f03dc25ea1a4e28b9c28eea9a65263a85b81f41f047886f56aa246693a1`.
  Decompressed JSON SHA-256
  `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1`.
- The native Rust producer is `producer/`. Inputs are the decompressed pinned
  census and exactly K=64,128,256,512,1024,2048. It checks every census row's
  signed group sum, label order, and sign. It counts the exact rational
  filter size |T_K|, including both y lifts and order-two points.
- For each row, enumerate exactly all C(8,4)=70 directed first-four subsets.
  A subset hits when its signed group sum is finite and D_K(x)=0. Count
  subset incidences and distinct eligible rows, rank over F59, column
  coverage, distinct pinned section-u values, and hit-count histogram.
  The 70-subset union is a deterministic **upper bound** for all future
  partitions at that fixed base, residual, and T_K.
- Separately replay the prior 18 deterministic partitions: for seed s=0..17
  and position j=0..17, column `(5j+s) mod 18` gets chunk `j mod 8`;
  chunks 0..3 form the left four. Count row occurrences, distinct rows,
  rank, coverage, section-u, empty partitions. Require 335 unfiltered
  occurrences, and require every partition-selected row to be in the
  70-subset eligible union. The output includes complete canonical sorted
  `col:+1,col:-1,...` row-ID arrays for both unions at each K.
- A distinct native verifier under `verifier/` independently recomputes
  every aggregate and exact row-ID set from the pinned census. A copied
  immutable verifier qualifier runs `--self-check` before science. After
  the original verification, a one-sign mutation in a **copy** of an
  emitted row-ID array must be rejected. Preserve both original and copy.

## Freeze, cap, and refusal

Commit and push protocol/producer/verifier before the scientific call.
Record a build manifest, then create a fresh run directory and a
nonreplaceable pre-call manifest pinning branch HEAD, source files, both
binaries, copied qualifier mode/hash, compressed/decompressed input,
commands, 10 s wall and 512 MiB address-space caps. Run producer self-check
and qualifier self-check before the one scientific producer call. Run one
original-receipt verifier and one mutation-copy refusal afterwards. Record
post-call source/input/binary and raw-output hashes separately. A missing
checkpoint credential/gate, cap, parser error, or verifier disagreement is
reported as a failed/censored attempt, with no silent retry or replacement
of frozen manifests. The independent verifier must not use producer output
to select candidate rows.

## M61 finite-supply model and cost

For L=2031, N=#E(Fp)=2305843009662956113, the uniform-base model gives
`λ8=2^8 C(L,8)/N=786274.8614` global distinct signed m8 rows before
coordinate filtering. Each row has at most 70 directed first-four subsets.
For fixed T_K, the deterministic 70-subset union bound applies to any
partition schedule. **Only** under a uniform/rational-lift model with
`|T_K|≈K`, its expected eligible distinct-row supply is at most
`70 λ8 K/N`. At K=2^43 this is about 209.96, below L=2031. The next
admissible dyadic K exceeding the necessary model threshold is 2^47, since
4K divides p+1=2^61. The model does not prove an M61 deterministic count,
rank, independence, or a solver. At K=2^47, first-list retention rises
roughly 16-fold, to about 4.06 million per balanced partition; full
relation discovery and target descent still pay every explicit middle join
unless a separate implicit extractor is built. Charge partition setup,
failed predicates, witness reconstruction, rank/solve, target queries and
memory separately; no scalar-log indexing is allowed.
