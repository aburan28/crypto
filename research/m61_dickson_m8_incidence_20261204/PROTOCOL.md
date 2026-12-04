# Unrun coordinate-incidence and target-index control

Date: 2026-12-04 UTC. This protocol is prepared source and a falsifiable
toy baseline for the conditional architecture in [REPORT.md](REPORT.md).
No scientific data call has run. The repository's required S3 checkpoint
transport is unavailable in this runtime; no admission bypass is allowed.
The native source **does not implement** the hypothetical `Report_T`
incidence oracle. It explicitly builds an `n_3 n_4` target index and
measures the cold setup/query tradeoff on a toy partition only.

## Frozen intended input and source

- Curve `y²=x³−3x+40` over F8191, group order 8024, target-independent
  filter `T_512`, complete m8 base of 18 D32 rational columns.
- Committed compressed census:
  `../m61_dickson_m8_census_20261204/evidence/p8191_b32_20261204T0422Z_packed/packed/census.json.gz`,
  SHA-256 `30a16f03dc25ea1a4e28b9c28eea9a65263a85b81f41f047886f56aa246693a1`.
  Decompressed input SHA-256
  `8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1`.
- Prepared Rust producer in `producer/` accepts only the decompressed
  census path or `--self-check`. Main source SHA-256
  `1d6545eec8f09a1e13add220be4244b8f678fcac403a5a097d1bdbd552c2265d`;
  Cargo manifest SHA-256
  `0cd567e689836bd5339901eb253800d9b641b9c4f26fbcb5b17aab3f64479635`;
  dependency lock SHA-256
  `ebb39e7c8bc32476b5fba058cd21ffa2362592e12b57ec9cb2a37c75277e2c7e`.
  Offline `cargo check` passed on the byte-identical scratch source;
  this is compilation only. A repository commit must freeze source before
  any future scientific call.
- Exactly one seed: `seed=0`, column `(5j) mod 18` in chunk `j mod 8`.
  Pair lists use chunks `(0,2),(1,3),(4,5),(6,7)` and both signs,
  expected sizes `(24,24,16,16)`. Fixed R coordinates `(2228,404)`;
  held Q coordinates `(2823,3685)`. Neither enters as a scalar log.

## Planned bounded native test and controls

1. Build 80 signed pair entries. Explicitly perform 24²=576 first
   middle joins and D512 tests; retain every finite T hit with labels.
   The prior qualified coordinate-filter receipt predicts **50** seed-0
   first-filter occurrences. A mismatch fails this control.
2. Explicitly perform 16²=256 second middle joins, index each by its
   full elliptic point, and preserve all colliding label sets. For R
   and held Q independently, compute `target−first` and look it up once
   per retained first occurrence. Replay each eight-label witness sum.
3. Independently scan every first×second combination directly for R
   and Q, and require its occurrence count and canonical exact row-ID
   set to equal the indexed result. Require the R set also to equal the
   seed-0 restriction of the committed complete m8 truth census.
4. Enumerate the 8,024 rational curve points by field-coordinate square
   roots, count target coverage/multiplicity from all first×second
   outputs, and choose a coordinate target with no witness if one exists.
   Require the indexed query on that target to return zero. Report every
   count and the first miss; no selection by scalar index is permitted.
5. An **independent Rust verifier**, not yet written for this source,
   must replay pair-list construction, exact row IDs, group sums and
   coverage from the pinned input and reject one copied row-ID mutation.
   The producer's own direct scan is a useful control, not an independent
   verifier. No positive scientific finding is admitted without it.

Before launch, obtain a successful `scripts/checkpoint.sh push` and
`scripts/checkpoint.sh gate`; the predecessor lane's exact refusal was
exit 1 for both, with no AWS profile or upload token (output SHA-256
`2f1014b06fd1d5dbb602d7aef98a2e484b85b75101c52555f59d783097048012`).
Then commit source/protocol, create distinct immutable build, pre-call
and post-call manifests with HEAD/source/input/binary hashes and a copied
mode-0555 independent verifier qualifier hash. Run its self-check and
the producer self-check before **one** producer data call. Apply a
10-second wall cap and 512-MiB address-space cap to each scientific
child; preserve raw stdout/stderr, exit status, timings and hashes.
Run one original verifier call and one mutation-copy refusal. A timeout,
uncertified source, gate failure, or verifier mismatch is censored or
failed, with no silent retry. Open and close a benchmark record with S3
raw-object custody under the repository's normal rule.

## Cost and interpretation threshold

Toy index setup is exactly 256 second joins plus 80 pair-list adds and
576 first joins; query probes equal the retained first occurrences.
Direct controls and full-target coverage add their own enumerations.
At M61 with balanced eight-chunk lengths
`(258064,258064,258064,257048)`, an analogous explicit second index
requires **66,334,835,072** joins and at least
**2,122,714,722,304 bytes** for 32-byte entries before hash overhead.
Modeled retained first occurrences are about 254,048 at K=2⁴³ or
4,064,760 at K=2⁴⁷. Thus fast *queries after this index* do not make
cold setup `Õ(B²)`. The native toy baseline can falsify indexing or
custody mistakes, not establish the missing subquadratic Boolean
incidence extractor, M61 relation rank, or matched-rho cost.
