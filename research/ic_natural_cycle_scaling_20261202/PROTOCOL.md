# Preregistered natural two-large-prime stopping-law scaling study

Study ID: `ic-natural-cycle-scaling-20261202`  
Protocol version: `v1`  
Status: frozen before implementation and before any study-panel execution  
Claim status: `[pcc:unverified]`

## Question and scope

This study measures when graph closure, signed/gain-balanced closure, exact
large-prime dependence, useful target projection, projected rank, and exact
target-coordinate uniqueness first occur in source-ordered relations from the
retained M31 generic four-sum collector. It does not assume that a natural
relation stream is an Erdős--Rényi graph and does not claim an ECDLP advantage.
The collection cost, all terminal failures, and right-censoring remain part of
the record.

The prior retained observation at `K = 168` found the first ordinary cycle,
balanced circuit, LP dependency, nonzero target projection, and projected-rank
increase together at exact-two-LP edge 97. That observation selected neither
the panel below nor an endpoint and is excluded from the inferential panel. It
is used only to set a terminal budget and as a separately labeled compatibility
replay.

## Frozen instance and nested pools

- Curve field: `p = 2147483647`.
- Prime subgroup order: `r = 2147446831`.
- Generator: `G = (625037715, 2100627251)`.
- Public target: `Q = (976979610, 1228979761)`.
- Retained support: the public `Hybrid677` fixture in source order.
- Original large-prime set: the 168 support points for which the fixture's
  frozen Dickson predicate is false.
- Nested LP sizes: `K in {42, 84, 126, 168}`. For size `K`, the LP pool is the
  first `K` members of the original LP set in increasing support index. The
  other support points are small columns. This rule is fixed independently of
  relation outcomes.

All four `K` panels replay the same relation stream for a replicate. Changing
`K` changes classification, not collection. A four-term relation is admitted
to a `K` panel exactly when it contains at most two selected LP columns.

## Frozen panel and terminal budget

The inferential panel is the 32 residual-stream seeds in `seed-manifest.json`.
Its frozen SHA-256 is
`93710df3c8561487463fce5adf28af88f0c852f99ce5a8329ce1990ba733320a`.
For every seed the collector executes exactly 128 queries. It must not stop on
ordinary closure, balanced closure, rank change, target projection, target
uniqueness, or scalar recovery. All valid queries and all relations are kept in
source order. Seed `0x7033315f6d340101` is a compatibility replay only and is
not one of the 32 inferential replicates.

The collector PRNG is the source-defined unsigned `u64` SplitMix64 transition:
wrapping addition by `0x9e3779b97f4a7c15`, the two documented xor/multiply
mixes, and a final xor shift. Each query consumes two words, reduced modulo
`r`, for `a` and `b`, then collects four-sum representations of `aG + bQ`.
Scheduling, worker identity, and `K` do not enter this stream.

## Source-order and complete custody boundary

Within each query, signed two-point table entries and left probes follow the
existing native loop order. Complement matches follow insertion order. Each
match is classified as one of:

1. `no_complement_match` for a left probe with no indexed complement;
2. `overlapping_support` for a match that reuses a support index;
3. `duplicate_relation` when its canonical four-term relation was already
   observed in the query; or
4. `accepted_relation` for its first canonical occurrence.

The native output must retain exact counts for all four classes and a SHA-256
commitment to every ordered probe/match decision, including the indices, signs,
query label, classification, and canonical relation when present. The frozen
source, seed, fixture, terminal boundary, raw accepted relations, and digest
make the complete decision stream independently replayable without committing
hundreds of millions of redundant JSON records. A verifier must recompute the
decision stream and digest. A count or digest mismatch is a failed trial, not
an exclusion. This is complete replayable custody, not a claim that every
rejected record is materialized individually.

Relations within a query are sorted by their canonical signed term vector, as
in the retained producer. Query order then relation order defines source order.
The raw record retains the query's `a`, `b`, public point, accepted relation
rows, class counts, probe ledger, and terminal state.

## Endpoints

For every `K`, report both the exact-two-LP substream and the complete admitted
arity-at-most-two stream. All ranks are over `F_r`.

The exact-two-LP endpoints are the first source positions of:

1. ordinary multigraph cycle closure;
2. balanced signed/gain cycle closure;
3. exact dependence in the LP incidence block;
4. an LP dependency whose projected target coefficient is nonzero; and
5. an LP dependency that increases rank in the projected small-plus-target
   block.

The complete admitted-stream endpoint additionally includes first exact target
coordinate uniqueness: adding the target column increases coefficient rank by
one and the augmented system is consistent at that prefix. Zero- and one-LP
relations are not called graph cycles.

Every endpoint records query label, global accepted-relation position,
admitted-panel position, exact-two-LP edge position where applicable, observed
LP vertex count, LP rank, projected ranks, and a source-row witness. If an event
does not occur by query 128 it is right-censored at the actual terminal counts.

## Frozen analysis and claim gates

Primary output is the 32 individual stopping/censor records for each `K`, plus
the uncensored fraction, empirical quantiles when identified, and exact
binomial confidence intervals for censoring. Paired `K` panels retain replicate
identity. No trial is dropped for a slow run, empty stream, failure, or
right-censoring.

The Erdős--Rényi `K/2` scale is a descriptive null benchmark for ordinary
cycle onset only. It is not a bound or model assumption for these dependent,
nonuniform, signed relation edges. Balanced closure, target projection, and
target uniqueness are never inferred from ordinary closure.

A log--log scaling exponent for an endpoint may be fit only if at least three
`K` values each have at least 24 of 32 uncensored replicates and every included
replicate has the endpoint observed at those `K` values. The fit uses only the
intersection of complete paired replicates, ordinary least squares on
`log(stopping position)` versus `log(K)` with replicate fixed effects, and a
two-sided 95% percentile interval from 10,000 replicate-cluster bootstrap
draws. Bootstrap randomness is derived from the manifest's analysis stream.
If this gate fails, no exponent is reported. No endpoint or `K` may be removed
after inspection. An exponent, if admitted, is descriptive for this fixed M31
collector and is not an asymptotic theorem.

## Refusals, failures, and validation

A trial is marked failed and retained if it has a missing or repeated query, a
seed mismatch, an early stop, malformed relation, failed group replay, probe
count/digest mismatch, truncated output, wrong source/image identity, duplicate
seed, or nonzero process exit. Failed trials are not rerun under a replacement
seed. Infrastructure retry of the identical job is allowed only when the
original attempt and ambiguity are retained and the harness identifies it as a
retry, not a fresh replicate.

Before study execution:

- commit and push this protocol, manifest, implementation, tests, and replay
  verifier;
- pin the exact 40-character source revision, binary SHA-256, OCI digest, job
  request hash, resource limits, and absolute deadline;
- use IsoLab on EKS Spot for the admitted run and verify the job/pod/S3 receipt;
- retain every stdout, stderr, status, raw output, manifest, and checksum; and
- replay at least one inferential replicate and the historical compatibility
  seed through an independently structured rank/cycle verifier.

Local runs before that point are restricted to unit tests and synthetic or
historical compatibility fixtures. They are not study outcomes.

## Resource envelope

The intended EKS request uses one logical task per seed, one vCPU per task,
2 GiB memory per task, at most eight concurrent tasks, a 30-minute absolute
deadline per task, and no automatic outcome retry. These are ceilings, not
performance claims. If the verified native image or authenticated submission
path is unavailable, execution remains pending rather than moving the study to
an unregistered backend.

## Literature boundary

- Erdős and Rényi, *On the Evolution of Random Graphs* (1960), defines the
  uniform random-graph process used only as the ordinary-cycle null model:
  https://real.mtak.hu/200959/
- Diem, *Index calculus with double large prime variation for curves of small
  genus with cyclic class group* (2006), analyzes a deliberately controlled
  large-prime graph/tree process rather than this natural stopping law:
  https://arxiv.org/abs/math/0606607
- Gaudry, Thomé, Thériault, and Diem, *A double large prime variation for small
  genus hyperelliptic index calculus* (2007), supplies the algorithmic
  large-prime context: https://doi.org/10.1090/S0025-5718-06-01900-4
- Zaslavsky, *Signed graphs* (1982), supplies the signed-incidence/balance
  distinction used by the exact LP dependency endpoint:
  https://doi.org/10.1016/0095-8956(82)90033-6
- Cavallar, *Strategies in Filtering in the Number Field Sieve* (2000), is used
  for filtering and custody context, not to transfer GF(2) cycle conclusions to
  this odd-field signed system: https://ir.cwi.nl/pub/4456

The repository knowledge-base executable and MCP endpoint were unavailable at
intake, so these primary sources and the retained repository studies are the
bounded fallback. No novelty or literature-exhaustiveness claim is made.

