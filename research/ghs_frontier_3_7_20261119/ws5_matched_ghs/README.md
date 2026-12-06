# Workstream 5: matched restricted-family GHS frontier package

Status: **implemented, not measured**. This directory freezes the matched
plane-quartic index-calculus versus composed strong-rho experiment. It contains
no timing data and changes no frontier or leaderboard row.

The scientific contract is [`protocol.json`](protocol.json). The V2 accounting,
source closure, calibration inputs, and admission receipts are frozen in
[`measurement_contract.json`](measurement_contract.json). The prospective
four-job envelopes are [`request_templates.json`](request_templates.json), and
[`operator_preflight.template.json`](operator_preflight.template.json) is an
intentionally non-admitting receipt template. The standalone native Rust
package checks these boundaries and refuses incomplete result manifests; its
second binary is a deterministic analysis skeleton for an independently
normalized complete aggregate. Neither binary submits a job.

The native ECBench qualification route is now implemented offline at
`taskq/deploy/eks-karpenter/specs/ghs-v2-q223-l2.json`. The image build binds
this measurement contract, the Pod exports it, and exact-Pod readback checks
it before accepting a V2 package. This closes a transport/custody code gap; no
image has been published and no qualification or measurement Job has run.

## Exact question and boundary

On the intentionally weak family
`E_0 / F_(q^3)` with `#E_0(F_(q^3)) = 4*ell`, does the lowest complete mean
among the frozen historical IC arms `B0,S,L0,L1,L,D,DL1,DL` remain below the
composed `strong-b8-mul5-walker-table` rho reference at every one of the eleven
frozen sizes and every price `w in {0,0.1,1}`?

This is only a restricted-family question. A passing grid would **not** be a
result about generic prime curves, random binary curves, Koblitz curves,
generic prime-order extension-field curves, standardized curves, deployed
keys, or ECC2K-130. No transport to another curve is inferred without an
explicit subgroup-preserving map and its complete cost.

## Cost chain

This chain records what must be measured; it does not assert that any arrow
lowers complete cost.

```text
C(old-neg) = setup + walk + collision/recovery + verification + native work
           = C_old'                         (restructure into frozen phases; equal)
          -> C_mul5                         (replace F_(q^3) multiplication; R17)
          -> C_setup                        (replace initial-walker setup; R36)
           = C(strong-b8-mul5-walker-table) (definition of composed reference)
```

Each replacement must be priced from the composed run's raw counters at the
same `(q, seed)` calibration. Standalone q=223 counter deltas are controls, not
additive cost reductions. R64 counter removal is measured in the separate composition
workstream and cannot replace the counted reference in this grid.

For the cross-method comparison, both arms use the same target and the same
calibration:

```text
M-eq = fq_mul + r_inv*fq_inv + r_lmul*mod_ell_mul
GAE  = 56 + r_inv
C_w  = M-eq + w*GAE*band_ops
S    = C_w / sqrt(ell)
ratio = C_w(IC) / C_w(composed strong rho)
```

The comparison is cold and one-target. Reusable setup and the online-only
interval are reported separately and never replace the cold result. The V2
record has two non-nested end-to-end ledgers: the enclosing method call plus
the independent parent audit, and fork-to-reap process time plus that audit.
The solve-phase clock is nested in the method call and is never added again.

## Evidence status and blockers

- The source catalog service was unavailable. The fallback source receipt is
  frozen in `protocol.json`: the repository literature review, the original
  GHS protocol/amendment, the R0-R99 report, and the implementation spec.
- No source revision, binary digest, image digest, live budget receipt, pool
  receipt, checkpoint, or result manifest is present here.
- `rho.ghs_plane_strong_v2` emits complete validation/setup/walk/internal-check
  phase counters and clocks. ECBench now records checked disjoint sums that
  include its post-return parent audit. This closes the accounting contract;
  it does not supply isolated timing evidence.
- Every calibration row must carry the three positive kernel medians, their
  derived `r_inv` and `r_lmul`, exactly 600 triples, kernel and receipt hashes,
  and an explicit same-receipt binding to historical IC and rho. Missing or
  inconsistent inputs are refused.
- The old standalone/custom-command bridge remains non-admitting. The smaller
  native route now reuses ECBench replay-all, isolation grading, matched A/A,
  fresh-owner custody, and exact-Pod readback. Its frozen q=223 spec is route
  qualification only; `request_templates.json` remains a non-launching WS5
  planning artifact and does not become authorized through this integration.
- The historical IC archive remains bound to SHA-256
  `aac9a25ce50ac5d23895f0dba8f907fb223aaac32a2a41391bc590e3c6bcca42`
  and 382,105 bytes. A hydrated file is not accepted without that identity.
- Execution remains behind the repository checkpoint, live budget, all-tenant
  pool, Git-custody, digest-pinned image, replay, independent validation, PCC,
  benchmark-record, and publication gates.

## Local checks

These checks inspect contracts and synthetic fixtures only; they are not
benchmarks.

```sh
cargo test --manifest-path \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml

cargo run --quiet --manifest-path \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml \
  --bin ghs-m3-validate -- protocol \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/protocol.json \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/request_templates.json

cargo run --quiet --manifest-path \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml \
  --bin ghs-m3-validate -- contract \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/protocol.json \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/measurement_contract.json \
  .

# Expected refusal: the template has no operator receipts and authorizes no launch.
cargo run --quiet --manifest-path \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/Cargo.toml \
  --bin ghs-m3-validate -- preflight \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/measurement_contract.json \
  research/ghs_frontier_3_7_20261119/ws5_matched_ghs/operator_preflight.template.json

taskq/deploy/eks-karpenter/test-ghs-v2-source-closure.sh
taskq/deploy/eks-karpenter/test-ghs-v2-spec.sh
taskq/deploy/eks-karpenter/remote/test-build-verification.sh
taskq/deploy/eks-karpenter/remote/test-publish-image.sh
taskq/deploy/eks-karpenter/test-censored-gates.sh
```

An actual result is not admissible until `ghs-m3-validate results` accepts its
protocol-, measurement-contract-, operator-preflight-, and artifact-bound
sealed manifest. `ghs-m3-analyze` is deliberately only the post-normalization
cost/selection skeleton: the independent raw-record validator must first
recompute the clustered intervals and bind its receipt; supplied intervals are
then checked for census, ordering, and containment of the recomputed point.

