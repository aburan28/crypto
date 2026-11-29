# Session log: structured n83 degree-five fibers

## Goal

Reopen the degree-five n=83 norm-label route that merged PR #4759 screened only
under an independent-uniform label model. Implement and measure the actual
two-parameter map before accepting a rejection. [pcc:unverified]

## Work completed

- Restored a sparse, blob-filtered checkout because the managed environment
  started without the repository. An interrupted full clone was moved intact
  to `/workspace/scratch/crypto-incomplete-20261129T1701Z`.
- Confirmed PR #4759 is merged and created follow-up branch
  `codex/n83-degree5-structured-fibers-20261129` from current `origin/main`.
- Added the lane to `docs/ACTIVE.md`, committed it alone, pushed it, and opened
  draft PR #5623.
- Read the transfer and report-evidence workflows. They require a typed map,
  subgroup and exceptional-case certificates, separate model/measurement
  evidence, complete costs and an explicit open boundary.
- Checked the owner-private cryptography research ledger; no exact structured
  n83 degree-five fiber record was present.
- Re-read the degree-four exact gate, the higher-degree random-label screen,
  the projector/norm implementation and primary literature listed in the
  frozen protocol.
- Froze `research/n83_degree5_structured_fibers_20261129/PROTOCOL.md` and
  `REQUIREMENTS.md` before implementation or measurement.
- Extended the certified cover transfer to factor effective supports through
  degree five, retain repeated factors, norm each irreducible component by its
  complete Frobenius orbit, reconstruct the support and sum the target images.
- Added `n83_degree5_structured_fiber_audit`, which constructs the actual
  two-parameter chart, verifies reconstruction and both norm-sum identities,
  records exact factorization types and complete 2+3 fibers, and compares a
  matched seeded random-label control.
- The dedicated release target passes `cargo check`. The full library test
  target is unavailable in this sparse checkout because unrelated unit tests
  use many omitted `include_str!`/`include_bytes!` fixtures; the new path is
  exercised end to end by the audit binary instead.
- Development slice: scalar 1, all 261,632 `(k0,k1)` pairs, 43,948 type-2+3
  candidates, all 127 labels reached, fiber sizes 285--416, 219--284 occupied
  `k1` slices per label, no affine-line fiber, maximum deterministic first hit
  5,435 candidates, and zero reconstruction/norm/projected-sum failures.
  This is producer-local development evidence, not the registered primary
  result. [pcc:unverified]

## Decisions

- The old `(B/r)^a` model is a null comparison, not a conservative lower bound:
  the 2+3 tuple has a fixed sum and arises from a two-dimensional parameter
  chart.
- The primary arm is not downscaled: all 126 nonidentity transported classes
  and all `512*511` degree-five parameters are required.
- A failed or missing inverse-fiber analysis leaves the route open. Only a
  complete charged route can support rejection or advancement.
- The merged PR remains historical; the correction is isolated in draft PR
  #5623.
- The one-class fiber distribution is broadly similar to its matched random
  control, but this does not cost an algebraic inverse-fiber solver and cannot
  support rejection.

## Open threads

- Generalize closed-point norm certificates from residue degree at most three
  to degree five and add independent toy controls.
- Implement the exact degree-five census and compact 2+3 fiber evidence.
- Run development checks, then submit the unchanged exhaustive primary arm on
  the registered experiment route.
- Derive and test the explicit targeted 2+3 inverse system if the census shows
  broad label reachability.
