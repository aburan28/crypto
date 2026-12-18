# Concrete D-star certificate

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L5 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

What are the concrete hidden constants and precision/memory requirements of
the elliptic-net algorithms?

## Why it changes a decision

Every practical cost statement depends on the currently unquantified `D*`.
A certificate either makes implementation justified or stops it before more
speculative work and crossovers.

## Prerequisites

- Exact formulas and upper bounds for `D_w`, marks, radii, branch factors,
  common denominators, node counts, and precision.
- Independent recomputation from source formulas; no fitted constants.

## Discriminating work

Build a small-parameter census and certify the bounds. Stop if no single
precision/memory schedule works or if a proved lower bound already exceeds
the available research budget. Never substitute `kappa = 0` for missing data.

## Cost derivation and boundary

Planning only: 2 CPUs, 8 GiB RAM, 4 GiB disk, 16 core-hours/12 wall-hours.
This is exact accounting, not an experiment or attack measurement. Unknown
values remain unknown.

## What "done" means

A source-linked `D*` certificate with an independent recompute and an explicit
continue/stop decision. No protocol has been frozen and no run has been scheduled.
