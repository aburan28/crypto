# Zero-enumeration sphere query

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L3 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can one complete F47 sphere query match the direct oracle without enumerating
sphere terms or finite coefficient boxes?

## Why it changes a decision

This is the decisive bridge between checked components and an accelerated
algorithm. Any mismatch or enumeration fallback stops further practical
constant work.

## Prerequisites

- `XP-20261217-certified-gaussian` for certified Gaussian evaluation.
- `XP-20261217-common-weight-span` for exact weights/denominators and costs.
- Existing direct family oracle and all nine F47 order-49 sums plus witness.

## Discriminating work

Connect nodal Tate series, signed cones, common weights, lifting/interpolation,
Gaussian evaluation, and CRT. Assert that no sphere-term or finite-box
enumeration occurs, and compare every output and intermediate bound with the
direct family oracle. Preserve failures.

## Cost derivation and boundary

Planning only: 8 CPUs, 32 GiB RAM, 16 GiB disk, 48 core-hours/16 wall-hours.
Charge series truncation, branches, weights, interpolation nodes, Gaussian
calls, CRT primes, and memory. A toy query is not a complexity or speed result.

## What "done" means

All nine sums and the answer/witness match the direct oracle, no enumeration
fallback exists, and the complete query ledger is published. No protocol has
been frozen and no run has been scheduled.
