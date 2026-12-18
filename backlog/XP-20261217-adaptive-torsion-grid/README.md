# Adaptive torsion-grid evaluation minors

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L6 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can an incremental evaluation-minor search certify section independence using
fewer torsion-grid points than Kiltz's cohomological bound?

## Why it changes a decision

Kiltz's hidden torsion grid is a dominant setup and memory obstacle. A smaller
certified grid attacks that obstacle directly. Failure closes this replacement
for the full-grid algorithm and rules out practical extrapolation.

## Prerequisites

- Minimal evaluation-minor search with certified section independence.
- Exact labels/lifts and comparison against the full grid.
- Random dependent sections as a negative control.

## Discriminating work

For the smallest nontrivial section spaces, find the smallest grid that
certifies all required ranks. Charge basis search, lifts, labels, minor checks,
and CRT. Stop if the adaptive grid is within a constant factor of the full
grid, costs more than it saves, or still needs the full cohomological bound.

## Cost derivation and boundary

Planning only: 8 CPUs, 32 GiB RAM, 16 GiB disk, 48 core-hours/16 wall-hours.
Charge every grid point, lift, label, rank check, and CRT prime. One small
basis is not an asymptotic or cube-root result.

## What "done" means

Exact rank certificates, full-vs-adaptive cost accounting, and a general
lower/upper grid bound or a kill record. No protocol has been frozen and no
run has been scheduled.
