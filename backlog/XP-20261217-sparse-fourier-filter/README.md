# Sparse-Fourier filter beyond the small-image barrier

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L9 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can a large-image or factor-base-only approximate additive label support a
Wagner-style merge below `sqrt(r)` after label evaluation is charged?

## Why it changes a decision

Kaarelson's filter theorem leaves large images and filters correct only on
sums of factor-base points uncovered. A successful label would give a new
mechanism. A random-null or DLP-equivalent label closes this alternative
route and avoids repeating the closed low-bit experiment.

## Prerequisites

- Public-coordinate label with large image or approximate additivity only on
  factor-base sums.
- Held-out curves and size-matched random labels.
- A real merge with verified relations, not just Fourier statistics.

## Discriminating work

Measure additivity error, image size, largest fibre, and nonzero Fourier
coefficient. Then test the merge and charge label evaluation. Stop if the
statistics match random, if evaluation is DLP-equivalent, or if no sub-`sqrt(r)`
merge follows.

## Cost derivation and boundary

Planning only: 8 CPUs, 32 GiB RAM, 16 GiB disk, 48 core-hours/16 wall-hours.
Require explicit lists and verified relations; an anomaly alone is not a solver.

## What "done" means

Label statistics, independent random control, full merge/cost record, and a
survive/kill decision. No protocol has been frozen and no run has been scheduled.
