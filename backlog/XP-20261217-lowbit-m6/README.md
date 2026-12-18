# Low-bit-stratified m=6 partial sums

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L7 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can low-bit stratification drive m=6 relation query+build below `9p^{1/3}` and
memory below `p^{1/3}` on two consecutive size doublings?

## Why it changes a decision

The generic 3+3 engine has `Theta(p^{1/2})` time and memory, while probe
counts scatter around uniformity. A stratified algorithm tests that observed
non-uniformity directly. A random-null result closes the low-bit route rather
than hiding the generic barrier behind another table split.

## Prerequisites

- Low-bit fibre law and stratified tables with a shuffled null.
- Frozen m=6 curves, factor bases, residuals, and seed policy.
- Verified decompositions and complete miss and memory accounting.

## Discriminating work

Measure expected query+build, memory, verified-hit rate, and misses per
stratum. Charge every auxiliary table and false lead. Stop unless both cost
thresholds hold on two consecutive size doublings with no full-table fallback.

## Cost derivation and boundary

Planning only: 16 CPUs, 64 GiB RAM, 64 GiB disk, 96 core-hours/24 wall-hours.
Every partial sum, table entry, query, negative probe, memory byte, and
verification belongs in the ledger. A constant-factor effect is engineering,
not cube root.

## What "done" means

Verified decompositions, full time/memory ledgers on two doublings, and either
a proof of the relevant fibre law or a random-null kill record. No protocol
has been frozen and no run has been scheduled.
