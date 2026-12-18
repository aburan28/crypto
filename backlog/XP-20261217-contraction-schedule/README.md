# EC-network contraction schedule

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L10 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can local arithmetic predicates and a better junction tree beat the 550-edge
multiplication gadget after all predicate evaluation and table storage are
charged?

## Why it changes a decision

A better schedule lowers the effective BTN constant and could reopen a
specialized subexponential route. Failure closes local-predicate optimization
and prevents the confusion of edge count or binary-gate treewidth with actual
contraction cost.

## Prerequisites

- Exact junction-tree table widths and predicate-evaluation costs.
- Independent contraction count and witness verification.
- The published multiplication gadget and its degree cap as baseline.

## Discriminating work

Enumerate candidate junction trees for a fixed EC-addition network and compute
exact table widths and predicate costs. Stop if no schedule beats the gadget
after all evaluation and storage, or if the degree cap is violated.

## Cost derivation and boundary

Planning only: 16 CPUs, 64 GiB RAM, 32 GiB disk, 96 core-hours/24 wall-hours.
Table width, local predicate complexity, description size, memory, and all
queries belong in the comparison. The external contraction theorem remains an
assumption.

## What "done" means

Exact schedule/cost tables, independent contraction and witness checks, and a
survive/kill decision. No protocol has been frozen and no run has been scheduled.
