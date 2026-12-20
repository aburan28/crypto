# Shared-center lattice enumeration

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L4 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Does one shared lattice enumeration tree reduce total work across interval
centers after all tree, candidate, query, and memory costs are charged?

## Why it changes a decision

The finite-field Gaussian-DLP v2.2 reuses one enumeration across centers. A
successful port removes repeated closest-vector work from the elliptic-net
Gaussian evaluator; failure closes a concrete optimization instead of leaving
an untested assumption.

## Prerequisites

- A real interval-smoothing schedule and exact output comparison.
- Independent enumeration as baseline and an adversarial no-sharing null.
- Complete memory and certified-box accounting.

## Discriminating work

Compare independent enumerations with one shared tree, requiring exact outputs.
Record unique candidates, all candidates, tree copies, CVP queries, and memory.
Stop if there is no net reduction or if centers require incompatible boxes.

## Cost derivation and boundary

Planning only: 8 CPUs, 32 GiB RAM, 16 GiB disk, 32 core-hours/12 wall-hours.
Count every shared and per-center operation. A smaller CVP count alone is not
an end-to-end improvement.

## What "done" means

Exact output parity plus a complete independent-vs-shared cost table and a
survive/kill decision. No protocol has been frozen and no run has been scheduled.
