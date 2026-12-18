# Multi-scale theta-index split

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L8 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can three or more nested theta-index scales produce an explicit polynomial
exponent below `1/2` while preserving precision and memory control?

## Why it changes a decision

This would be a new route to a polynomial cube root, not another leading-
constant tweak. Failure closes the multi-scale direction before an expensive
implementation is attempted.

## Prerequisites

- Explicit three-scale frequency/interval/precision/memory recurrence.
- Exact small example exercising all three scales and an independent direct sum.
- Existing two-scale bound as the required rejection comparison.

## Discriminating work

Derive the recurrence and check it on the smallest exact example. Stop if it
reintroduces the two-scale bound, loses precision or memory control, or gives
no explicit polynomial improvement below `1/2`.

## Cost derivation and boundary

Planning only: 4 CPUs, 16 GiB RAM, 8 GiB disk, 32 core-hours/16 wall-hours.
This is a mathematical model before code. No claim follows from a parameter
split without the full summation and proof chain.

## What "done" means

An exact recurrence with named constants, a direct-sum control, and either an
explicit exponent below `1/2` or a kill record. No protocol has been frozen
and no run has been scheduled.
