# Certified dyadic Gaussian evaluator and cost law

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L2 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Can the papers' dyadic Gaussian evaluator meet its error bound with
`2^{O(s)}poly(N,P)` work and polynomial precision, and what does it cost?

## Why it changes a decision

The native `f64` kernel has no `2^{-t}` guarantee and shows roughly fourfold
error growth per recursion depth. The full sphere bridge cannot be assessed
until the papers' precision model and actual closest-vector cost are measured.

## Prerequisites

- Arbitrary-precision real/complex tables and exact rational data.
- Direct truncated-sum and independent high-precision oracles.
- Both Zhang and Kiltz parameter schemes, including ill-conditioned metrics.

## Discriminating work

At `s = 1,2,4,8,12` and `P = 64,256,1024`, record actual error, lattice terms,
closest-point candidates, doubling steps, and phase evaluations. Stop if work
grows as `P^{Theta(s)}` after accounting for `2^{O(s)}`, if certified error
fails, or if closest-point enumeration is unbounded.

## Cost derivation and boundary

Planning only: 8 CPUs, 32 GiB RAM, 16 GiB disk, 48 core-hours/16 wall-hours.
Charge arbitrary-precision arithmetic, CVP preprocessing, all candidates,
output precision, and memory. `f64` residuals alone are not an improvement or
an asymptotic result.

## What "done" means

A native certified implementation, exact error/cost records, and either a
passing bound with full accounting or a falsification of the claimed cost law.
No protocol has been frozen and no run has been scheduled.
