# Common-weight H = O(dB) span law

**Status:** draft. **Created:** 2026-12-17. **Source:** lead L1 of
`research/ecdlp_subexp_cuberoot_leads_20261217/README.md`.

## Question

Does `H_min = O(dB)` hold for the common-weight functional, with a constructive
sparse representation, or does it return to the valence-scale `Theta(dB^2)`?

## Why it changes a decision

Kiltz's Appendix A proves a common-weight functional at the much larger
valence bound. The lab's exact small table finds `H_min` near `0.2–0.61 dB`,
with sparse ±1 weights. Proving `O(dB)` would justify the conditional
`2 → sqrt(2)` leading-constant path. Refuting it closes that path and prevents
unsupported constant work.

## Prerequisites

- Exact convolution for `a_j(z)` and an independent rational-rank check.
- Oldform/Eisenstein/cusp decomposition of the truncated theta-series span.
- Explicit weight and denominator verification; no fitted exponent or novelty
  claim from the small table.

## Discriminating work

Extend exact tables to `B ∈ {101,257,1021}`, `d ∈ {1,2,3,4}`. Use two modular
prime ranks plus fraction-free rational elimination wherever feasible. Record
`H_min/dB`, span rank, weights, and denominator. Attempt the oldform
decomposition on the smallest cases.

Stop if `H_min/dB` rises on two consecutive size doublings without flattening,
if sparse weights disappear at valence scale, or if the modular-form analysis
proves no `O(dB)` functional exists.

## Cost derivation and boundary

Planning only: 4 CPUs, 16 GiB RAM, 8 GiB disk, 24 core-hours/12 wall-hours.
Charge exact table construction, rank verification, weights/denominator, and
later CRT use. There is no ECDLP timing comparison or speedup claim. A surviving
proof still needs the full frequency-cost chain.

## What "done" means

A source-linked report with exact tables, independent rank evidence, and either
a constructive proof of `H = O(dB)` or a counterexample/kill record. No protocol
has been frozen and no run has been scheduled.
