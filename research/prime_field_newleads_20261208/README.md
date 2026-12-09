# New leads for prime-field ECDLP (devised 2026-12-08)

This directory contains 15 genuinely new leads devised by deep assessment of the existing 189-lead set in `research/lead_sweep_20261110/`.  Each lead addresses a coverage gap in the existing set.

## Coverage gaps identified

The existing 189 leads cover:
- Index calculus variants (Semaev, Weil descent, digit presentations)
- Summation polynomials and Gröbner bases
- SAT/SMT solving
- Isogeny-based approaches
- Pairing-based transfers
- Machine learning
- Quantum approaches
- Special curve cases
- Constant-factor engineering
- Elliptic nets/divisibility sequences
- Lattes dynamics
- p-adic methods
- Code-based approaches
- Tensor methods
- k-tree joins

**Missing entirely**: tropical geometry, modular forms/Galois representations, Iwasawa theory, matroid theory, hypergraph methods, algebraic topology/cohomology, p-adic Hodge theory, derived algebraic geometry, quantum-inspired tensor networks, information-theoretic methods, arithmetic dynamics (general), Diophantine approximation (general), model theory, noncommutative geometry, homotopy theory.

## New leads

| Lead | Family | Disposition | Risk |
|------|--------|-------------|------|
| LEAD-NEW-tropical-degeneration | exotic | open_unexamined | High |
| LEAD-NEW-modular-galois-relations | exotic | open_unexamined | High |
| LEAD-NEW-iwasawa-euler-systems | exotic | open_unexamined | Very high |
| LEAD-NEW-matroid-point-config | exotic | open_unexamined | High |
| LEAD-NEW-hypergraph-decomp | exotic | open_unexamined | High |
| LEAD-NEW-algebraic-topology-cohomology | exotic | open_unexamined | High |
| LEAD-NEW-p-adic-hodge-perfectoid | exotic | open_unexamined | High |
| LEAD-NEW-derived-ag-motivic | exotic | open_unexamined | Very high |
| LEAD-NEW-quantum-inspired-tensor | exotic | open_unexamined | High |
| LEAD-NEW-info-theoretic-entropy | exotic | open_unexamined | High |
| LEAD-NEW-arithmetic-dynamics-general | exotic | open_unexamined | High |
| LEAD-NEW-diophantine-approx-general | exotic | open_unexamined | High |
| LEAD-NEW-model-theory-ominimal | exotic | open_unexamined | Very high |
| LEAD-NEW-noncommutative-geometry | exotic | open_unexamined | Very high |
| LEAD-NEW-homotopy-tmf | exotic | open_unexamined | Very high |

All are marked `open_unexamined` because they are speculative and have not been tested.  Each has a `PROTOCOL.md` with a preregistered hypothesis, falsification criterion, and method.

## Closure experiments

See `CLOSURE_EXPERIMENTS.md` for the experiment matrix and closure conditions for each lead.

## Honest assessment

These are **high-risk, speculative** directions.  The existing 189 leads have been extensively tested and none show a breakthrough [pcc:unverified] for prime-field ECDLP.  The new leads are genuinely novel but may not yield practical attacks.

The purpose of these leads is to:
1. Document coverage gaps in the existing lead set
2. Provide testable hypotheses for future exploration
3. Ensure that if any of these directions prove fruitful, the repository has a record of the initial hypothesis

## Standing

All leads are [pcc:unverified], devised by deep assessment, no experimental evidence yet.  Closure experiments are proposed but not yet run.
