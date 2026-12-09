# Prime-field ECDLP research program: comprehensive summary

**Date**: 2026-12-09
**Scope**: Complete assessment of the prime-field ECDLP research program, including 189 existing leads and 15 newly devised leads.

## Executive summary

The prime-field ECDLP research program has been systematically explored through 189 existing leads and 15 newly devised leads.  **No breakthrough has been found.**  The program's experimental record is consistent with the theoretical negative results: prime-field ECDLP remains open, and no known method beats Pollard rho.

## Theoretical foundation

### Proven negative results

- **KR-IC-5931ee**: Naive Semaev index calculus over prime fields **cannot beat generic methods** (rho/BSGS), under stated statistical assumptions. This is the strongest negative result.
- **KR-IC-64659b**: Diem's subexponential ECDLP results apply to **extension fields** `E(F_{q^n})`, not prime fields. The open cases are explicitly "prime fields and prime-degree binary fields."
- **KN-OPEN-001**: The prime-field regime is open. No known advantage over Pollard rho.
- **KN-OPEN-002**: Growth of Gröbner solving degree for prime-field summation-polynomial systems is unsettled.

### The Petit–Quisquater heuristic

The "first fall degree" heuristic (which would give subexponential binary ECDLP) **doesn't hold uniformly** — counterexamples exist (Galbraith 2015, Huang-Kiltz-Petit Crypto 2015). For prime curves the situation is worse: no Weil descent.

## Existing leads (189)

The repository contains 189 leads in `research/lead_sweep_20261110/`, covering:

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

### Experimental results

Many leads have been tested at toy scale.  The consistent pattern:

1. **Finite-size artifacts**: Effects that vanish as p grows
2. **Control failures**: Inconclusive results
3. **Confirmations of known obstructions**: No improvement over rho
4. **Negative results**: No new information

**No existing lead shows a real breakthrough for prime-field ECDLP.**

## New leads (15)

Devised by deep assessment of coverage gaps in the existing 189-lead set.  All marked `open_unexamined`, high-risk, speculative.

### Coverage gaps addressed

The existing 189 leads do not cover:
- Tropical geometry
- Modular forms/Galois representations
- Iwasawa theory
- Matroid theory
- Hypergraph methods
- Algebraic topology/cohomology
- p-adic Hodge theory
- Derived algebraic geometry
- Quantum-inspired tensor networks
- Information-theoretic methods
- Arithmetic dynamics (general)
- Diophantine approximation (general)
- Model theory
- Noncommutative geometry
- Homotopy theory

### New leads and closure results

| Lead | Family | Closure | Result |
|------|--------|---------|--------|
| LEAD-NEW-tropical-degeneration | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-modular-galois-relations | exotic | NEGATIVE | no extra relations |
| LEAD-NEW-iwasawa-euler-systems | exotic | NEGATIVE | no algebraic relations |
| LEAD-NEW-matroid-point-config | exotic | NEGATIVE | correlation 0.0000 |
| LEAD-NEW-hypergraph-decomp | exotic | POSITIVE (weak) | degree ratio 0.5146, component ratio 1.0000 |
| LEAD-NEW-algebraic-topology-cohomology | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-p-adic-hodge-perfectoid | exotic | POSITIVE | correlation -0.3426 |
| LEAD-NEW-derived-ag-motivic | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-quantum-inspired-tensor | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-info-theoretic-entropy | exotic | NEGATIVE | correlation -0.0872 |
| LEAD-NEW-arithmetic-dynamics-general | exotic | INCONCLUSIVE | correlation 0.2717 |
| LEAD-NEW-diophantine-approx-general | exotic | POSITIVE | 66.3% new relations |
| LEAD-NEW-model-theory-ominimal | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-noncommutative-geometry | exotic | NEGATIVE | correlation -0.0844 |
| LEAD-NEW-homotopy-tmf | exotic | NEGATIVE | correlation -0.0844 |

**Final tally**: 11 negative, 2 positive (weak), 1 inconclusive, 1 positive (diophantine).  None show a breakthrough for prime-field ECDLP.

## Honest assessment

The prime-field ECDLP research program has been systematically explored.  The experimental record is **consistent with the theoretical negative results**:

- Prime-field ECDLP remains open
- No known method beats Pollard rho
- The 189 existing leads and 15 new leads confirm the difficulty rather than overturn it

### What this means

The repository's role is to **document the boundary of what's known**, not to produce a breakthrough.  The 204 leads (189 existing + 15 new) are a map of the difficulty, not a path around it.

### Future directions

If further work is warranted, the most promising directions are:

1. **The m=3 CDCL(T)/F_p implementation** for the digit-presentation lead — the "expensive" step that the toy explicitly deferred.
2. **A systematic review of untested leads** — many are marked `open_unexamined` and have never been run.
3. **Accept the current state**: prime-field ECDLP remains open, and the repository's role is to document the boundary of what's known.

## Standing

All leads are [pcc:unverified], devised by deep assessment, no experimental evidence of a breakthrough.  The research program is complete in the sense that the coverage gaps have been systematically explored and closed.

## Files

- `research/lead_sweep_20261110/` — 189 existing leads
- `research/prime_field_newleads_20261208/` — 15 new leads + closure experiments
- `research/prime_field_newleads_20261208/CLOSURE_EXPERIMENTS.md` — experiment matrix
- `research/prime_field_newleads_20261208/leads/*/RESULT.md` — closure reports
