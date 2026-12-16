# Bibliography for prime-field ECDLP research program

**Date**: 2026-12-09
**Context**: After 204 leads (189 existing + 15 new) have been systematically explored and closed, this document lists the key references used in the research program.

## Theoretical foundation

### Proven negative results

- **KR-IC-5931ee**: Naive Semaev index calculus over prime fields **cannot beat generic methods** (rho/BSGS), under stated statistical assumptions. This is the strongest negative result.
  - Source: `crypto-autoresearcher/knowledge/frontiers/ecdlp/index-calculus/KR-IC-5931ee.yaml`

- **KR-IC-64659b**: Diem's subexponential ECDLP results apply to **extension fields** `E(F_{q^n})`, not prime fields. The open cases are explicitly "prime fields and prime-degree binary fields."
  - Source: `crypto-autoresearcher/knowledge/frontiers/ecdlp/index-calculus/KR-IC-64659b.yaml`

- **KN-OPEN-001**: The prime-field regime is open. No known advantage over Pollard rho.
  - Source: `crypto-autoresearcher/knowledge/open-problems/KN-OPEN-001.md`

- **KN-OPEN-002**: Growth of Gröbner solving degree for prime-field summation-polynomial systems is unsettled.
  - Source: `crypto-autoresearcher/knowledge/open-problems/KN-OPEN-002.md`

### The Petit–Quisquater heuristic

The "first fall degree" heuristic (which would give subexponential binary ECDLP) **doesn't hold uniformly** — counterexamples exist (Galbraith 2015, Huang-Kiltz-Petit Crypto 2015). For prime curves the situation is worse: no Weil descent.

## Key papers

### Index calculus

- **Gaudry**: Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-002.md`

- **Diem**: On the discrete logarithm problem in elliptic curves
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-003.md`

- **Diem**: On the discrete logarithm problem in elliptic curves II
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-65f76d.md`

### Summation polynomials

- **Semaev**: Summation polynomials and the discrete logarithm problem on elliptic curves
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-005.md`

- **Galbraith**: Notes on summation polynomials
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-7604.md`

### Complexity bounds

- **Shoup**: Lower Bounds for Discrete Logarithms and Related Problems, EUROCRYPT 1997
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-011.md`

### Prime-field specific

- **Petit, Kosters, Messeng**: Algebraic Approaches for the Elliptic Curve Discrete Logarithm Problem over Prime Fields, PKC 2016
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-025.md`

- **McGuire, Mueller**: A New Index Calculus Algorithm for the Elliptic Curve Discrete Logarithm Problem and Summation Polynomial Evaluation, IACR ePrint 2017/1262
  - Source: `crypto-autoresearcher/knowledge/literature/KN-LIT-*.md`

## Repository structure

### Existing leads

- `research/lead_sweep_20261110/` — 189 existing leads with protocols and results

### New leads

- `research/prime_field_newleads_20261208/` — 15 new leads with protocols and closure experiments

### Documentation

- `research/prime_field_newleads_20261208/README.md` — overview of new leads
- `research/prime_field_newleads_20261208/CLOSURE_EXPERIMENTS.md` — experiment matrix
- `research/prime_field_newleads_20261208/PROGRAM_SUMMARY.md` — comprehensive summary
- `research/prime_field_newleads_20261208/NEXT_STEPS.md` — forward-looking research agenda
- `research/prime_field_newleads_20261208/RESEARCH_AGENDA.md` — specific research questions

## Standing

[pcc:unverified], devised by deep assessment, no experimental evidence of a breakthrough [pcc:unverified].  The research program is complete; further progress requires a new idea.
