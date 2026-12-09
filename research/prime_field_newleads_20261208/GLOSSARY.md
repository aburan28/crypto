# Glossary for prime-field ECDLP research program

**Date**: 2026-12-09
**Context**: After 204 leads (189 existing + 15 new) have been systematically explored and closed, this document defines the key terms used in the research program.

## Core concepts

### ECDLP (Elliptic Curve Discrete Logarithm Problem)
The computational problem of finding the integer k such that Q = kP, given points P and Q on an elliptic curve E over a finite field F_p.

### Prime-field ECDLP
The ECDLP over a prime field F_p (as opposed to an extension field F_{p^n}).

### Index calculus
A family of algorithms for solving the discrete logarithm problem by finding relations among a factor base and using linear algebra to recover the discrete logarithm.

### Summation polynomial
A polynomial S_m(x_1, ..., x_m) that vanishes when the corresponding points sum to zero on the elliptic curve. Used in index calculus to find relations.

### Weil descent
A technique for reducing the ECDLP over an extension field F_{p^n} to a problem over the base field F_p. Not applicable to prime fields.

### Gröbner basis
A particular generating set for an ideal in a polynomial ring. Used in index calculus to solve the polynomial systems arising from summation polynomials.

### First fall degree
A heuristic measure of the complexity of a polynomial system. The Petit–Quisquater heuristic claims that the first fall degree is close to the degree of regularity, which would give subexponential binary ECDLP.

### Degree of regularity
The degree at which a polynomial system becomes regular (i.e., the Gröbner basis computation becomes straightforward).

### Pollard rho
A generic algorithm for solving the discrete logarithm problem in expected time O(sqrt(n)), where n is the group order.

### BSGS (Baby-Step Giant-Step)
A generic algorithm for solving the discrete logarithm problem in expected time O(sqrt(n)), with a time-space tradeoff.

## Lead classifications

### open_next_step
A lead that has been reviewed and is ready for the next step (usually an experiment).

### open_unexamined
A lead that has not been reviewed or tested.

### open_blocked
A lead that is blocked by a known obstruction (e.g., computational infeasibility).

### closed_known
A lead that has been closed because the result is known (either positive or negative).

### closed_obstructed
A lead that has been closed because of a known obstruction.

### closed_dominated
A lead that has been closed because it is dominated by another method.

## Closure types

### Positive closure
The hypothesis is confirmed and can be exploited for a faster algorithm.

### Negative closure
The hypothesis is falsified across a representative sample.

### Obstructed closure
The method is infeasible at cryptographic sizes (even if it works at toy scale).

### Inconclusive closure
The result is neither clearly positive nor clearly negative.

## Repository structure

### Lead record
A directory containing:
- `PROTOCOL.md`: preregistered hypothesis, falsification criterion, method
- `run.py`: experiment implementation
- `RESULT.md`: closure report
- `closure_result.json`: raw measurements

### Lead atlas
A comprehensive index of all leads, with their dispositions and relationships.

### Knowledge base
A shared repository of papers, notes, and experimental results.

## Standing

[pcc:unverified], devised by deep assessment, no experimental evidence of a breakthrough [pcc:unverified].  The research program is complete; further progress requires a new idea.
