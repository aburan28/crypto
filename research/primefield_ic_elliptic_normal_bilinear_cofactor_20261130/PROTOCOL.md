# Lifted quadratic cofactor ideal protocol

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-COFACTOR-007`

Status: frozen before implementation output. [pcc:unverified]

## Question

Can auxiliary quartic and cofactor coefficients replace Protocol 006's
degree-14 expanded remainder equations by a sparse quadratic system that is
cheaper to solve, while recovering the identical coordinate-only witnesses?

## Construction

Reuse all Protocol-004 cells and Protocol-006 normalization
`B1=1`, `F(-R)=0`. Introduce independent monic quartic coefficients
`q0,...,q3` and impose the four quadratic identities equating them to the
exact quotient `-N_F/(x-r)`. Introduce a monic degree-`n-4` polynomial

```text
h=h0+h1*x+...+x^(n-4)
```

and impose every coefficient equation of

```text
q*h=x^n-1.
```

The product equations are bilinear in `(q,h)` and the four norm-link equations
are quadratic in the three section variables. No expanded modular-power
equation, root-quartic enumeration, or coefficient-pair/triple scan is allowed.

## Candidate solver and control

Compute an F5B graded-reverse-lex basis, require a zero-dimensional ideal,
then apply FGLM to lex order. Recover roots only through staged univariate
scans and verify every original quadratic equation, section zero, signed point,
and group sum. Charge both basis phases, all root evaluations, and recovery.

For each geometry cell, generate a deterministic support-matched random system:
four random quadratic link equations on the same monomial supports and the
same sparse bilinear multiplication equations with independently randomized
nonzero coefficients. Run the identical basis/FGLM/root pipeline and retain
zero-dimensional failures, timeouts, basis sizes, degrees, and roots.

## Frozen stages and decisions

1. Run both p=31, n=10 target arms with a 300-second and 1-GiB per-cell cap.
2. Only if both exact geometry cells finish and recover Protocol-005 hashes,
   run p=61 and p=101 unchanged.
3. `LIFTED_COFACTOR_ADVANCE` requires exact hashes and less complete solver
   work than Protocol 005's 6,510/12,810/21,210 inverse trials at each field.
4. `LIFTED_COFACTOR_STOP` records valid but slower, positive-dimensional,
   timeout, OOM, or non-shape results. `INVALID` records any custody or
   correctness failure.

Two byte-identical runs, a separate verifier, and mutations of a link equation,
product equation, basis receipt, witness, random receipt, resource cap, and
decision are required before publication. This is a bounded component test,
not a growing-family or complete ECDLP claim. [pcc:unverified]

## Sources

The KB remains unavailable. Sources are Protocols 004--006, Semaev 2004/031,
Fisher's elliptic-normal-quintic work, Diem 2005/119, and the repository's
F4/msolve notes. The lifted factor/cofactor representation is standard
polynomial divisibility; its composition with this frozen section norm is the
tested configuration, not a novelty claim.
