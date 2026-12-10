# Decomposition envelopes for elliptic-curve smoothness

**Date**: 2026-12-09
**PR**: https://github.com/isogeny-labs/crypto/pull/7594
**Status**: candidate mathematics and unrun protocol; novelty-unverified;
`[pcc:unverified]`.

## Idea

For a target `Q`, factor base `V` and arity `m`, define a polynomial whose roots
are algebraic labels of all admissible decompositions of `Q` over `V`.  This
**decomposition envelope** is a representation of the target's smoothness:
existence of a root is equivalent to a decomposition, and a separating label
turns each root back into a relation witness.

`THEORY.md` defines the object, its resultant realization, the squarefree versus
witness-preserving distinction, a dual-tangent specialization, and a
translation-symmetry obstruction.  `PROTOCOL.md` gives the exact closure
experiment against enumeration and Semaev/F4.

## Critical boundary

The envelope is not automatically an efficient algorithm.  Computing it by a
generic resultant can be the incumbent elimination problem under another name.
Positive closure requires a direct construction that recovers every relation and
reduces fully charged cost; otherwise the protocol closes negative or
obstructed.

## Files

- `THEORY.md`: definitions, formulas and obstruction analysis.
- `PROTOCOL.md`: frozen experiment and closure conditions.
- `SOURCES.md`: KB receipt, prior mechanisms and literature.

No experiment has been run.  No PCC claim, performance result or
cryptographic-scale attack is asserted.
