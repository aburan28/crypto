# Dickson/norm-one-torus selectors for prime-field factor-base smoothness

**Date**: 2026-12-10

**PR**: https://github.com/isogeny-labs/crypto/pull/7630

**Status**: scoped mathematical assessment and unrun protocol;
`[pcc:unverified]`.  Historical repository reports are untrusted claims, not
verified evidence.  Group-order smoothness, Pohlig–Hellman and pairing transfers
are outside this assessment.

## On-topic formulation

The norm-one torus is

```text
T_2(F_p) = { z in F_(p^2)* : z^(p+1)=1 }.
```

For nonzero `z`, Dickson polynomials satisfy

```text
D_n(z+z^(-1),1) = z^n+z^(-n).
```

Thus a torus element can be represented by the x-only/trace coordinate
`x=z+z^(-1)`, with `z` and `z^(-1)` sharing that coordinate.  A factor base built
from such coordinates has an explicit algebraic selector and inversion symmetry.

The ECDLP index-calculus question is not whether the integer `p+1` is smooth.
It is whether this selector supplies a cheap partial section

```text
s(Q) = (P_1,...,P_m),   P_i in V,   P_1+...+P_m=Q,
```

on a useful set of targets, with sufficient independent relation rank and lower
fully charged cost than the matched solver on an equal-cardinality base.

## What the torus could actually contribute

1. **Structured factor base.**  Torus traces give a deterministic algebraic set
   with inversion pairing.  This may change factor-base equations or relation
   density, but equal cardinality alone implies no advantage.
2. **Binomial-specialized relation system.**  Substituting
   `x_i=z_i+z_i^(-1)` into a Semaev polynomial gives a Laurent system.  Adding
   binomial conditions such as `z_i^(2n)+1=0` may permit a special resultant or
   subresultant circuit that avoids generic elimination.
3. **Orbit compression.**  Inversion and pair-swap quotients can reduce a root
   grid or coefficient table.  The quotient's retained width, recurrence and
   witness state must all be charged.
4. **Displacement/low-rank elimination.**  A coefficient matrix with reusable
   Toeplitz/Hankel/displacement generators could support a cheaper second
   elimination.  Rank must be computed exactly; it is not inferred from the
   Dickson name.

None is a relation by itself.  A zero/nonzero resultant needs an exact finite
miss or a recovered tuple, signs and curve-arithmetic verification.

## Mathematical boundary

The torus order and Dickson identity define a representation, not a
decomposition algorithm.  Following
`research/smoothness_fp_20261205/NOTE.md`, this is branch (C) of the section
criterion: a selector still needs density, a cheap inverse and relation rank.
Trace compression also does not supply a general trace-only group law; any sign
or lift choices needed for witness recovery are explicit costs.

A positive mechanism would need to show at least one of:

- higher checked independent-relation yield than an equal-cardinality ordinary
  base under the same solver;
- a special-resultant circuit that avoids the generic quadratic intermediate
  and recovers an exact witness or finite miss;
- an exact orbit/displacement recurrence whose work and retained state lower
  the complete charged cost against the matched reference.

No such gain is asserted here.

## Historical claims are not evidence

The repository contains reports claiming a matched torus-base null, equal torus
and split-Dickson F4 degrees, full-box Laurent support, full-rank displacement
operators and base-four circuit obstructions.  **None is assumed correct.**  They
are listed in `SOURCES.md` only as hypotheses and replay obligations.  They do
not support a positive or negative conclusion in this assessment.

The proposed protocol independently reconstructs every curve, base, polynomial,
matrix, relation and reference output.  It does not import a historical verdict.

## Discriminating experiment

`PROTOCOL.md` compares an ordinary equal-cardinality base, a torus base with the
same solver, a binomial-specialized torus eliminator and an orbit/displacement
variant on identical public targets.  The primary decision is exact witness/miss
equivalence plus fully charged cold `C/R`, not the torus label or a support plot.
