# P-192 relation successors after the frozen tangent run

These are separate, predeclared successors.  None changes the frozen
1,536-source tangent schedule or its acceptance gate.  A successor receives a
new protocol, immutable schedule, capacity calculation and checkpoint before
it observes scientific data.

## 1. Retain irreducible tangent quadratics as degree-2 places

The current collector admits only split residual quadratics.  An irreducible
quadratic is nevertheless one Frobenius-stable degree-2 place on the quartic,
so discarding it loses a rational divisor and roughly half of the generic
tangent classifications.

Implement arithmetic over `F_p[u]/(q)`, evaluate both conjugates through the
retained map, and verify the trace under `B` on P-192.  Use the monic quadratic
plus its signed trace image as the canonical large-prime key.  A tangent with
one irreducible residual contributes a one-large-prime row.  Repeated place
keys and coefficient-aware cycles produce full rows only after quartic KM and
P-192 replay.  Exceptional controls must cover inseparable/double residuals,
conjugation, infinity/local map charts and sign canonicalization.

Primary gate: positive independently replayed rank gain per total degree-2
place promoted, with every split and irreducible classification counted.

## 2. Contact-conic edges over the same place universe

Use a conic with prescribed first-order contact at one frozen promoted point
and three independently scheduled old-base anchors.  Bezout gives degree
eight; the double contact plus three simple anchors leaves residual degree
three.  This is neither the closed line family nor the previous five-anchor
conic family.  Its split, `1+2` and irreducible-cubic patterns can connect the
degree-2 vertices from lead 1 instead of continuously creating private point
columns.

Freeze anchor strides and candidate count before execution.  Gate on graph
cycle/nullity yield and combined rank per KM/map second, not raw split count.

## 3. Costed geometric factor-base expansion

If the tangent result shows substantial old-base hits but insufficient cycles,
add deterministic quartic-point windows in stages (4,096, 16,384, then 65,536
new points).  For every stage, charge point construction, map/subgroup checks,
memory, elimination and predecessor costs.  Stop at the first stage whose
incremental rank per promoted column or per CPU second does not improve.

The selection rule must be coordinate-independent of observed relations; no
post-result choice of abscissa window or sign representative is allowed.

## 4. Two-large-prime hypergraph recombination

Retain rows with up to two new rational points or closed places.  Store actual
coefficients modulo the P-192 subgroup order; ordinary unweighted graph cycles
are insufficient.  Compute sparse left kernels, replay each cancellation in
the quartic Jacobian, then replay the transported P-192 sum.  Report private
vertices, component sizes, 2-core, rank/nullity and full relation yield.

This lead is activated only after leads 1 or 2 demonstrate repeated residual
keys at a cost compatible with a nonzero cycle forecast.
