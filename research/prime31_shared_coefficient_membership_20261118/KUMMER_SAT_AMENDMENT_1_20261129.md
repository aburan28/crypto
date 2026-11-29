# Prime31 Kummer/S3 SAT protocol amendment 1

Frozen 2026-11-29 after the base protocol and before candidate implementation,
test execution, isolated grader output, formula generation, or solver rows. No
experimental outcome motivated this correction.

## Correct typed domain of the local exhaustive gate

Item 1 of `PROTOCOL_KUMMER_SAT_20261129.md` says to exhaust every canonical
Kummer-state triple over the toy field. A finite Kummer state is, by definition,
an actual class of a point on the curve, not an arbitrary canonical field word.
Some `x in F_31` do not lift to the curve and therefore are not typed child
states. Requiring a local S3 gate to reject those non-states would silently add
a quadratic-residuosity predicate that is neither part of the candidate nor
needed for tree soundness.

The frozen exhaustive test is therefore quantified as follows:

1. enumerate every pair of actual toy-curve Kummer classes, including the
   identity;
2. for each pair, test every possible parent representation: identity and all
   31 canonical finite words, including non-liftable words;
3. require the Boolean five-branch `AddK` result to equal the independent set
   of classes obtained by lifting the two valid children and trying both signs.

Thus a non-liftable parent must be rejected. Child validity then propagates
from the eight public leaf classes through all seven tree relations. The
separate exhaustive B2 toy-tree test remains required and compares complete
tree reachability with all 256 affine sign vectors for every one of the 256
index words. Together these tests cover the exact typed local relation and its
composition without adding a foreign liftability circuit.

All other protocol fields, resources, ordering, advancement thresholds, stop
rules, custody, and claim boundaries are unchanged. Standing remains
`[pcc:unverified]` and `registered=false`.
