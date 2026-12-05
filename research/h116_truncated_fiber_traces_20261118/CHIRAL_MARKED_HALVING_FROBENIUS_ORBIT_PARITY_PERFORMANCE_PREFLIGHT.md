# H116 marked-halving Frobenius-orbit performance preflight

The first pushed source gate, commit `8aee10e228`, froze protocol
`H116-CHIRAL-MARKED-HALVING-FROBENIUS-ORBIT-PARITY-001`.  Its first
permissible execution remained in the extension-field control phase at
approximately 100% CPU for ten minutes and emitted no result JSON, selected
predicate, or scalar-label score before it was interrupted.

Inspection found that each call to the shared extension-field square-root
routine independently searched for a quadratic nonresidue.  Every nonzero
base-field element is a square in the degree-four extension, so each of the
many identical searches passed hundreds of base-field candidates before
reaching the same non-base element.

Protocol `-002` computes the first deterministic quadratic nonresidue once
per curve and passes it to an otherwise identical Tonelli--Shanks routine.
It retains the same extension modulus, square roots, four fiber points,
Frobenius permutation, character cross-check, predicates, rules, statistic
and controls.  This is a control-path cache, not an observable or rule change.
[pcc:unverified]
