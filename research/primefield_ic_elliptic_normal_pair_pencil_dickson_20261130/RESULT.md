# Protocol 014 result: exact pair pencils, no component advance

Status: `[pcc:unverified]`

Frozen decision: `PAIR_PENCIL_NO_COMPONENT_ADVANCE`.

## Outcome

The pair-pencil Dickson-gcd candidate recovered the exact direct
four-subset witness set in all 22 frozen cells: 2,390/2,390 witnesses.  The
complete direct-pencil and Protocol-013 residual controls recovered the same
2,390 witnesses, every planted source replayed, all 4,508 pair pencils were
independent, every symbolic division remainder was zero, and the full wrong
orientation recovered zero target witnesses.

The candidate reduced 606,456 explicit projective-pencil parameter visits to
23,444 finite gcd roots plus 85 accepted infinity charts, 23,529 tested
parameters in total.  This is an aggregate parameter-count reduction by
approximately 25.775.  Its 14,340 exact replay hits deduplicated to the 2,390
ground witnesses.  All five synthetic split, nonsplit, repeated, leading-zero
and infinity-only controls passed.

## Frozen component gate

The required comparison is cellwise, not aggregate.  Six of the ten OOS
cells tested fewer gcd-root parameters than Protocol 013 triples; four did
not:

| OOS family | arm | gcd roots/charts | residual triples | strictly below |
|---|---|---:|---:|---|
| `p=41,n=20` | fresh | 163 | 160 | no |
| `p=41,n=20` | planted | 164 | 160 | no |
| `p=41,n=40` | fresh | 7,590 | 4,480 | no |
| `p=41,n=40` | planted | 7,590 | 4,480 | no |
| `p=181,n=20` | fresh | 942 | 3,640 | yes |
| `p=181,n=20` | planted | 1,041 | 3,640 | yes |
| `p=241,n=20` | fresh | 329 | 1,320 | yes |
| `p=241,n=20` | planted | 261 | 1,320 | yes |
| `p=241,n=40` | fresh | 1,145 | 4,060 | yes |
| `p=241,n=40` | planted | 1,038 | 4,060 | yes |

The candidate therefore fails the frozen all-OOS root-compression gate even
though its aggregate 23,529 parameters are below the 32,984 residual triples.

## Charged algebra

The candidate charged 126,415,807 field additions, multiplications and
inversions, versus 2,323,851 for the Protocol-013 residual control, a factor
of approximately 54.399.  The candidate totals were 64,228,642 symbolic
additions, 61,324,224 symbolic multiplications, 805,742 symbolic inversions
and 57,199 recovery inversions.  It performed 812,353 polynomial divisions,
272,587 gcd steps and 72,916 deterministic factor-split attempts.

The residual coefficient polynomials `L,M,K` had degree at most two.  The
cleared `F_n,G_n` degrees reached 80 and the maximum gcd degree was 40.
Among the 23,529 tested parameters, 3,397 residual quadratics had repeated
roots and 20,132 supplied distinct residual-root pairs.  There were no
nonsplit or leading-zero survivors after the Dickson conditions.

The unchanged generic pair control used 4,508 pair additions.  The candidate
still constructs one symbolic degree-`Theta(n)` gcd problem for each of those
`Theta(B^2)` pairs, so neither the parameter reduction nor exact witness
recovery is a total-cost improvement.

## Custody and verification

Both 115,714-byte producer outputs are byte-identical at SHA-256
`22441b32d102cc590357bcc1d60cdb249de152cfae4257c609622b95e6c524be`.
The separately structured verifier imports no Protocol-014 producer code. It
independently rebuilt all 22 targets, direct truth sets, pair kernels, binary
norms, Dickson polynomials, gcd roots, finite and infinity charts, recovered
witnesses, controls, operation counts and the frozen decision.  It rejected
all 11 explicit mutations to the target, kernel basis, `L`, `F_n`, `G_n`,
gcd, parameter, witness hash, infinity control, operation count and decision.
Its receipt SHA-256 is
`675e604c41857376b53d0157ee50e912d7450d01922a1368ff481f5b4acddab6`.

The disclosed pre-freeze `p=31,n=5,fresh` development diagnostic is excluded
from qualification; the producer did not change afterward.  Lean proves the
Dickson root recurrence, homogeneous scaled recurrence and product-one plus
trace-two implication.  It does not formalize the polynomial implementation,
empirical sets, cost model, divisor bridge, or complexity.

## Claim boundary and successor

This closes only the frozen pair-by-pair Dickson-gcd component on this finite
panel.  Dickson/Newton recurrences, polynomial gcd and residual intersection
are classical; no novelty or priority claim is made.  There is no scalar
decoder, subquadratic algorithm, subexponential generic prime-field ECDLP
algorithm, asymptotic bound, or speedup.

The next experiment should remove the repeated pairwise polynomial work
rather than refactor it.  A falsifiable successor is a Grassmann/Chow batch:
encode each selected pair by its Pluecker secant coordinates, derive a single
incidence polynomial whose fibers specialize to the pair-pencil gcds, and use
a product/remainder tree to evaluate or factor all pair fibers together.
It must reconstruct the same witness set, retain direct pair pencils and
Protocol 013 as controls, and charge construction, specialization, factor and
output costs.  If the shared polynomial has dense pair-coordinate support or
the batch cost remains quadratic times degree, stop that representation.
