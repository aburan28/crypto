# Protocol 013: target-conditioned residual-quintic completion

Frozen: 2026-11-30, after merged Protocol 012 result PR #6050 and before
implementing or evaluating the residual candidate. All claims remain
`[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-RESIDUAL-QUINTIC-013`

## Question and candidate

For `E/F_p : y^2=x^3+a*x+b`, target `T=(r,s)`, and the corrected
target-normalized `L(5O)` row

```text
H^-_P = (x-r, x^2-r^2, y+s, x*y+r*s),
```

can three distinct-abscissa factor-base points determine a section and recover
the fourth point by constant-degree residual intersection, without enumerating
the `p+1` points on a projective pair-line?

For each distinct-label triple, row-reduce its three corrected rows. A rank
three triple has a unique projective kernel vector
`theta=(A1,A2,B0,B1)`. Set

```text
A0 = s*B0 + r*s*B1 - r*A1 - r^2*A2,
A(X) = A0 + A1*X + A2*X^2,
B(X) = B0 + B1*X,
C(X) = X^3 + a*X + b,
N(X) = A(X)^2 - C(X)*B(X)^2.
```

The three selected abscissas and the fixed abscissa `r` of `-T` are roots of
`N`, counted with their explicit multiplicities. Divide `N` successively by
`X-r` and by the three selected linear factors. Every remainder must be zero.
After trimming, the quotient must have degree at most one:

- a nonzero linear quotient supplies its unique residual abscissa;
- a nonzero constant supplies no affine residual point;
- a zero quotient, degree above one, or nonzero synthetic remainder is an
  exceptional failure and is retained.

At a residual abscissa `u`, recover `v=-A(u)/B(u)` when `B(u)` is nonzero. If
`A(u)=B(u)=0`, test both rational curve ordinates. Use an abscissa-indexed
factor-base map, require a fourth distinct label, replay the exact group sum
to `T`, and deduplicate the four indices. No scan over `F_p`, projective
sections, pair-line parameters, or all factor-base points is allowed inside a
triple completion.

Rank-below-three triples are counted and skipped with no post-outcome fallback.
Any missed generic witness therefore invalidates the experiment.

## Literature and repository closure

The closure review retains Semaev's summation-polynomial point-decomposition
baseline, Diem's Riemann--Roch/plane-curve index-calculus framework, Fisher's
elliptic-normal-quintic and covering-map geometry, Protocol 004's complete
target-conditioned `L(5O)` norm scan, Protocol 011/012's pair-line dualization,
and the repository's Prime31 RR5 monic-quartic lane. Web searches for elliptic
index calculus, residual intersections, and elliptic-normal quintic completion
returned the general Semaev/Gaudry/Diem decomposition literature but did not
identify this exact frozen triple/synthetic-division experiment. This is not a
novelty or priority claim: residual intersection and factor-theorem completion
are classical, and generic group triple completion is an explicit control.

## Frozen panel

Reuse exactly the 22 Protocol-012 cells and their order: legacy
`(p,n)=(31,5/10),(61,5/10),(101,5/10)` and OOS
`(41,20/40),(181,20),(241,20/40)`, each with fresh and planted target arms.
Reconstruct factor bases and targets from the retained Protocol-004 custody
code. No target, base, empty cell, exceptional triple, or failed arm may be
replaced.

## Frozen controls

1. **Generic pair-sum:** direct exact witness ground truth and charged pair
   additions/table work.
2. **Generic group triple completion:** enumerate the identical labeled
   triples, calculate the group residual `T-(P_i+P_j+P_k)`, use the same base
   hash, and replay. It must recover the same exact set.
3. **Complete corrected pair-lines:** reconstruct Protocol 012's unique-line
   and line-point-visit counts on every cell; the retained raw result is not
   trusted as an oracle.
4. **Wrong orientation:** repeat residual completion with the complete
   Protocol-011 row `(x-r,x^2-r^2,s-y,r*s-x*y)`, its `A-B*y` recovery rule,
   and fixed root `T`. Report every exact replay to `T`; do not fit or promote
   this arm.
5. **Planted targets:** the candidate and generic triple control must recover
   all 11 planted sources without consulting planted indices during search.

## Measurements

Per cell record all labeled triples, rank-three and dependent triples, unique
sections, norm coefficient additions/multiplications, four synthetic
divisions and remainders, quotient degrees, residual abscissas, denominator
zeros, ordinate branches, base-hash probes, exact replay trials/hits,
duplicates, witness hashes, pair additions, pair-lines, and line-point visits.
Report exact ratios of rank-three triples to pair-line visits and generic pair
additions. Wall time is diagnostic only.

Run twice and require byte identity.

## Independent verification and mutations

A separately structured verifier must enumerate every four-subset ground truth
directly, independently derive both row orientations, recompute the triple
kernel and residual polynomial, check every exact division and recovered
point, rebuild the generic triple and pair-line controls, and recompute the
decision. It must reject mutations to target, corrected row, norm coefficient,
synthetic remainder, residual abscissa, witness hash, line-visit control,
planted replay, and decision.

## Lean obligations

Lean must check the corrected elimination identity; the norm factorization
`A^2-C*B^2=(A+B*y)*(A-B*y)` under `y^2=C`; vanishing of the norm when the
section vanishes; and soundness of a supplied linear residual factor. It does
not formalize the Riemann--Roch divisor bridge, polynomial implementation,
empirical sets, or complexity.

## Frozen decision

Any custody, A/A, exact-set, planted replay, polynomial-division, generic
triple, pair-line reconstruction, independent verification, mutation, or
Lean failure gives `INVALID_EXPERIMENT`.

If every candidate cell equals generic ground truth and every OOS cell uses
strictly fewer rank-three triple completions than corrected pair-line point
visits:

- return `RESIDUAL_QUINTIC_LINE_SCAN_ADVANCE_BUT_TRIPLE_DOMINATED` when every
  nonempty cell has more rank-three triples than generic pair additions;
- otherwise return `RESIDUAL_QUINTIC_COMPONENT_ADVANCE`.

All other valid outcomes return `RESIDUAL_QUINTIC_NO_COMPONENT_ADVANCE`.

## Claim boundary

Even a line-scan advance is only an exact bounded component result. The
candidate enumerates `Theta(B^3)` signed triples and is expected to remain
worse in factor-base exponent than the `Theta(B^2)` generic pair table. It is
not a subquadratic, subexponential, relation-rank, scalar-recovery, or complete
ECDLP algorithm. A successor would need to batch or avoid triple enumeration.
