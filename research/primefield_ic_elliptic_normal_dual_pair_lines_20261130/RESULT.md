# Protocol 011 result: frozen target-sign invalidation

Decision: **`INVALID_EXPERIMENT`**. All claims remain
`[pcc:unverified]`.

## Exact outcome

The frozen projective pair-line implementation was internally deterministic
and its incidence engine worked on the synthetic controls, but the candidate
hyperplanes used the wrong target sign. Across 22 cells, the generic pair-sum
control contained 2,390 exact witnesses. The candidate produced exactly 2,390
qualifying four-abscissa parameter collisions yet recovered zero exact
target-summing witnesses. Every one of the 20 nonempty cells had witness-row
rank four under the frozen row formula; only the two empty cells agreed
vacuously.

The cause is explicit. Four base points summing to `T` require a section
vanishing at `-T`. Protocol 011 instead eliminated the section coefficient at
`T`, using

```text
(x-r, x^2-r^2, s-y, s*r-x*y).
```

The predecessor's correct `F(-T)=0` row for `F=A+B*y` is

```text
(x-r, x^2-r^2, y+s, x*y+r*s).
```

The frozen output is not rewritten. A corrected-sign successor must be
separately preregistered and must retain the Protocol-011 row as a negative
orientation control.

## Controls and costs

- Both 45,667-byte producer outputs were byte-identical at SHA-256
  `02e0b5ee12ee8fb20d329e52886f4dc3809f54a4fad40468ed4559c4425bfecf`.
- The independent verifier reconstructed all 22 cells and rejected all eight
  frozen mutations.
- All 11 planted random-hyperplane controls recovered their hidden projective
  parameter with four incident rows.
- Candidate enumeration visited 606,456 projective line points after 4,508
  generic distinct-abscissa pairs, a counted ratio of about 134.53 line visits
  per generic pair addition.
- Although every OOS line-visit count was below complete `P^3(F_p)`
  enumeration and the median OOS ratio was `210/16381`, those cost observations
  cannot qualify an invalid locator.

## Lean boundary

Lean kernel-checked the algebra stated by the frozen, incorrectly oriented
formula, projective rescaling, and pair-line soundness with no `sorryAx`.
That is useful evidence that the implementation matched its specification;
it does not make the specification's target orientation correct. This is the
intended distinction between a formalized identity and an end-to-end theorem.

## Claim boundary

Protocol 011 establishes no valid decomposition component, ECDLP algorithm,
runtime improvement, or asymptotic claim. The exact invalidation is retained
as a negative control and a proof obligation for the corrected successor.
