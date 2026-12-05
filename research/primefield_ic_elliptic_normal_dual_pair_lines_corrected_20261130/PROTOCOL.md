# Protocol 012: sign-paired projective dual pair-line locator

Frozen: 2026-11-30, after preserving Protocol 011 as
`INVALID_EXPERIMENT`, and before implementing or evaluating the corrected
candidate. All claims remain `[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-DUAL-PAIR-LINES-012`

## Question and corrected candidate

For `F(x,y)=A0+A1*x+A2*x^2+(B0+B1*x)*y` and target `T=(r,s)`, four
factor-base points summing to `T` require `F(-T)=0`. Eliminating `A0` gives
the homogeneous point row

```text
H^-_P = (x-r, x^2-r^2, y+s, x*y+r*s).
```

The candidate repeats Protocol 011's complete projective algorithm with this
row: canonicalize every hyperplane, generate every distinct-abscissa pair,
deduplicate their projective intersection lines, enumerate each line's `p+1`
parameters, hash equal parameters, evaluate full incidences, and replay exact
four-point sums. Equal-row rank-one witnesses retain the same fallback.

## Frozen panel and custody

Reuse all 22 Protocol-011 cells, factor bases, targets, planted sources, and
the Protocol-004 target derivation: legacy `(p,n)=(31,5/10),(61,5/10),
(101,5/10)` and OOS `(41,20/40),(181,20),(241,20/40)`, each with fresh and
planted arms. Reuse the same deterministic random projective-row construction
under the new Protocol-012 master seed. No target, fixture, threshold, or
failed case may be replaced.

## Frozen controls

1. **Generic elliptic pair-sum:** exact witness ground truth and charged pair
   additions/table work.
2. **Wrong-orientation control:** run the complete locator with the preserved
   Protocol-011 row
   `(x-r,x^2-r^2,s-y,r*s-x*y)`. It must be reported, not fitted or promoted.
3. **Matched random hyperplanes:** fresh rows plus a planted four-incidence
   arm, preserving point count and distinct-abscissa labels.
4. **Complete section count:** `|P^3(F_p)|=p^3+p^2+p+1`.

The candidate and wrong-orientation control use the same targets, labels,
pair-line code, collision threshold, and exact replay. Only the preregistered
row orientation differs.

## Measurements

Retain the complete Protocol-011 line, bucket, incidence, witness, duplicate,
fallback, pair-sum, section-space, and random-control metrics for the candidate.
For the wrong-orientation control retain its row hash, complete line metrics,
qualifying collisions, recovered exact witness count/hash, and maximum true
witness-row rank. Record exact candidate line-visit ratios to both complete
section enumeration and generic pair additions.

Run twice and require byte identity. Timing is diagnostic only.

## Independent verification and mutations

The verifier must reconstruct ground truth by direct four-subset enumeration,
derive both row orientations independently, rebuild every pair-line and
control, and recompute the decision. It must reject mutations to target,
corrected row, orientation-control row, witness hash, candidate line count,
orientation-control recovery count, random planted recovery, and decision.

## Lean obligations

Lean must check the corrected `F(-T)=0` elimination identity, its contrast with
the Protocol-011 `F(T)=0` identity, projective scaling, and pair-line
parameter soundness. This does not formalize the Riemann--Roch bridge, RREF
implementation, empirical sets, or runtime.

## Frozen decision

Any custody, A/A, exact-set, planted replay, random-control, independent
verification, mutation, or witness-rank failure gives `INVALID_EXPERIMENT`.

If all 22 corrected candidate sets equal generic ground truth and every OOS
candidate uses fewer line-point visits than complete `P^3` enumeration:

- return `DUAL_PAIR_LINE_EXACT_BUT_PAIR_DOMINATED` when every nonempty cell's
  line-point visits exceed its generic pair additions;
- otherwise return `DUAL_PAIR_LINE_COMPONENT_ADVANCE`.

All other valid outcomes return `DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE`.
The wrong-orientation control outcome never changes these thresholds.

## Claim boundary

Even `EXACT_BUT_PAIR_DOMINATED` is only an exact alternative to exhaustive
section enumeration. The algorithm explicitly creates `Theta(B^2)` pairs and
per-line field points; it is not a subquadratic, subexponential, or complete
ECDLP algorithm. A successor must remove pair generation or line-point
enumeration under a separately frozen mechanism.
