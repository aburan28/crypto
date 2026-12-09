# Shared-pencil recovery and geometric witness checking

This follows the single-pencil recovery study in
[PR #7295](https://github.com/isogeny-labs/crypto/pull/7295) and uses its eight
archived toy groups from [PR #6960](https://github.com/isogeny-labs/crypto/pull/6960).

## Shared relations

Take the first archived mark as generator and choose five of the other seven
archived marks, for 21 pencils with shared auxiliary logarithms. A row from
one pencil is embedded in the same seven-auxiliary-variable space as a row
from any other. For each target, admission requires nine distinct base
points and no collinear triple. Coordinate-only replay checked admission
against the scalar oracle and recovered the same targets at each prefix
of 1, 3, 7 or 21 pencils.

On the two largest groups the full collection determined 2,105 of 8,164
and 2,462 of 8,144 admissible scalars. A union of the independently solved
pencils covered 14 and 12, respectively. The remaining recoveries depend on
combining rows across pencils. Every recovered scalar was checked against
the toy reference.

Across all eight groups, the coordinate-only evaluator deduplicated
559,440 class occurrences to 99,212 equations. It retained 75,350 to
75,378 equations per group and used 415,004 to 415,318 setup additions.
Caching partial sums split the eight marks into two groups of four
and lowered that count to 101,209–101,432 additions with unchanged
recovery. These are point-operation counts. They exclude class enumeration
and dictionary overhead.

The lookup can use opaque group labels, since it only needs target-dependent
group operations and equality. Surface geometry supplies the coefficient
list. If setup contributes s target-independent group handles and a query
produces t handles including Q, a random-label model without an informative
collision gives at most st + t(t−1)/2 informative pair comparisons. Each
comparison of distinct affine forms in the unknown scalar determines at
most one candidate value. The usual generic argument therefore gives
a square-root bound on total handles at constant success probability for a
uniform scalar when setup is charged to the instance. It leaves a
coordinate-dependent selection mechanism outside its scope.
[Shoup's generic-group analysis](https://www.shoup.net/papers/dlbounds1.pdf)

## Tangent-cone check

The checked-in prototype is in [tangent_witness](tangent_witness/README.md).
It tests a supplied class directly from the fixed points, target and
residual coordinates. Both interpolation modes classified all 768 paired
cases correctly. There were 384 vanishing and 384 nonvanishing cases.
Both modes rejected a fixture with its expected bit flipped.

| Mode | Taylor cells | Fixed elimination updates | Projection and lift updates | Online elimination updates |
| --- | ---: | ---: | ---: | ---: |
| Full | 157,184 | 0 | 0 | 1,266,936 |
| Cached | 78,512 | 176,209 | 225,924 | 76,770 |

The cached mode built 192 fixed systems and projected moving constraints
to widths 2–10. The sum of the three update counters fell from 1,266,936
to 478,903 for this repeated panel. It excludes pivot scaling, Taylor
arithmetic, inverse table setup and parsing. The direct point-sum control
used 6,144 nontrivial additions on the same panel, excluding the residual
computation. That counter has different units. There is no timing
comparison between the two predicate implementations.

The panel supplies the classes. The remaining research question is whether
geometry can select new target-bearing classes from coordinates at a cost
low enough to change end-to-end recovery.
