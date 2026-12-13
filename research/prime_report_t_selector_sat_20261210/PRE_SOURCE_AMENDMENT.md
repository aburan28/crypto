# Pre-source exact-addition amendment

Frozen 2026-12-10 after the protocol commit and before candidate source,
formula generation or solver execution. This amendment has precedence over
the RCB wording in the original protocol commit.

The intended F8191/E40 control has group order 8024 and therefore rational
2-torsion. The repository's complete-RCB lane had already shown that its pinned
formula assumptions require excluding the corresponding rational 2-torsion
fixtures. Reusing that formula here would make the canonical predicate invalid
on the very held-out curve under test.

Replace the RCB addition by the exact homogeneous secant/tangent construction
for two finite public-list points `(x1,y1)` and `(x2,y2)`:

```text
same_x = (x1 == x2)
cancel = same_x && (y1 + y2 == 0)
n = if same_x then 3*x1^2 + a else y2-y1
d = if same_x then 2*y1       else x2-x1
Z = d^2
X = n^2 - (x1+x2)*Z
```

For noncancelling curve points, `X/Z` is exactly the abscissa of their sum.
Cancellation and 2-torsion doubling are rejected by `cancel`; all accepted
branches have `Z != 0`. Feed `(X,Z)` to the already frozen homogenized Dickson
recurrence. This uses no inverse and introduces no semantic state.

All list fixtures, prefix/holdout splits, solver families, resource limits,
final-UNSAT rule, forbidden counters and promotion gates are unchanged. Fixed
mutations now change the tangent numerator coefficient or cancellation branch
instead of an RCB `b3` constant. `[pcc:unverified]`

