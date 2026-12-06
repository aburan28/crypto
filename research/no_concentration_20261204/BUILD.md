# The Lean corpus: build order and clean-room rebuild

Date: 2026-12-06 (UTC). Campaign: cuberoot-ECDLP round 2, door 4.

`research/no_concentration_20261204/` holds 37 Lean modules (`*.lean`, excluding the
`*_audit_checks.lean` files and the generated `*_audit.lean` concatenations).
This file records the order in which they compile together, and that they do.

The local import graph is acyclic. A topological sort of the `import` lines
(solely local modules; everything else is Mathlib) is:

```
 1. Bridge0
 2. BagSeparator
 3. BridgeSep
 4. Door4Chain
 5. RectangleFibre
 6. Door4FromFibres
 7. Door4Network
 8. Door4Classes
 9. RectangleExcept
10. MpModel
11. MartingaleChain
12. Door4Except
13. MpNets
14. MpSplit
15. MpRect
16. D4Dispatch
17. D3Dispatch
18. D2Fibre
19. D2General
20. D2Dispatch
21. D4Fibre
22. CoarseFibre
23. RectangleOneSided
24. APInterval
25. MFold
26. D4High
27. FewWraps
28. RowCounts
29. D4Block
30. Door4TwoExcess
31. CoverExcept
32. D3Counting
33. ModelLink
34. DispatchPrice
35. D2Model
36. HyperbolaRect
37. D2Prime
```

Clean-room rebuild: the 37 `.lean` files copied into an empty directory `D`,
compiled in the order above with

```
LEAN_BIN="$(lake env which lean)"; LEANP="$(lake env printenv LEAN_PATH)"
LEAN_PATH="$D:$LEANP" "$LEAN_BIN" -R "$D" -o "$D/<M>.olean" "<M>.lean"
```

Result: 37/37 compiled, no errors (Lean v4.28.0, Mathlib `fadcf92bfcfe`).  The
per-module log is `build.log`.  The earlier 31-module manifest (2026-12-06,
before the D2/D4 follow-up files) is superseded by this one.

What this is and is not. It is a consistency check of the committed record:
every module compiles against the others and against Mathlib, in a stated
order, from the repository alone. It is not a review of the theorems — each
module's own `*_audit_checks.lean` and `*_audit.log` record the axiom audit —
and it does not run the audit concatenations (`*_audit.lean` duplicate the
source to keep `#print axioms` in the same module).
