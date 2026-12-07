# The Lean corpus: build order and clean-room rebuild

Date: 2026-12-06 (UTC). Campaign: cuberoot-ECDLP round 2, door 4.

`research/no_concentration_20261204/` holds 44 Lean modules (`*.lean`, excluding the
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
20. SmallProd
21. SmallProdUpper
22. D2Dispatch
23. D4Fibre
24. CoarseFibre
25. RectangleOneSided
26. APInterval
27. MFold
28. D4General
29. D2Prime
30. D2Model
31. D2PrimeModel
32. D4High
33. FewWraps
34. RowCounts
35. D4Block
36. Door4TwoExcess
37. CoverExcept
38. D3Counting
39. BitSplit
40. BitInstance
41. ModelLink
42. DispatchPrice
43. HyperbolaRect
44. SmallProdWraps
```

Clean-room rebuild: the 44 `.lean` files copied into an empty directory `D`,
compiled in the order above with

```
LEAN_BIN="$(lake env which lean)"; LEANP="$(lake env printenv LEAN_PATH)"
LEAN_PATH="$D:$LEANP" "$LEAN_BIN" -R "$D" -o "$D/<M>.olean" "<M>.lean"
```

Result: 44/44 compiled, no errors (Lean v4.28.0, Mathlib `fadcf92bfcfe`).  The
per-module log is `build.log`; the only output is the pre-existing unused-variable
warnings of `Bridge0.lean` and `MartingaleChain.lean`.  The earlier 31-, 37-, 39-,
40-, 41-, 42- and 43-module manifests are superseded by this one.

What this is and is not. It is a consistency check of the committed record:
every module compiles against the others and against Mathlib, in a stated
order, from the repository alone. It is not a review of the theorems — each
module's own `*_audit_checks.lean` and `*_audit.log` record the axiom audit —
and it does not run the audit concatenations (`*_audit.lean` duplicate the
source to keep `#print axioms` in the same module).
