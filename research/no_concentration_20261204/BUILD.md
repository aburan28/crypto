# The Lean corpus: build order and clean-room rebuild

Date: 2026-12-06 (UTC). Campaign: cuberoot-ECDLP round 2, door 4.

`research/no_concentration_20261204/` holds 31 Lean modules (`*.lean`, excluding the
`*_audit_checks.lean` files and the generated `*_audit.lean` concatenations).
Nothing in the directory checked that the committed modules compile together;
this file records that they do, and the order in which they do.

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
19. D2Dispatch
20. D4Fibre
21. CoarseFibre
22. RectangleOneSided
23. APInterval
24. MFold
25. FewWraps
26. RowCounts
27. Door4TwoExcess
28. CoverExcept
29. D3Counting
30. DispatchPrice
31. HyperbolaRect
```

Clean-room rebuild: the 31 `.lean` files copied into an empty directory `D`,
compiled in the order above with

```
LEAN_BIN="$(lake env which lean)"; LEANP="$(lake env printenv LEAN_PATH)"
LEAN_PATH="$D:$LEANP" "$LEAN_BIN" -R "$D" -o "$D/<M>.olean" "<M>.lean"
```

Result: 31/31 compiled, no errors (Lean v4.28.0, Mathlib `fadcf92bfcfe`;
3–5 s per module after the first Mathlib import). The per-module log is
`build.log`.

What this is and is not. It is a consistency check of the committed record:
every module compiles against the others and against Mathlib, in a stated
order, from the repository alone. It is not a review of the theorems — each
module's own `*_audit_checks.lean` and `*_audit.log` record the axiom audit —
and it does not run the audit concatenations (`*_audit.lean` duplicate the
source to keep `#print axioms` in the same module).
