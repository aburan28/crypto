# G26 · Hypothesis and checks

Parent [G25](../g25/README.md), commit b0ee8e8. The graph in G25 certifies the whole list using a dense row stream. Can a small sample determine the same tag projection and support an actual point certificate?

**Hypothesis.** At fixed arity m, with U expected anchors, O_m(U poly(b)) isolated raw controls and references suffice with high probability. An incompatible tag vector must spoil an inverse polynomial fraction of controls, even after seeing the pools. The desired charged work is poly_m(b) times U decisions plus U³ field operations.

**Falsifiers.** Check each of the following.

* A few local tuples could carry almost all successful ambient fillings. Count two fillings pinned to the same incident edges, including deletion of the whole boundary.
* Using a fresh tuple representation separately for each test could invalidate the functional equation. Check that simultaneous choices support translating two inputs even when m=3.
* The projection could be spurious when only the anchor columns are used, when one digit placement is retained, or when reference rows are unavailable. Track both shift coordinates and the actual lift.
* An existential search could favor repeated internal extensions or miss rare violated rows after conditioning on the observed rank. Check isolation per distinct visible word, including empty buckets, and an adaptive failure bound.
* The claimed cost fails if the graph, basis, difference table or anchor dictionary is free advice in a tensor entry, if the local bit budget is exceeded, or if the all-output count enters the bill.

**Tests fixed before measuring.** Exhaust small deletion and residual instances, hash buckets and finite functional equations. Use fresh synthetic ordinary curves at the first primes at or above 983 and 1571, coefficient 11, least positive constant with smooth curve of nonanomalous prime order. Use seeds 2600000+p, twelve builds per field and both tag families, recording failures. Test toy incidences and actual point operations only. The catalogue metadata endpoint returned HTTP 503, so count the points locally. The finite sizes cannot emulate the asymptotic graph or the decision time.
