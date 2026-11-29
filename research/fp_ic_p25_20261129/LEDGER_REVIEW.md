# Main-session review of LEDGER.md (2026-11-29)

Reviewer role: the main session, reading the ledger after its author returned it. Everything below is a derivation checkable by hand; no lab number is new. `[pcc:unverified]` applies to every quoted lab figure.

## 1. One error in the master model: the factor-base exponent is free in the saturated regime (K1, K2)

The ledger's law reads

    e(m, gamma) = 2(1+gamma)/(m+1)        for gamma <= 1/m,
    e(m, gamma) = max(1/m + gamma, 2/m)   for gamma >= 1/m,

and derives from the second line the per-attempt budgets for e = 2/5 (m = 5: 1/5, m = 6: 7/30, m = 12: about 0.317) and the statement K2 that "m = 5 beats sqrt(p) iff T << p^(3/10)", calling the breakthrough program's "iff T << p^(1/2)" stale.

The second line fixes beta = 1/m. That is not forced. With B = r^beta, mean yield y = 2^m C(B, m)/r, attempts A = max(1, B/y) and per-attempt cost T = r^gamma, the relation phase costs

    R(beta, gamma) = max( r^gamma,  r^(gamma + 1 - (m-1) beta) )     (A >= 1 enforced)

and LA costs r^(2 beta) (sparse, weight m). Both terms are monotone in beta in opposite directions only through the second branch; once (m-1) beta >= 1 the relation phase is a single attempt's cost r^gamma and no longer falls with beta, while LA keeps rising. So the end-to-end exponent is

    e(m, gamma) = min over beta of max( 2 beta, gamma, gamma + 1 - (m-1) beta ).

Solving: for gamma <= 1/m the optimum is beta = (1+gamma)/(m+1) and e = 2(1+gamma)/(m+1) (the ledger's first line, unchanged). For gamma > 1/m the optimum is still beta = (1+gamma)/(m+1) as long as that beta is at most 1/(m-1) (the point where A reaches 1); beyond it, beta = 1/(m-1) and e = max(2/(m-1), gamma). Nowhere is beta pinned to 1/m.

Consequences (derived):

| m | budget gamma for e = 2/5 (ledger) | budget gamma for e = 2/5 (corrected) | condition to beat rho, e < 1/2 (ledger) | corrected |
|--:|:--|:--|:--|:--|
| 4 | 0 | 0 | gamma < 1/4 | gamma < 1/4 |
| 5 | 1/5 | 1/5 | gamma < 3/10 | **gamma < 1/2** |
| 6 | 7/30 | **2/5** | gamma < 1/3 | **gamma < 3/4, and then e = max(2/5, gamma)** |
| m >= 6 | 2/5 - 1/m | **2/5** | | |

The m = 4 and m = 5 budgets for e = 2/5 are unchanged (the two branches agree at gamma = 1/m). The m = 5 beat-rho condition is gamma < 1/2, not 3/10: take beta just below 1/4, LA below r^(1/2), yield y = 2^5 C(B,5)/r about r^(1/4)/4, attempts A about 4 r^(-1/4) B = 4 (a constant), relation phase 4 T; so any T below r^(1/2) beats rho at m = 5. The breakthrough program's statement stands and K2's correction is withdrawn. For m >= 6 the budget is the flat 2/5 (one or a handful of attempts, each allowed r^(2/5)).

## 2. What the target is, stated once

At e = 2/5 every pipeline with sparse linear algebra sits at beta = 1/5 (B = r^(1/5), LA = B^2 = r^(2/5)), and the whole relation phase must also cost r^(2/5) = B^2 in time and at most B^2 in space. Written as one problem:

    Given a factor base V of size B = r^(1/5) and residuals R = aG + bQ on demand, produce about B relations
    R = sum of m signed points of V, in total time B^2 (space <= B^2).

By m:
- m = 4: each residual decomposes with probability r^(-1/5), so r^(2/5) residuals must be tested at r^(o(1)) each, including a polylog refutation of the r^(2/5) - B failures (the ledger's Route A; the pair-spectrum membership query at theta = 0).
- m = 5: about 4 B residuals, each decomposed in time B (Route B; a 5-SUM over V in time B with space B^2).
- m = 6: about 11 residuals, each decomposed in time B^2 (a 6-SUM over V in time B^2; generic meet-in-the-middle is B^3).
- m >= 8: one residual, B of its decompositions found in time B^2.

Generic k-SUM gives time B^ceil(m/2) with space B^floor(m/2): m = 4 is B^2 per residual (theta = 1, e = 2/3), m = 5 is B^3 per residual, m = 6 is B^3. The gap to the target is a factor B per residual at m = 4, 5, 6 alike. That is the exact size of the missing engine, and it is the same at every m: one factor of B = r^(1/5) per decomposition.

## 3. What this changes in the plan

- K2 is withdrawn; K1's budgets for m >= 6 are replaced by the table above. K3 to K15 stand as written.
- Candidate C7 (cost per row at m = 5 via 1 + 4 over the same table) is still a constant check; the corrected m = 5 condition (gamma < 1/2) says a generic 5-SUM at beta = 1/4 would cost B^3 = r^(3/4) per residual with 4 residuals, e = 3/4: worse than m = 4's 2/3. So m = 5 does not help with generic tables either; the ledger's conclusion is unchanged, only its stated threshold was wrong.
- The owner's requested sub-problems map onto the single engine as follows: "faster relation collection" with the materialised pair spectrum moves constants only (theta stays 1); "Groebner/F4" is the engine only if the solving degree of S_{m+1} on a size-B base is bounded in log r (measured: rising, 6, 7, 7, >= 8 at m = 4); "generalized root finding" is the engine only if small roots of S_{m+1} can be found at size r^(1/5) per variable, against a lattice reach of r^(1/80) at m = 4 (K11). Each of tonight's measurements should report the quantity that names its distance: theta (C4), the slope of D in N (F4), and the recovered root size (lattice), not a wall time alone.
