# X1 result: exponent law under two cost conventions (desk computation, exact rationals)

Run 2026-11-29, `python3 x1_exponent_law.py 2000` (output `run_2000.txt`); A/A at grid 1/4000 in `run_4000.txt` (outcome at the end of this file). No lab data enters; the model is LEDGER.md section 1 with the setup term made explicit. Claim class: exact computation over a stated model; it establishes nothing about any algorithm's existence.

Controls: m = 2, S = B, gamma = 0 gives 0.667 (expect 2/3; the grid value 667/1000 is the 1/2000 discretisation of 2/3); m = 4, S = B, gamma = 0 gives 2/5; m = 3 with a materialised pair table gives 1/2. All three pass.

| m | convention | gamma budget for e = 2/5 | largest gamma with e < 1/2 |
|--:|:--|:--|:--|
| 4 | per attempt | 0 | just under 1/4 |
| 4 | per relation | 0 | just under 1/4 |
| 5 | per attempt | 1/5 | just under 1/2 |
| 5 | per relation | 1/5 | just under 3/10 |
| 6 | per attempt | 2/5 | just under 1/2 |
| 6 | per relation | 7/30 | just under 1/3 |
| 7 | per attempt | 2/5 | just under 1/2 |
| 7 | per relation | 9/35 | just under 5/14 |
| 8 | per attempt | 2/5 | just under 1/2 |
| 8 | per relation | 11/40 | just under 3/8 |

The budget is the same whether the setup is B or B^2 (the pair-spectrum setup equals the LA term at the target). Spot values: (m = 5, gamma = 1/4) gives e = 0.417 at beta = 0.2085 per attempt but e = 0.45 at beta = 1/5 per relation; (m = 6, gamma = 2/5) gives e = 2/5 per attempt and 0.567 per relation; (m = 4, gamma = 1/4) gives e = 1/2 at beta = 1/4 under both.

Decision (fixed wording): the ledger's K1 budgets for m >= 6 and its K2 threshold p^(3/10) at m = 5 hold only under the per-relation convention; under the per-attempt convention (T per attempt returning every decomposition of the residual) the budgets are 0, 1/5, 2/5, 2/5, 2/5 for m = 4..8 and the m = 5 beat-rho condition is gamma < 1/2, as the breakthrough program stated and as LEDGER_REVIEW.md derived. The m = 4 budget (gamma = 0, polylog per attempt including refutation) is convention-free. Which convention applies is a property of the decomposition engine: an engine that enumerates all decompositions of a residual at one cost is charged per attempt; one that finds them one at a time is charged per relation. Neither engine exists at any sublinear rate today.

A/A outcome (grid 1/2000 against 1/4000): the gamma budgets for e = 2/5 agree to within 2.5e-4 (for example 233/1000 against 933/4000, both approximations of 7/30; every other budget is identical). The "largest gamma with e < 1/2" column differs by exactly one grid step (for example 199/400 against 399/800), because that column is computed as the largest grid point with e <= 1/2 - 1/grid; it converges to the stated limits (1/4, 1/2, 3/10, 1/3, 5/14, 3/8). The protocol's 1e-3 agreement holds for the budget columns and for this column up to its grid-defined step; the automated diff in the run log reported "grids differ" for that reason.
