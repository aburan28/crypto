# Locating the budget-two transition after #8283

The two-term prediction of #8281 crosses 2 around ε=.00551.
The prediction alone gives neither a witness nor an exclusion.

For the lower endpoint take the linearized 20-cell primal solution
of #8281, correct the tight constraint residuals by Newton at
ε=.0054, normalize with rational arithmetic and check every row,
label and circle directly at 2. Check the relative chart masses
against the exact root box before interpreting feasibility.

For exclusion the slack between .0056 and the prediction is
only about .00003 in budget. Use the freedom to price each y_i
as an independent marginal, with direct upward coefficient
π_j + λ_i + L_w. At fixed y the denominator factors A and N
are known. Thus the dual includes Σ λ_i y_i. Optimize λ together
with the other responses to capture curvature in y even at ε=0.
For y far from the root use separately chosen prices on subregions
of the simplex, keeping the 15 polarized tests per subsimplex.
For near y use a Taylor matrix on the five mass coordinates,
four cross totals and ε with one-sided control of the ε term.
A successful bound has to cover the full interval to .01.
