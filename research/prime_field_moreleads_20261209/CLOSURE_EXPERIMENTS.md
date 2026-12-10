# Closure experiments and decision conditions

All rows are proposals, not executed work.  `C` denotes fully charged
candidate cost and `R` matched-reference cost in the same counted unit.  The
common contract and closure vocabulary are in `README.md`.  The `0.90`
threshold is a preregistered component-cost-reduction threshold, not a claim
about Pollard rho.

| Lead | Smallest discriminating experiment | Positive closure | Negative closure for this protocol | Obstructed closure |
|---|---|---|---|---|
| additive-energy-oracle | Census `r_2,r_3`, build a popular-sum oracle, compare exact decompositions with uniform tables | Popular-table hit rate at least 5%, independent-relation yield does not fall, and `C/R <= 0.90` including census/table costs | Hit rate below 1% or any yield gain is erased by rank/coverage loss at all four sizes | Census, table memory or misses exceed the uniform oracle budget |
| incidence-guided-base | Construct collinearity-rich and random bases; census lines, exact relations and matrix rank | At least 10% more independent relations per group addition and `C/R <= 0.90` | Extra collinearities are duplicate/rank-defective or give no cost gain | Finding the structured base costs more than the relations save |
| toric-sparse-resultant | Compute Newton supports and toric elimination matrices; compare exact solution sets with dense Macaulay/F4 | Toric assumptions hold, solutions match, and `C/R <= 0.90` with smaller matrices on the scaling panel | Supports give no smaller matrix, or specialization degeneracies invalidate the construction | Polytope/resultant construction or root recovery dominates dense elimination |
| sparse-fglm | Build multiplication matrices from one frozen DRL basis; run sparse and dense order conversion | Same lex roots and `C/R <= 0.90` including the shared DRL basis and verification | Multiplication matrices are effectively dense or sparse conversion gives no gain | Ideal is not zero-dimensional/shape-compatible, or quotient dimension makes conversion infeasible |
| border-basis | Direct border-basis construction on identical Semaev/factor-base generators | Same solutions and `C/R <= 0.90` against F4/FGLM | Border linear algebra is no smaller or loses required solutions | No suitable finite order ideal, or intermediate dimensions exceed memory |
| compiled-decomposition | Compile one fixed-base decomposition predicate; condition on targets and enumerate exact models | Query cost at most 10% of fresh SAT, break-even within 64 targets, and cold one-target `C/R` is also reported | No amortization by 1024 targets or compiled answers disagree with exact SAT | Compiled nodes/memory exceed the explicit `B^3` relation-enumeration reference or the memory cap |
| survey-propagation | Run frozen message schedules, decimation and exact CDCL completion on planted present/absent systems | `C/R <= 0.90` including messages, failed decimations and CDCL; zero unverified assignments | Paramagnetic/nonconvergent behavior and no gain beyond A/A | Message storage/update cost or required restarts exceed CDCL alone |
| cube-conquer | Lookahead on digit variables, then process every cube with the same CDCL binary | `C/R <= 0.90` in counted solver work and isolated wall, all cubes accounted | Cubing plus all cube calls is not better than CDCL across the panel | Cube count, clause duplication or memory exceeds the fixed cap |
| nullstellensatz-pruning | Search bounded-degree certificates on proven-absent decompositions and verify `sum f_i g_i = 1` | Certificate degree is below the baseline refutation degree and `C/R <= 0.90` including certificate search | Minimum found degree is no lower than ordinary refutation, with the bounded search clearly labelled | Certificates exist but their size/search/verification cost exceeds the baseline |
| holonomic-telescoping | Enumerate target-indexed relation counts, fit bounded-order recurrences, demand a telescoper/certificate and witness recovery | Certified recurrence generalizes to holdout targets and produces checked relations with `C/R <= 0.90` | No certified recurrence within the frozen order/degree budget, or counts give no witnesses | Certificate/witness recovery costs more than re-enumeration |
| spectral-relation-graph | Compute relation-graph spectrum, select edges by spectral rules, measure rank and exact solve cost | Same or greater matrix rank with `C/R <= 0.90`, including spectral setup | Spectral statistics do not predict rank and selected edges give no gain | Eigensolver or densification cost exceeds uniform pair-table construction |
| secant-defect | Form the symmetric tensor, compute Terracini tangent ranks and compare a support-matched null | Persistent defect beyond A/A plus an explicit low-rank relation algorithm with `C/R <= 0.90` | No defect beyond the null, or defect yields no cheaper exact decomposition | Tensor materialization/tangent computation is already super-budget |
| randomized-relation-check | Use Freivalds/Schwartz–Zippel as filters, count fallbacks, then exactly verify every accepted relation and final scalar | `C/R <= 0.90`, measured false acceptance within the preregistered probability bound, zero unverified outputs | Filter overhead/collisions erase the saving | Field/degree forces too many repetitions or extension-field work |
| blocking-set-base | Census line coverage and independent relations for blocking-inspired and random bases | A coverage proof at the tested size and `C/R <= 0.90` with sufficient rank | Required coverage needs near-`p` points, or relations are too dependent | Finite-geometry lower bounds/base construction exceed the index-calculus base budget |
| local-search-semaev | GSAT/WalkSAT with frozen tries/noise, exact verification and CDCL fallback | `C/R <= 0.90` including every failed try and fallback on present and absent systems | Success probability is too low for a gain across the frozen panel | Local minima/restarts or fallback make total cost exceed CDCL |

## Required result table for every executed lead

| curve/fixture | target hash | seed | relations tried | checked relations | independent rank | setup ops | query ops | recovery ops | verification ops | memory bytes | `C/R` | verdict |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|

Leave unmeasured fields null.  Do not convert a stage ratio into an
end-to-end ratio.  For any full-DLP follow-up, add the matched one-target rho
reference and the complete cold interval before making that stronger
comparison.

## Stop rules

Stop a lead's current protocol after its positive, negative or obstructed
condition is met and independently checked.  Do not keep tuning seeds until a
threshold is crossed.  A timeout preserves an inconclusive/censored row and
does not establish nonexistence.  A positive component result proceeds to a fresh
held-out full-pipeline protocol rather than directly to a stronger claim.
