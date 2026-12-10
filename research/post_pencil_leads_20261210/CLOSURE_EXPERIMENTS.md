# Closure experiments for the post-pencil leads

All rows are `designed, not run` and `[pcc:unverified]`.  The common contract is
in `README.md`; formulas and sign conventions are in `MATHEMATICS.md`.  `C/R`
uses fully charged candidate/reference costs in the same counted unit and
interval.  The `0.90` threshold is a component preregistration, not a matched-rho
claim.

| Lead | Smallest discriminating native experiment | Positive closure | Negative closure for this protocol | Obstructed closure | Inconclusive closure |
|---|---|---|---|---|---|
| `contact-restriction-gcd` | Restrict planted and random pencils to E; divide known base factors; compute `Disc_x`, factor the repeated-root gcd, recover y/sign and local multiplicity; compare against direct enumeration of `2P+sum P_i+Q=O`, the ambient-pencil diagnostic and Semaev | Valid contact roots recover nontrivial exact relations with certified residual divisors and measured rank, and `C/R <= 0.90` against direct enumeration and Semaev on all development sizes and holdout | Valid discriminant roots yield only x-collisions, base-locus/exceptional artifacts or no certified relation inverse; or the inverse works but gives no gain beyond A/A | Residual degree, resultant, gcd factorization, y/sign recovery, local multiplicity certification or memory exceeds the reference budget | Planted contact, base-factor division, covariance or random-null control fails; singular-member or residual-divisor census is incomplete |
| `dual-tangent-incidence` | Build the exact dual tangent set; query planted tangent targets and near-miss nulls through the proposed index, a linear scan and direct `-2P` table; run the GGM-simulability screen | Every hit returns `P` with exact `2P+Q=O`; cold setup plus query and recovery gives `C/R <= 0.90` against the direct table, scan and Semaev on the full panel | No exact-index gain beyond A/A, or relation yield/rank is too low to justify setup; a constant-overhead GGM simulation separately bars any sub-birthday reading | Index/table storage, construction, query or recovery memory exceeds the explicit reference budget | Planted tangent or near-miss control fails, exceptional tangents are unhandled, or the frozen query panel cannot complete |
| `osculating-conic-residual` | Construct planted second-order-contact conics; recover `T`; compare against direct `T=-2P-Q-R_1-R_2` and the same Semaev relation system | Contact order and residual inverse are exact, base hits supply nontrivial independent relations, and `C/R <= 0.90` against both references | The construction merely restates direct residual addition at higher/equal cost, or no useful base-hit/rank yield appears across the panel | Contact linear algebra, degenerate conics, residual root recovery or memory exceeds the reference budget | The planted conic fails contact order, the evaluation matrix rank is not certified, or direct and algebraic residuals disagree |
| `third-order-contact-cubic` | Construct planted third-order-contact cubics with a certified independent off-E condition; recover `T`; compare against direct `T=-3P-Q-sum R_i` and the same Semaev system | Rank-nine normalization, contact order and residual inverse are exact, base hits supply nontrivial independent relations, and `C/R <= 0.90` against both references | The normalized global cubic adds no capability beyond direct residual addition or produces no useful base-hit/rank yield; omitting the off-E condition reduces to the excluded ninth-point pencil and is not accepted | The nine-condition system, jet charts, degenerate cubics or residual recovery dominate the reference | Planted third-order contact fails, the off-E/rank-nine condition is unresolved, or direct and algebraic residuals disagree |

## Required result table for every execution

| case | target hash | seed | planted/null trials | valid contact roots | candidates | exact nontrivial relations | independent rank | setup ops | query/recovery ops | verification ops | memory bytes | `C/R` | verdict |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| | | | | | | | | | | | | | |

Leave unmeasured fields null.  Preserve failed trials and timeouts.  Do not
combine field, group and native-table counters into an uncalibrated total.  A
stage ratio never becomes an end-to-end ratio without a fresh full-pipeline run.

## Stop rules

Stop the current protocol after a positive, negative or obstructed condition is
met and checked.  Do not tune seeds until a threshold is crossed.  A timeout is
inconclusive/censored, not nonexistence.  A positive component outcome proceeds
to a fresh held-out full-pipeline protocol rather than directly to an ECDLP or
matched-rho claim.
