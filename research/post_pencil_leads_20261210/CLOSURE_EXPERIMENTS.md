# Closure experiments for the post-pencil leads

All rows are `designed, not run` and `[pcc:unverified]`.  The common contract is
in `README.md`; formulas and sign conventions are in `MATHEMATICS.md`.  `C/R`
uses fully charged candidate/reference costs in the same counted unit and
interval.  The `0.90` threshold is a component preregistration, not a matched-rho
claim.

| Lead | Smallest discriminating native experiment | Positive closure | Negative closure for this protocol | Obstructed closure | Inconclusive closure |
|---|---|---|---|---|---|
| `contact-restriction-gcd` | Restrict planted and random pencils to E; divide known base factors; compute `Disc_x`, repeated-root gcd and exact relations on p=127 and p=8191 before the larger panel | Valid contact roots recover nontrivial exact relations with measured rank and `C/R <= 0.90` against ambient-pencil and Semaev arms on all development sizes and holdout | Valid discriminant roots yield only base-locus/exceptional artifacts or no exact relation inverse; or the inverse works but gives no gain beyond A/A | Residual degree, resultant, gcd, chart handling or memory exceeds the Semaev budget before a complete comparison | Planted contact, base-factor division, covariance or random-null control fails; singular-member census is incomplete |
| `semaev-repeated-root-inverse` | On planted `2P±R±Q=O` and matched nonrelations, compute `Disc_t S_3`, recover the repeated `t` by gcd, resolve signs and compare with a full S3 root solve | Every accepted root gives a checked nontrivial relation; independent yield is retained and `C/R <= 0.90` including discriminant, gcd, signs and misses | Roots recover only `P=±R`, two-torsion or other trivial relations; or full S3 is no slower across the frozen panel | Discriminant/subresultant construction, coefficient growth or sign recovery dominates the full solve | The frozen S3 implementation disagrees with the reference, planted repeated roots are missed, or the corrupted-S3 control passes |
| `dual-tangent-incidence` | Build the exact dual tangent set; query planted tangent targets and near-miss nulls through both the proposed index and a linear scan; run the GGM-simulability screen | Every hit returns `P` with exact `2P+Q=O`; cold setup plus query and recovery gives `C/R <= 0.90` against scan/Semaev on the full panel | No exact-index gain beyond A/A, or relation yield/rank is too low to justify the setup; a constant-overhead GGM simulation separately bars any sub-birthday reading | Index storage, construction or query memory exceeds the explicit scan/Semaev budget | Planted tangent or near-miss control fails, exceptional tangents are unhandled, or the frozen query panel cannot complete |
| `osculating-conic-residual` | Construct planted second-order-contact conics; recover `T`; compare against direct `T=-2P-Q-R_1-R_2` and the same Semaev relation system | Contact order and residual inverse are exact, base hits supply nontrivial independent relations, and `C/R <= 0.90` against both references | The construction merely restates direct residual addition at higher/equal cost, or no useful base-hit/rank yield appears across the panel | Contact linear algebra, degenerate conics, residual root recovery or memory exceeds the reference budget | The planted conic fails contact order, the evaluation matrix rank is not certified, or direct and algebraic residuals disagree |
| `third-order-contact-cubic` | Construct planted third-order-contact cubics using explicit local jets; recover `T`; compare against direct `T=-3P-Q-sum R_i` and the same Semaev system | Contact order and residual inverse are exact, base hits supply nontrivial independent relations, and `C/R <= 0.90` against both references | The global cubic adds no capability beyond direct residual addition or produces no useful base-hit/rank yield | The 8-condition system, jet charts, degenerate cubics or residual recovery dominate the reference | Planted third-order contact fails, rank/nondegeneracy is unresolved, or direct and algebraic residuals disagree |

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
