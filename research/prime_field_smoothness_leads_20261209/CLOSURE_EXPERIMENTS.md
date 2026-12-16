# Closure experiments for the third lead batch

All rows are unrun proposals.  `C/R` is fully charged candidate cost divided by
matched-reference cost in one counted unit.  The common contract is in
`README.md`; mathematical formulas are in `MATHEMATICS.md`.

| Lead | Discriminating experiment | Positive closure | Negative closure for this protocol | Obstructed closure |
|---|---|---|---|---|
| dual-tangent-selector | Build the tangent selector, combine with the same relation system, and compare with Semaev on planted concurrent and random controls | Selector has useful measured density, exact relations are recovered, and `C/R <= 0.90` with lower degree or cost | Concurrency does not help the desired group relations, or the combined system is no smaller | Projective exceptional handling or the combined solve exceeds the incumbent |
| split-cubic-coefficients | Compare Semaev, direct line enumeration and coefficient compatibility solving; check every split root and relation | Split-line yield and independent rank suffice, and `C/R <= 0.90` including table/recovery costs | Compatibility is equivalent at no lower cost or split yield is inadequate | Line/table enumeration or coefficient recovery dominates |
| higher-order-jets | Compute truncated addition through order three and solve identical relations in affine and jet coordinates | Jet identities are exact on all charts and `C/R <= 0.90` | Jet system is equivalent at no lower cost or selects no useful smooth stratum | Series arithmetic, chart changes or root lifting dominate |
| drat-frat-refutation | Emit DRAT/FRAT proofs for proven absent queries and check independently | Every absence is certified and total production+checking `C/R <= 0.90` against uncertified repeated solving | Proof overhead never pays for itself on the frozen query workload | Proof size/memory/elaboration exceeds the fixed cap |
| maxsat-partial-relations | Relax frozen clauses, harvest near-solutions, repair exactly and compare with all-or-nothing SAT | Repaired witnesses are exact and `C/R <= 0.90` including failed repairs | Near-solutions do not repair more cheaply than fresh SAT | Repair search or false partials dominate |
| groebner-walk | Convert one frozen DRL basis by standard/generic walk and FGLM; compare exact roots | Roots match and `C/R <= 0.90` including DRL work and every cone crossing | Walk is not better than FGLM/direct lex beyond A/A | Cone explosion, coefficient growth or memory prevents conversion |
| witness-slices | Build exact finite-field slices once, transport target membership, and compare with full solves | Slice witnesses recover all target roots and `C/R <= 0.90` cold; amortized result is separate | Slices miss components or give no cheaper exact membership | Slice degree, component tracking or recovery dominates |
| additive-fft-screen | Evaluate a relation predicate on a structured domain using additive FFT and direct evaluation | Values agree exactly and `C/R <= 0.90` including domain/basis construction | No applicable structured domain or no gain beyond A/A | Required extension/basis/domain setup exceeds direct evaluation |
| zeta-subset-tables | Compute subset-conditioned tables by zeta/Möbius transforms and direct enumeration | Tables and witnesses match exactly and `C/R <= 0.90` | Transform semantics do not match group sums or give no gain | Full subset lattice memory or witness recovery dominates |
| lsh-pair-filter | Generate candidate pair collisions by LSH, then exactly verify every candidate | Candidate recall meets the frozen bound and `C/R <= 0.90` including false positives | Recall is inadequate or filtering gives no gain | Hash tables, false positives or exact fallback dominate |
| mus-base-reduction | Extract minimal unsatisfiable subsets on absent queries and reuse only valid reduced constraints | Reduced queries are logically equivalent and `C/R <= 0.90` including MUS extraction | MUS reuse is invalid across targets or gives no gain | MUS extraction/proof checking dominates repeated CDCL |
| carry-interval-propagation | Propagate certified digit/carry intervals before SAT/F4 and compare exact outcomes | Pruning is sound on all controls and `C/R <= 0.90` including propagation | Intervals are too weak or pruning gives no gain | Fixpoint propagation or exact fallback dominates |

## Required outcome fields

For every run record fixture identity, target hash, seed, input domain, tried
and checked relations, independent rank, setup/query/recovery/verification
operations, memory, `C/R`, correctness and verdict.  Leave unmeasured fields
null.  Do not turn a stage ratio into an end-to-end ratio.

## Stop conditions

Stop the current protocol when one closure condition is met and independently
checked.  Do not tune seeds until a threshold passes.  A timeout is censored,
not a nonexistence result.  A positive component outcome proceeds to a fresh
held-out full-pipeline protocol before any stronger comparison.
