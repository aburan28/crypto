# Production exponent evaluator: family arithmetic

This step implements the original eFam arithmetic used by zT. It does not complete ProductionExplicitExponent = 16*(zT+zC+zP)+127.

## Instance gate and assembly

1. Structure: existing Factoring.Aux.Ex expressions, eval and Bdd; original ECDLP.L65.eOf and edgeFamily.
2. Laws reused: SB.B_add/B_mul/B_div/B_lit/B_var, UCost.Bdd_mono, eval_le_of_Bdd, Nat.div_le_self, and L72.eval_edgeU/eval_edgeW/eval_XpE.
3. Object: eFamFromWidthE composes existing arithmetic nodes. edgeEFamFromWidth instantiates edgeU, edgeW, Scn*XpE3 and scalar registers 5, 6, 12.
4. Assembly: EFamArithmeticProbe and EFamEdgeProbe both passed Lean with standard axioms only; integrated ECDLPFamilyArithmeticCost build passed 9731 jobs.
5. Missing components: concrete numeric envelopes for these inputs, remaining zT/zP assembly, full production exponent, bounded schedule execution and charged program construction.
6. Inheritance: generic evaluation follows Ex.eval; generic bound follows arithmetic constructors; source refinement rewrites the generic evaluator and uses definitional equality with eOf; family evaluation uses the existing edge expression laws and source definitions.

The generic arithmetic laws are upstream candidates for the shared Ex owner. The source refinement and concrete family evaluation are instance obligations. The one evaluator law opens eFamFromWidthE; later proofs use that law.

The arithmetic proof sets P=u/g+w and D=2g/k. If all six components satisfy Bdd R, then P and D are at most 2R, P*D at most 4R^2, and width*k at most R^2. Their sum is at most 3R+5R^2, hence 8*(R+1)^2. Nat division includes zero divisors; no positivity premise is silently assumed.

## Fidelity and validation

| Claim | Declaration | Scope | Receipt |
| --- | --- | --- | --- |
| Expression evaluates to source arithmetic | eval_eFamFromWidthE | Arbitrary six expressions | Standalone Lean EXIT0 |
| Intermediate values have quadratic envelope | eFamFromWidthE_bdd | Requires six Bdd R component contracts | Standalone Lean EXIT0 |
| Arithmetic agrees with original eOf | eval_eFamFromWidthE_eOf | Requires exact loaded top width | Standalone Lean EXIT0 |
| Expression computes original family eFam | eval_edgeEFamFromWidth | Registers 5/6/11/12 must hold K/g/scale/top width | Standalone Lean EXIT0 and focused build |

Lean v4.35.0; Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2.
Axioms printed: propext, Classical.choice, Quot.sound only; no proof-limit changes.
The new module has not yet received its final full-project audit. The predecessor setup/caller audit passed 2287 theorems, with five named additions and no removals; it does not cover this module.

Construction time, complete collector semantics, seed-independent round costs and end-to-end subexponential complexity remain open. No benchmark or breakthrough claim follows from these arithmetic laws.
