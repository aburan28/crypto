# Uniform engine source audit

## Result and boundary

The primary Lean development behind the clique/network evaluation engine does
contain genuinely uniform constants.  In particular, its grouping theorem has
one constant for every admitted network and arity input, and its recursion
theorem has one constant depending only on the fixed piece exponent before all
recursion parameters and instances.  This closes the source-location and
quantifier-audit question.

It does **not** by itself prove subexponential prime-field ECDLP.  The audited
theorems evaluate abstract clique/network inputs.  A formal ECDLP result still
needs an adapter that constructs the required network/pieces from the ECDLP
relation problem, verifies all engine hypotheses, proves the uniform size and
node-cost estimates corresponding to paper assumptions (E) and (N), and
composes relation generation, collection, recovery, and verification.

## Primary-source pins

The source is Anthropic's public
[`formal-math`](https://github.com/anthropics/formal-math) repository.  The
`eth` project was introduced at commit
[`16a5ce41304fcdaea4e0be7c132e1c361dc26da5`](https://github.com/anthropics/formal-math/commit/16a5ce41304fcdaea4e0be7c132e1c361dc26da5)
on 2026-10-26.  The current audited repository commit
`db8472ee0fe3ebea21765160a6e3a04f5eaba4c5` has the identical `eth` tree hash
`6215627c537a6acb2f2d307021027e565b9bc111`; therefore the theorem files below
are byte-identical at both revisions.

The exact source hashes are:

| File | SHA-256 |
|---|---|
| `eth/lean-toolchain` | `3aac669c7a910ec2389f4e4f921b605adf6ebf2d1e0c9b9cd0be4d33f3f5db71` |
| `eth/lake-manifest.json` | `cb1a77f35eaedde6b3c4aeb4a81b108c27a59f2ef54b3ed957883241513a905e` |
| `proof/rates/ExplicitCost/GroupingDefs.lean` | `9fd7c9954c9ef0980fc018795ef33caca3ea673241cd9daa655462edf18cf1b9` |
| `proof/rates/ExplicitCost/GroupingLemma.lean` | `bf039ca36d08b226c89350d545ca7a7e2b9e152be342f78c0e9a663944cfb1bf` |
| `proof/rates/CountedRecursion/RecursionDefs.lean` | `4c3b0b0cb8bf18891075f736c6575030c25cae86d9666fd52e98e07be73c2f53` |
| `proof/rates/CountedRecursion/Main.lean` | `a88b6a7b21b428e3942f62efaff49056ad446243ad9ea8ff5f93fd897fbe0294` |

The toolchain is Lean 4.33.1 and the manifest pins Mathlib commit
`0df444a360eaa60ab8c11dca51a86af692955474`.

## Exact quantifier audit

[`GroupingDefs.lean`](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/proof/rates/ExplicitCost/GroupingDefs.lean#L173-L184)
defines `GroupingExplicit` with the shape

```text
exists C1, forall alpha E arg a b K g N P B tau T SE, ...
```

Thus one `C1` precedes the machine, network, arity, and all numeric inputs.
[`GroupingLemma.lean`](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/proof/rates/ExplicitCost/GroupingLemma.lean)
proves the closed theorem

```text
ExplicitCost.groupingExplicit : ExplicitCost.GroupingExplicit
```

[`RecursionDefs.lean`](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/proof/rates/CountedRecursion/RecursionDefs.lean#L548-L557)
defines `RecursionSolves` with the shape

```text
forall c, exists C0, forall rho x0 D Alg, ...
```

So `C0` may depend on the fixed piece exponent `c`, but not on the recursion
level, clique arity, label length, instance, or input tables.
[`Main.lean`](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/proof/rates/CountedRecursion/Main.lean#L92-L96)
proves the closed theorem

```text
ExplicitCost.recursionSolves : ExplicitCost.RecursionSolves
```

This is the uniformity that a growing-arity diagonal needs from the abstract
engine.  It is not yet the paper's ECDLP-specific Proposition 7.2 estimate:
that estimate is a composition step using ECDLP network construction and the
paper assumptions (E) and (N).

## Verification receipts

The introduction commit's GitHub Actions
[`verify (eth)` job](https://github.com/anthropics/formal-math/actions/runs/40442388505/job/121985557508)
succeeded on 2026-10-27.  Its `lake build (no sorry outside the comparator
challenge files)` and comparator steps both passed.  A direct token scan of
the two target proof files finds no `sorry`, `admit`, `axiom`, or
`native_decide`.

A clean local rebuild was requested with:

```text
lake build ExplicitCost.GroupingLemma CountedRecursion.Main
```

Mathlib's binary cache endpoint returned HTTP 403 in this runtime, so the
audit fell back to compiling the pinned dependencies from source.  The build
completed successfully with 4,399 jobs.  A fresh file importing only the two
target modules then reported:

```text
'ExplicitCost.groupingExplicit' depends on axioms:
  [propext, Classical.choice, Quot.sound]
'ExplicitCost.recursionSolves' depends on axioms:
  [propext, Classical.choice, Quot.sound]
```

These are Lean/Mathlib's standard logical axioms; no project-specific axiom
appears in either theorem's kernel dependency set.  The complete command
receipts are also recorded in `VALIDATION.md`.

## Local certificate interface

`lean/UniformEngineCertificate.lean` records the quantifier shape needed by
the ECDLP diagonal:

```text
exists L0, forall m L, L0 <= L -> 2 <= m -> m <= L ->
  cost m L <= 2 ^ exponent m L.
```

It proves that this one-threshold-for-all-arities certificate, eventual
schedule admissibility, and scheduled exponent sublinearity imply the global
all-length `C_k * 2^(L/k)` bound.  The finitely many exceptional lengths are
charged to an explicit finite-prefix sum.  It also specializes the result to
the exact balanced exponent checked in `UniformScheduleBalance.lean`.

The interface is deliberately a consumer theorem.  It neither imports the
external Anthropic project nor asserts that the ECDLP network has already
been connected to `GroupingExplicit` and `RecursionSolves`.

## Checked phase and retry composition

`lean/ECDLPAdapterCost.lean` now formalizes the next consumer layer.  The
certificate has one uniform length threshold and separate binary-exponent
bounds for the engine, relation/linear-algebra, and overhead phases.  Its
`semantic_correct` field has the caller-supplied proposition
`SemanticallyCorrect`; the arithmetic theorem cannot synthesize that proof.

The exact retry bridge invokes `half_density_retry_tail`.  If a fixed-cost
round has a finite fresh-seed success density of at least one half, Lean
retains the geometric-tail `HasSum` statement and proves

```text
(expected trial count) * roundCost <= 2 * roundCost.
```

For phase bounds `cost_i <= 2^e_i`, Lean then proves

```text
2 * (cost_engine + cost_relation + cost_overhead)
  <= 2^(3 + e_engine + e_relation + e_overhead).
```

Two exponent bits absorb the sum of three powers of two and the third absorbs
the retry factor.  Specializing the three exponents to the terms of
`PaperBalancedExponent` and applying the previously checked schedule theorem
gives

```text
SemanticallyCorrect /\
  AlongScheduleSubexponential TwoRetryAdapterCost rate.
```

| Requirement | Lean evidence | Status |
|---|---|---|
| Exact half-density retry/work bridge | `half_density_retry_expected_work` | Verified |
| Three-phase exponent sum | `two_retry_three_phase_bound` | Verified |
| One threshold uniform in admitted arity | `ECDLPAdapterCostCertificate.eventual_uniform_bound` | Verified conditionally on its fields |
| Balanced growing schedule | `balanced_adapter_certificate_implies_subexponential` | Verified conditionally on the adapter certificate |
| Concrete ECDLP network semantics | `concrete_network_semantics_all_arities` | Verified for `edgeCoreFL_real2` |
| Concrete network size and node-expression cost | `concrete_network_size_bounds`, `concrete_node_expression_costs` | Verified |
| Arity-independent long-engine coefficient | `concrete_long_engine_uniform_coefficient` | Verified |
| Complete concrete engine wrapper | `concrete_full_engine_uniform_envelope` | Verified under `UniReq` and `r <= inputLength` |
| Fixed-arity concrete engine rate | `concrete_full_engine_fixed_arity_subexponential` | Verified with quantifiers `forall r, forall k, exists C` |
| Explicit production `UniReq` exponent | `ProductionExplicitExponent`, `productionExplicitExponent_req` | Verified with `16*(edgeFamily r).Zu L+127` |
| Executable unbounded arity schedule | `ProductionGrowingSchedule`, `productionGrowingSchedule_eventually_unbounded` | Verified; bounded search, no choice in the definition |
| Scheduled complete-engine rate | `concrete_full_engine_explicit_growing_arity_subexponential` | Verified for every admitted `engFullH` call on the explicit schedule |
| Schedule-specific adapter composition | `concrete_scheduled_remaining_phases_imply_adapter_subexponential` | Verified with the concrete engine field instantiated |
| Dense `2^(cL/m)` schedule balance | `denseRelationEnvelope_along_schedule` | Verified |
| Polynomial relation residual and overhead absorption | `denseRelationPolynomialEnvelope_along_schedule`, `lengthPolynomialCost_along_schedule` | Verified |
| Concrete sufficient adapter inequalities | `dense_relation_polynomial_overhead_imply_adapter_subexponential` | Verified conditionally on machine-to-envelope, semantic, and seed-independence inputs |
| Remaining operational relation/linear-algebra and schedule-setup/recovery/verification bounds | Pointwise `relationBound` and `overheadBound` inputs | Open |

The latest target build completed 9,701 jobs and the full scoped proof gate
reports `PASS 737 thm 0 trusted`. `#print axioms` reports no dependency for
the unboundedness-to-denominator bridge, `[propext, Quot.sound]` for product
closure, and the standard `[propext, Classical.choice, Quot.sound]` set for
the dense, polynomial, and final adapter theorems. No project-specific axiom
occurs.

## Remaining formal obligations

1. Prove an operation-count inequality from the concrete relation assembly
   and linear-algebra implementation to the checked polynomial-residual
   `2^(cL/m)` envelope.
2. Prove a polynomial operation-count inequality for evaluating the explicit
   bounded-search schedule and value exponent, Howell recovery, and final
   verification.
3. Prove the per-round cost is seed-independent or replace the fixed-cost
   multiplication with a seed-dependent expected-work theorem.
4. Supply the end-to-end semantic correctness theorem and only then
   instantiate the checked consumer as a subexponential prime-field ECDLP
   theorem.

[pcc:unverified]
