# Protocol 019 Lean instance gate

Applied before the first Lean source edit on 2026-12-10. The installed
`lean-instance-gate` skill was unavailable in this session, so this map follows
the repository's archived canonical skill text at
`research/chained_jacobian_transfers_20261110/current-main-intake-20261116-02/whole-legacy-ledger-fork-preflight/entire-current-main-lean-instance-gate-SKILL.md`.
The lessons brief reported no recorded lessons for this scope.

## Six fields

1. **Structure above.** The generic floor is Mathlib's finite-dimensional
   `LinearMap`/`LinearEquiv` API over a field, with `LinearMap.ker`,
   `LinearMap.range`, `LinearMap.comp`, `Module.finrank`, and coordinate
   function modules. The matrix floor is Mathlib's `Matrix.toLin'`,
   `Matrix.rank`, multiplication, block matrices, determinant units and
   nonsingular inverse. Protocol 018 owns the already checked
   preconditioning and Schur-rank statements in `FractionFreeSchur.lean`.
2. **Theorems used as stated.** The proof chain uses
   `LinearMap.finrank_range_add_finrank_ker`,
   `LinearMap.injective_iff_surjective_of_finrank_eq_finrank`,
   `LinearEquiv.ofBijective`, `Matrix.toLin'_toMatrix'`,
   `LinearMap.toMatrix'_toLin'`, `Matrix.toLin'_mul`,
   `Matrix.rank_add_rank_le_card_of_mul_eq_zero`,
   `LinearIndependent.of_comp`, `Pi.linearIndependent_single_one`,
   `FractionFreeSchur.rank_preconditioned`, and
   `FractionFreeSchur.rank_fromBlocks_eq_pivot_add_schur`. Mathlib has no
   single theorem packaging the graph-of-a-linear-map/kernel-projection
   equivalence, so that missing law is stated once over generic coordinate
   modules in `GraphKernel.lean` and then only instantiated.
3. **Object as an instance.** A chart matrix `[Z; I]` is the matrix of the
   generic graph linear map `x ↦ (Z x, x)`. The chart predicate is composition
   of the system linear map with this graph map being zero. The last-coordinate
   projection is Mathlib's coordinate restriction applied to
   `LinearMap.ker`. The affine pencil, solver output and curve witnesses are
   deliberately not primary proof objects.
4. **Assembly probe.** Before a study Lean file is created, a temporary probe
   supplies an injective graph-to-kernel map, its left-inverse projection, and
   equality of finite dimensions as variables. It type-checks the only
   nontrivial assembly step: equal finite dimension upgrades injectivity to
   surjectivity, hence the projection is bijective and yields
   `LinearEquiv.ofBijective`. A second instantiation uses coordinate function
   modules and the `Fin 4` chart width.
5. **Missing components only.** The generic owner must define the graph map,
   first/last coordinate projections, graph solution predicate, the
   graph-to-kernel restriction, the projection-bijectivity equivalence and
   uniqueness. The study owner must only connect matrices through
   `Matrix.toLin'`, derive the nullity from exact matrix rank, instantiate the
   generic law, reuse Protocol 018 for preconditioning/Schur rank, and close
   the finite-parameter endpoint. No empirical pencil coefficient or solver
   parser is formalized.
6. **Inheritance table.** The complete table follows. A missing entry blocks
   the proof.

## Proof chain

1. The graph map has last component equal to its input, so it is injective.
2. A graph solution restricts the graph map into the system kernel; last
   projection composed with that restriction is the identity.
3. Exact nullity makes the injective graph-to-kernel map surjective by
   `LinearMap.injective_iff_surjective_of_finrank_eq_finrank`.
4. Surjectivity makes graph-to-kernel and last projection mutual inverses, so
   the last projection is bijective.
5. Conversely, invert the bijective last projection, take its first component
   as the graph map, and use membership in the kernel to obtain a solution.
6. Injectivity of last projection makes two graph solutions equal; matrix
   uniqueness follows from injectivity of `Matrix.toLin'`.
7. Matrix rank-nullity converts `rank N = card ι` into exact kernel dimension
   `card κ`; `rank_add_rank_le_card_of_mul_eq_zero` gives the one-sided rank
   bound directly from `N * [Z;I] = 0`.
8. Protocol 018's preconditioning theorem preserves rank. Injectivity of the
   left preconditioner and invertibility of the right preconditioner identify
   the transported right kernels.
9. With invertible leading block `A`, the top graph equation uniquely fixes
   `Z = -A⁻¹B`; the bottom equation is exactly the Schur complement equation.
   Protocol 018 supplies the matching rank identity.
10. The three parameters range over the finite base field, so every subset
    satisfying the field equations, exact-rank premise and graph predicate is
    finite. This endpoint is stronger than needed with respect to the field
    equations and makes no solver-completeness claim.

## Assembly receipt

- Temporary source: `/tmp/protocol019-lean-probe/Probe.lean` (not an evidence
  input and deliberately outside the repository).
- Checked before `GraphKernel.lean` was created with Lean `v4.34.1`, compiler
  commit `5045d0056413266e57c625dcd7c365b10e377c52`, and Mathlib commit
  `d13f23b723b8a846827a245b89c10fc7d3f11612`.
- The probe checked both the generic retraction/equal-finrank assembly and its
  `Fin 4` coordinate instance. It used no changed limits and produced no
  diagnostics.
- The retained implementation is stronger at the matrix boundary: it establishes
  the reusable graph/kernel law, instantiates it through `Matrix.toLin'`, and
  gives an explicit `LinearEquiv` for preconditioned kernels.

## Statement table

| Statement | Kind | Owner | Structure quantified over | Hypotheses |
| --- | --- | --- | --- | --- |
| `graphMap_injective` | law | `GraphKernel.lean` | finite coordinate modules over a field | none beyond instances |
| `graphSolution_iff_kernelLast_bijective` | law | `GraphKernel.lean` | linear map on a sum-coordinate module | exact kernel finrank |
| `graphSolution_unique` | law | `GraphKernel.lean` | same | exact kernel finrank, two solutions |
| `graphMatrix_columns_linearIndependent` | instance obligation | `KernelIncidence.lean` | `Matrix (ι ⊕ κ) κ K` | none beyond instances |
| `rank_le_left_card_of_mul_graph_eq_zero` | endpoint | `KernelIncidence.lean` | rectangular matrices | product with graph matrix is zero |
| `matrixGraphSolution_iff_kernelLast_bijective` | endpoint | `KernelIncidence.lean` | rectangular matrices | exact rank |
| `matrixGraphSolution_unique` | endpoint | `KernelIncidence.lean` | rectangular matrices | exact rank, two solutions |
| `mem_ker_preconditioned_iff` | instance obligation | `KernelIncidence.lean` | square preconditioners and system | left determinant unit |
| `preconditionedKernelEquiv` | instance obligation | `KernelIncidence.lean` | square preconditioners and system | both determinant units |
| `rank_preconditioned` | inherited endpoint | `KernelIncidence.lean` / Protocol 018 | square matrices | both determinant units |
| `exists_matrixGraphSolution_iff_schur_zero` | endpoint | `KernelIncidence.lean` | block matrices | leading determinant unit |
| `existsUnique_matrixGraphSolution_iff_schur_zero` | endpoint | `KernelIncidence.lean` | block matrices | leading determinant unit |
| `graphParameterSolutionSet_finite` | endpoint | `KernelIncidence.lean` | three parameters over a finite field | field equations and exact-rank predicate exposed |

## Inheritance table

| Operation or law used by the report | Inheritance line |
| --- | --- |
| Matrix as a linear map | `Matrix.toLin'`; `Matrix.toLin'_apply'` |
| Linear map as a matrix | `LinearMap.toMatrix'`; `Matrix.toLin'_toMatrix'` |
| Matrix product as composition | `Matrix.toLin'_mul` |
| Matrix rank as range dimension | `Matrix.rank` by definition |
| Rank-nullity | `LinearMap.finrank_range_add_finrank_ker` |
| Equal-dimension injection/surjection | `LinearMap.injective_iff_surjective_of_finrank_eq_finrank` |
| Linear equivalence from bijection | `LinearEquiv.ofBijective` |
| Full graph-column rank | graph-map injectivity plus `LinearMap.finrank_range_of_inj` |
| Column linear independence | map columns by last projection; `LinearIndependent.of_comp` plus `Pi.linearIndependent_single_one` |
| Product-zero rank inequality | `Matrix.rank_add_rank_le_card_of_mul_eq_zero` |
| Invertible left/right rank transport | `FractionFreeSchur.rank_preconditioned` |
| Open Schur-chart rank identity | `FractionFreeSchur.rank_fromBlocks_eq_pivot_add_schur` |
| Kernel transport by the right preconditioner | `Matrix.toLin'_mul`, left-preconditioner injectivity and right-preconditioner linear equivalence |
| Finite parameter locus | `Set.toFinite` on the finite base-field parameter type |

## Upstream candidates and limits

- The generic `GraphKernel` equivalence and uniqueness theorem is an upstream
  candidate for a shared crypto-lean linear-algebra module. This repository
  checkout has no shared crypto-lean package, so it is isolated from the study
  endpoints and imported as its owner rather than copied into each endpoint.
- No composite is opened beyond the one named coordinate definition of the
  graph map. No heartbeat or recursion limit is raised. No `native_decide`,
  custom axiom, `sorry` or `admit` is permitted.
- The proof does not certify the empirical pencil, msolve completeness,
  runtime, resource receipts, witness enumeration or ECDLP complexity.

## Build and axiom audit

- Pinned toolchain: `leanprover/lean4:v4.34.1`.
- Pinned Mathlib: `d13f23b723b8a846827a245b89c10fc7d3f11612`.
- `lake build` completed all 8,931 jobs. Warnings shown during replay belong
  to the unchanged imported Protocol 018 module; the new Protocol 019 modules
  are warning-free.
- `AxiomReport.lean` runs `#print axioms` for every statement in the table and
  the kernel-transport bridge. Every report contains only `propext`,
  `Classical.choice`, and/or `Quot.sound`; there is no `sorryAx`,
  `Lean.ofReduceBool`, compiler-trust axiom, or custom research axiom.
- The staged-source repository proof gate returned `PASS`: 37 theorem
  declarations audited, zero failures, and zero compiler-trusted declarations.
  Its build, explicit-source-build, cache, audit and status logs are retained
  under `lean-proof-gate-20261210/` and bound by that directory's manifest.
