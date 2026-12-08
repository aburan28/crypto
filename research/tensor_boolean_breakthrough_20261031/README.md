# Tensor–Boolean breakthrough experiments

Date: 2026-10-31
Status: experiment design complete; E0 core implemented; no affected measurements taken
Repository baseline: `e3741fd5bbcc1f52a86be609587e7cf4ceeef566`

## Finite coordinate-input control (2026-12-01)

The deterministic control in `end_to_end_control.rs` and
`decomposition_control.rs` runs on `y² = x³ + 2x + 2` over F17 with
`P = (5,1)`. The solver receives target coordinates; the evaluator keeps the
expected scalar outside that interface and checks all 18 nonzero targets.

With Rust, the pinned Lean toolchain and this package's dependencies installed:

```bash
export PATH="$HOME/.cargo/bin:$HOME/.elan/bin:$PATH"
research/tensor_boolean_breakthrough_20261031/run_end_to_end_control.sh /absolute/path/to/new-evidence
```

The runner refuses an existing output directory. It runs native controls,
freezes and hashes the producer before execution, generates every round's
transcript and partial cost ledger, builds the Lean checker, replays the
transcript with adversarial controls, reports theorem axioms, and checks input
hashes again. Dependency commits/status/patches are retained because local
Lean overlays must not be mistaken for pristine dependency pins. The output
is evidence for this checkout, not a hermetic build recipe. Review
`axioms.log`; the current endpoints use `propext`, `Classical.choice` and
`Quot.sound` only. No performance experiment is run.

The checked control contains 48 rounds, 24,576 oracle draws, 672 selected
rows, 29 singularity certificates, 19 inverse/kernel certificates and 18
final scalar certificates, including one unsuccessful Howell recovery.

| Obligation | Evidence and scope |
|---|---|
| Coordinate-input end-to-end execution | Native pipeline generates relations, eliminates matrices, recovers scalars and independently checks the final point for every nonzero toy target. |
| Accepted-output semantics | `lean/MachineCollectorReplay.lean`: `checkTranscriptScalars_sound` covers every coordinate/scalar triple returned by the pure checker for arbitrary raw transcript text. It uses actual row, matrix and recovery checks; expected target scalars are not inputs. |
| Concrete curve and algebra | `MachineToyCurve.group_torsion`, matrix inverse/null certificates and `MachineMatrixCertificate.recoveryCheck_sound` discharge the finite curve/recovery preconditions. Protocol and corruption controls exercise rejection paths. This does not assert checker completeness or universal Rust-to-Lean refinement. |
| Setup, failure, retry and recovery accounting | Native phase sums reconcile the instrumented arithmetic, tag, search, logical storage and certificate-check counters on success and unsuccessful prefixes. Composite calls overlap primitive counts. This is not a single additive runtime total. |
| General bounds | Still open: complete control/indexing/bit costs, allocator and physical-runtime costs, generic relation-oracle scaling, and seed-independent retry bounds. The stream is deterministic, and the upstream large-order premise `8B ≤ N` fails here (`40 > 19`). |

The toy control supplies finite execution and accepted-output soundness. It
does not supply a subexponential ECDLP result. Earlier research sections below
retain their own hypotheses and experimental scope.

## Scheduled coverage draw count (2026-12-01)

`ScheduledCoverageCost.canonical_coverage_draws_subexponential` bounds the
**number of draws**, including the arity-dependent coverage loss. For every
fixed slack `s` and every `k >= 1`, there is a constant `C` such that, for all
`L` and all `p <= 2^L`, with `r = ProductionGrowingSchedule L`,

```
12 * D(r) * (2 * min { b : p <= b^(r+1) } + s) <= C * 2^(L/k),
D(r) = 48 * 4^(r+1) * zmodCanonicalEnergyLinearConstant r.
```

This is the exact natural-number allowance in
`MachinePrimeCoverage.zmodCanonical_oneTwelfth_machine_coverage_and_draws`.
It does not assume the growing density factor is constant. The bound on this
numeric allowance is uniform in `p`; using it as a successful collector still
requires the coverage theorem's curve, factor-base, field-size and endpoint
premises. That coverage theorem currently specializes to the indicated
nonzero j=0 model, not arbitrary prime-field curves.

Proof chain: schedule admission and the concrete engine requirement give
`20532*(r+1)*Xs(L)^3 <= Z <= L` when `r > 0`. Together with
`L <= 4*Xs(L)^4`, this gives `r <= Xs(L)` (the zero case is immediate).
The existing coverage envelope gives
`12D(r) <= 2^(4*(r+2)*(r+12)+4) <= 2^Z`, so the checked engine envelope
absorbs the entire density multiplier. The least covering root is at most
`2^(L/(r+1)+1)`. The existing dense-relation bound handles positive scheduled
arity; eventual unboundedness confines zero arity to a finite prefix. The
existing product closure then bounds the full allowance.

The remaining machine obligation is to charge executing every draw, prefix
search, retained-row operation and matrix operation against one common input
length. `L` in the engine is an encoded input length; this result alone does
not align that length across prefix calls or price schedule/value-bound
construction. It supplies no new complete ECDLP runtime or retry theorem.

### Proof map and instance inheritance

The owning predicate is the existing `AlongScheduleSubexponential` on natural
cost families. The new object is the concrete coverage allowance above.
`alongScheduleSubexponential_mul` is used unchanged to compose its density and
row-demand factors; no new asymptotic closure law or curve structure is added.
The instance-specific missing facts are the scheduled arity/scale comparison,
absorption of the concrete density factor, and the root-demand bound. The
assembly probe is the checked `canonical_draw_budget_along_schedule`, with an
arbitrary demand satisfying the existing predicate. Its concrete consumer is
`canonical_draw_budget_envelope_along_schedule`.

| Component / declaration | Kind and inherited source | Extra assumptions |
| --- | --- | --- |
| `production_schedule_le_network_scale` | Instance: schedule admission, `concrete_uniReq_exponent_lower_bound`, `Xs_n_le` | None |
| `canonical_draw_multiplier_binary_bound` | Instance: `canonical_coverage_denominator_le_envelope`, natural power laws | None |
| `canonical_draw_multiplier_le_engine_value` | Instance: preceding bounds | None |
| `canonical_draw_multiplier_along_schedule` | Endpoint: `concreteExplicitEngineCost_along_schedule`, envelope domination | None |
| `minimal_covering_root_binary_bound` | Assembly: Mathlib `csInf_le'`, `Nat.mod_add_div`, power monotonicity | `p <= 2^L` |
| `covering_root_envelope_along_schedule` | Instance: `denseRelationEnvelope_along_schedule`, eventual unboundedness | None |
| `canonical_coverage_draws_subexponential` | Endpoint: product closure and covering-root comparison | Fixed slack; `k >= 1`; `p <= 2^L` |

`CanonicalDrawMultiplier` assembles the source denominator by multiplication;
`CanonicalDrawBudgetEnvelope` multiplies it by the explicit root-demand bound.
Only `engine_value_le_full_envelope` opens the engine envelope: the existing
lemma bounds it above by a polynomial, while this consumer needs the opposite
comparison with its input value. The new lemma reads the existing positive
polynomial summand. The root comparison is a direct `csInf_le'` application,
not a new root algorithm. The pinned `ECDLP.L92.sInf_le_pow` has the related
`Nat.size p` bound; this comparison retains the explicit `p <= 2^L` boundary.

| Reported claim | Formal endpoint and fidelity | Validation |
| --- | --- | --- |
| Exact canonical draw allowance is subexponential along the production schedule, for fixed slack and `p <= 2^L` | `canonical_coverage_draws_subexponential`; same quantifiers; count only, no runtime implication | `lake build ScheduledCoverageCost`: 9,702 jobs; four endpoint axiom audits use only `propext`, `Classical.choice`, `Quot.sound` |

Toolchain: Lean 4.35.0; mathlib base
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`, with the existing recorded local
dependency overlays. The complete project proof gate passes: 1,841 audited theorem declarations,
zero trusted native proofs. The auditor partitions colliding executable-module
imports into isolated, collision-free batches; all tracked modules remain in
scope. No new limits, trusted native evaluation or axioms are introduced.

### Coverage threshold and fixed-arity prefix lengths (2026-12-01)

The same module now discharges the canonical coverage theorem's `rootLarge`
premise along the production schedule. There is an `N` such that for every
`p` with `N <= Nat.size p`, every `T` satisfying
`p <= T^(ProductionGrowingSchedule (Nat.size p)+1)` exceeds the exact
canonical root threshold. This endpoint does not assume the threshold it
proves. [pcc:unverified] It does not discharge the other curve, interval, arity or factor-base
premises of `zmodCanonical_oneTwelfth_machine_coverage_and_draws`.

The threshold envelope raised to `r+1` is at most `2^Z`: use
`1024(r+2) <= 2^(r+12)`, `r <= Xs(L)`, and
`6(r+12)(r+2)(r+1) <= 234(r+1)Xs(L)^3 <= Z`.
For `L >= 4809` and positive scheduled arity, admission gives
`Z <= L/4809 < L/800`. Mathlib's `Nat.lt_size` supplies the field bound
when `L = Nat.size p`; eventual schedule growth removes the positive-arity
premise after a fixed threshold.

For the same fixed arity chosen from the field bit length, every `Good`
prefix query has encoded length in `[Nat.size p, 10*Nat.size p]`, provided
`Nat.size p >= 4`. This is an application of the pinned
`ECDLP.L92.len_red_ub`. It identifies the runtime interface still needed:
one engine arity must admit all lengths in that interval. Selecting a fresh
arity from each prefix's length would change the relation problem.

| Statement | Kind / inherited theorem | Formal scope |
| --- | --- | --- |
| `scheduled_canonical_threshold_power_bound` | Instance inequality using existing scale/exponent bounds and natural power monotonicity | All `L`; numerical threshold only |
| `scheduled_canonical_field_large` | Instance: schedule admission at index zero | `L >= 4809`, positive arity, `2^(L/800) <= p` |
| `scheduled_canonical_root_large` | Endpoint: `canonical_root_threshold_le_of_field_large` unchanged | Same premises and `p <= T^(r+1)` |
| `scheduled_canonical_field_large_of_bitlength` | Endpoint: `Nat.lt_size` | Large bit length and positive scheduled arity |
| `scheduled_canonical_root_large_eventually` | Endpoint: existing eventual schedule growth and root-threshold implication | Eventual field bit length; covering-root premise only |
| `scheduled_prefix_length_window` | Endpoint: `ECDLP.L92.len_red_ub`, existing schedule upper bound | `Good` query, bit length at least four; no runtime claim |

These are instances of natural-number order/power laws and existing coverage
and encoding contracts; no general asymptotic law or curve model is added.
The assembly probe is `/workspace/scratch/threshold-probe.lean`. Only the
admission lemma opens `ProductionStageAdmissible` to extract its index-zero
clause, and only the prefix-window lemma opens `redInp`/`EdgeInp.len` to read
the field-length summand. No limit or trusted-native changes are used.
Validation: integrated build passes 9,702 jobs; the complete gate passes
1,847 theorem declarations with zero trusted native proofs. All six endpoint
axiom outputs use only `propext`, `Classical.choice` and `Quot.sound`.
Receipts: `/workspace/scratch/threshold-proof-gate` and
`/workspace/scratch/threshold-axioms.log`, code commit `fc3e05a945`.

### One arity across prefix queries (2026-12-01)

`UniformPrefixSchedule` chooses one arity from field bit length `n` by checking
production admission at every length in `[n,10n]`. A positive admitted stage
also satisfies `T1(r) <= n`; stage zero is retained for totality on small
inputs. Every fixed stage is eventually admitted, so the resulting computable
`PrefixGrowingSchedule` grows without bound.

`prefix_long_engine_runtime` proves [pcc:unverified]: for every `k >= 1`, there is one `C`
such that, for every input `x` and prefix `tau`, with `n = Nat.size x.1`,
`n >= 4`, `n >= T1(0)`, and `r = PrefixGrowingSchedule n`, a `Good (r+1)`
query started in `FrameIn'` executes the direct `engCmd r` in at most
`C * 2^(n/k)` source steps. The arity is fixed across all prefixes of that
input. The coefficient is independent of the input, prefix and frame state.

This command omits `engFullH`'s arity-dependent short-input decision tree.
The source definition `L92_LookOk.lookCmd` embeds a tree whose run theorem
charges the visited path, not constructing the table. The new threshold guard
makes the long-engine theorem applicable directly. It does not prove a cost [pcc:unverified]
bound for constructing the remaining command syntax or computing the outer
schedule, and it does not claim an executable complete ECDLP implementation.
Bit simulation, collection, matrix work,
semantic composition and complete-round charging remain separate obligations.

| Declaration | Instance / inherited theorem | Extra premises or scope |
| --- | --- | --- |
| `PrefixStageAdmissible`, `PrefixGrowingSchedule` | Finite Boolean admission, `Nat.findGreatest` | Computable definition; evaluation cost not proved |
| `prefixGrowingSchedule_admissible_at` | Existing production admission over the finite interval | `n <= L <= 10n` |
| `prefixGrowingSchedule_long` | New guard read from the admission predicate | `T1(0) <= n` |
| `prefixGrowingSchedule_eventually_unbounded` | `productionExplicitExponent_eventually_unit`, `Nat.le_findGreatest` | No asymptotic premise added |
| `prefix_engine_envelope_uniform` | Existing polynomial envelope and `Factoring.Aux.pow_absorb`; finite sums cover small inputs | Uniform over the full prefix-length interval |
| `prefix_long_engine_runtime` | `L92.len_red_ub`, `concrete_long_engine_uniform_coefficient`, preceding envelope | `Good`, `FrameIn'`, `n >= 4`, `n >= T1(0)`; source execution cost only |

The owning structures are the existing natural-valued engine envelope,
production-admission predicate and command semantics. The new instance is the
window schedule. Generic power, division and finite-sum laws are reused as
stated; no new asymptotic closure law or curve representation is introduced.
Only the admission facts open the new predicate; the runtime endpoint opens
`redInp`/`EdgeInp.len` to read their field-length summand. The assembly probe
`/workspace/scratch/prefix-window-probe.lean` passes at default proof limits.
Integrated build passes 9,703 jobs; all seven new theorem axiom outputs use
only `propext`, `Classical.choice` and `Quot.sound`. Receipts:
`/workspace/scratch/prefix-window-build.log` and
`/workspace/scratch/prefix-window-axioms.log`. The complete gate passes 1,855 declarations with zero trusted native
proofs, recorded in `/workspace/scratch/prefix-window-proof-gate` against
frozen code commit `0ae3000800`. The earlier 1,847-declaration receipt
predates this module. Lean 4.35.0 and dependency overlays are
unchanged; no new proof-limit or trusted-native settings are used.

### Coverage and query semantics on the prefix schedule (2026-12-01)

`PrefixCoverageCost` transfers the canonical numeric draw allowance and
`rootLarge` threshold to `PrefixGrowingSchedule`. It also specializes the
existing direct-engine value theorem at that schedule. The combined query
endpoint gives, for each `k >= 1`, constants `N,C` independent of the input,
prefix and frame: above field bit length `N`, a `Good` query in `FrameIn'`
returns `0` exactly when `Zc > 0`, and costs at most `C * 2^(n/k)` in the
source command model. This is the engine's answer convention; the outer
oracle wrapper translates it.

The numeric product theorem bounds the exact draw allowance times the engine
envelope for any query length in `[n,10n]`. Its finite supremum is a proof
bound, not a proposed computation whose evaluation is assumed free. It does
not count queries per draw or establish collector execution. `rootLarge`
is one coverage premise; the remaining canonical coverage hypotheses, its
nonzero j=0 model scope, driver setup, rejected queries, outer schedule/code
construction, bit simulation and complete-round charging remain explicit
obligations.

Instance gate: the existing structures are `ProductionStageAdmissible`,
`ScheduleEventuallyUnbounded`, `AlongScheduleSubexponential` and `EngValGe`.
Their instance is `PrefixGrowingSchedule`. The owner generalizations below
remove specialization to the old schedule without changing its public
wrappers. The only new composition object is the finite supremum of the
existing numeric engine envelope, assembled with `Finset.Icc` and `Finset.sup`.
Dependencies run from owner bounds to scheduled draw/root bounds, then the
window supremum/product, and finally the direct semantic specialization.

| Declaration / claim | Kind, owner and inherited law | Formal scope / fidelity |
| --- | --- | --- |
| `production_stage_le_network_scale` | Owner instance obligation in `ScheduledCoverageCost`; existing admission and exponent lower bound | Any admitted stage; zero stage handled separately |
| `canonical_draw_multiplier_le_engine_value_of_scale` | Owner instance obligation; existing binary multiplier and exponent bounds | Requires `r <= Xs L` |
| `covering_root_envelope_along_unbounded_schedule` | Owner law; natural division/power bounds | Any eventually-unbounded schedule, no monotonicity premise |
| `canonical_threshold_power_bound_of_scale`, `canonical_field_large_of_admissible` | Owner instance obligations; existing threshold argument and admission | Scale/admission hypotheses; field comparison requires positive stage and `L >= 4809` |
| `prefix_draw_multiplier_along_schedule`, `prefix_draw_budget_envelope_along_schedule` | Endpoints; preceding laws and `alongScheduleSubexponential_mul` | Fixed slack, numeric budgets |
| `prefix_coverage_draws_subexponential` | Endpoint; `minimal_covering_root_binary_bound` | `p <= 2^n`; counts allowance, not executed draws |
| `prefix_canonical_root_large_eventually` | Endpoint; `canonical_root_threshold_le_of_field_large` | Covering root and sufficiently large field bit length; only rootLarge |
| `prefix_window_engine_envelope_along_schedule`, `engine_cost_le_prefix_window` | Endpoints; `Finset.sup_le_iff`, `Finset.le_sup` | Numerical supremum over `[n,10n]` |
| `prefix_draw_query_product_along_schedule`, `prefix_exact_draw_query_product` | Endpoints; existing product closure and root bound | No collector call-count or setup bound |
| `prefix_long_engine_correct` | Endpoint; `edgeNetValueF_of_core`, `engVal'_longHF` | Good query, FrameIn', positive scheduled arity and long threshold |
| `prefix_long_engine_correct_and_subexponential` | Endpoint; preceding semantics and `prefix_long_engine_runtime` | One common finite threshold; source command execution only |

Sources checked are the pinned `L104_Engine`, `L104_Final`, `L92_Eng`,
`MachinePrimeCoverageGrowth`, `ScheduledCoverageCost`, and
`UniformPrefixSchedule`. KB tooling was unavailable; these primary sources
were the fallback. No new curve law is introduced. Generalized owner helpers
are candidates for extraction with the existing shared schedule library.
The length projection opens only `redInp`/`EdgeInp.len` to read its field
summand, as in the prior runtime endpoint. Command syntax stays opaque:
explicit engine arguments and `dsimp only [r]` on the local schedule alias
avoid deep definitional comparison without increasing proof limits.

Validation: integrated build passes 9,704 jobs; the owner assembly probe and
integrated semantic specialization type-check. All 15 new declarations use only standard axioms
(`propext`, `Classical.choice`, `Quot.sound`), inspected in `/workspace/scratch/prefix-coverage-axioms.log`.
The full strict project audit passes 1,869 declarations with zero failures
and zero trusted native proofs, against frozen source commit `62cd2e05f5`.
Receipt: `/workspace/scratch/prefix-coverage-proof-gate`; console log:
`/workspace/scratch/prefix-coverage-proof-gate.log`. Prior receipts do not
cover this module. Toolchain Lean 4.35.0, mathlib
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`, and previously disclosed local
dependency overlays are unchanged.

### Actual guarded oracle on the prefix schedule (2026-12-01)

`PrefixOracleCost.prefix_guarded_oracle_canonical` states the source-level
oracle result for canonical-coordinate inputs with an empty initial prefix.
For each `k >= 1` there are constants `N,C` such that, whenever the field bit
length `n >= N` and `Gx` holds, the existing command
`wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400 (engCmd r ...))`, with
`r = PrefixGrowingSchedule n`, returns `[0 < Zc (r+1) x tau]` in scalar 3
within `C * 2^(n/k)` source steps. This applies to every query prefix in a
`Conf` state, including overlong rejected prefixes. A separate endpoint
establishes `Keep` for the same command, as required by the driver.

The cost includes the actual length guard, frame setup, shifted engine,
answer copy, branch and answer flip. Exact `oraC1` cost is setup plus engine
plus three; repaired setup costs at most `PB+2`. The wrapper contributes at
most six more. The owner bound is
`Tl(m,L) + PB(m,L) + 11 <= 50000 * (m+L+10)^7`. The schedule gives
`m <= n+1`, and the encoding lemma gives `L <= 16*(n+1)` for the stated
canonical inputs. The existing fixed-polynomial absorption law then bounds
the complete per-call residual. No assumed runtime contract remains for the
length guard or frame writer in this endpoint.

This is an input-indexed command family in the source model. It does not yet
supply one uniform Turing-machine implementation, schedule/command generation
cost, one-time validity checking, finite-small-input fallback, driver call
count, decomposition witness recovery, relation collection or complete-round
cost. `Gx` requires prime modulus, nonsingular curve and valid target;
`Conf` specifies an already populated input/query state. The separate
canonical coverage result retains its nonzero j=0 model scope.

Instance gate: the owning structures are existing `Cmd.run`, `Keep`, `Conf`,
`FrameIn'`, `Good` and `Gx`; the objects are the existing `oraC1`, `lenCmd`,
`wrapCmd` and direct engine. Existing global `ESpec` would quantify over inputs
with a single fixed arity, so the missing owner laws are pointwise composition
laws. `ECDLPPointwiseOracle` supplies those generic upstream candidates before
`PrefixOracleCost` instantiates them. There are no new syntax types,
representations or wrapper definitions.

| Declaration | Kind / inherited law | Formal scope and fidelity |
| --- | --- | --- |
| `oraC1_run_pointwise` | Owner law; `Cmd.run_seq`, `run_shift`, copy law | Exact answer transport and +3 cost |
| `oraC1_spec_pointwise` | Owner law; `pre_frame'`, preceding law | Fixed input/query; engine kept abstract during composition |
| `conf_of_keep`, `wrapCmd_keep` | Owner laws; existing Keep fields and `flip_run` | Protected scalar/array preservation |
| `wrapCmd_run_pointwise` | Owner law; guard branch, `Zc_pos_good`, `flip_run` | Rejected query skips engine; supplied pointwise contracts |
| `guarded_oraC1_spec_pointwise` | Owner law; `lenCmd_spec`, preceding composition | Valid input, explicit `Tl+PB+T+11` bound |
| `oracle_setup_polynomial` | Owner law; actual `Tl`/`PB` formulas and natural power monotonicity | All natural arities and encoded lengths |
| `canonical_encB_length` | Owner encoding law; `block_length`, `length_encodeNat_eq` | Empty initial prefix; coordinates at most modulus |
| `prefix_oraC1_correct_and_cost` | Instance endpoint; generic setup composition and scheduled engine theorem | Good query; `PB` residual explicit |
| `prefix_guarded_oracle_correct_and_cost` | Instance endpoint; generic guarded composition | All prefixes; `Gx`, explicit residual |
| `prefix_oracle_setup_polynomial` | Instance endpoint; setup polynomial and schedule upper bound | Explicit `L <= A*(n+1)` premise |
| `prefix_guarded_oracle_subexponential` | Endpoint; existing `lengthPolynomialCost_along_schedule` | Fixed encoding multiplier A |
| `prefix_guarded_oracle_canonical` | Endpoint; preceding theorem and canonical encoding | Removes encoding premise for canonical coordinates |
| `prefix_guarded_oracle_keep` | Endpoint; `wrapCmd_keep`, `lenCmd_keep`, `oraC1_keep` | Same command family as the value/cost endpoint |

Sources checked: pinned `L70_Wrap`, `L71_Shift`, `L77_Cap`, `L78_Len`,
`L80_Orc`, `L92_Frame`, `L92_Orc`, `L61_Challenge`, `L61_Parse` and
`FactoringAux.DriverMath`. KB remains unavailable; these primary sources are
the fallback. Only owner composition laws open command composites; consumers
apply them with concrete syntax opaque. This avoids kernel recursion through
large concrete commands without increasing limits. The polynomial helper
opens the actual existing cost formulas; the encoding helper opens `encB`
once to apply the block/number encoding laws.

Validation: focused owner and integrated builds pass (9,458 and 9,706 jobs),
with no new-module warnings. All 14 new declarations use only `propext`, `Classical.choice` and
`Quot.sound`. Endpoint axiom receipt:
`/workspace/scratch/prefix-oracle-axioms.log`. The full strict project gate passes 1,884 declarations with zero failures
and zero trusted native proofs at code commit `78ba9dd95ee4212914873769b7d57314774af5fc`.
Receipt: `/workspace/scratch/prefix-oracle-proof-gate`. Lean 4.35.0, mathlib
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2` and disclosed dependency overlays
are unchanged. Separate repository CI has a pre-existing lessons-entry
content/id mismatch at `O-173207fc29e5`, unchanged by this work.

### Actual scheduled decomposition driver (2026-12-01)

`PrefixDriverCost.prefix_driver_canonical` connects the scheduled guarded
oracle to the existing `drvZ` search program. For every `k >= 1`, there are
`N,C` such that canonical valid instances with empty initial prefix and field
bit length `n >= N` produce `encOut (lexLeast (r+1) x)` within
`C * 2^(n/k)` source steps, where `r = PrefixGrowingSchedule n`.
`prefix_driver_returns_member` additionally assumes the decomposition-string
set is nonempty and returns an actual member encoded by the program output.
`prefix_driver_parsed_output` identifies those output bits with the existing
structured collector answer using the existing strict decoder.

The driver cost includes input parsing, initial query, bound computation,
all loop rounds and source output. The cost chain is the existing
`drvBound_le`, followed by `m <= n+1` and `L <= 16*(n+1)`:
`drvBound m L T <= 313*(A+1)*(n+1)^2*(T+1)` when `L <= A*(n+1)`.
The existing polynomial absorption law at denominator `2k` and the natural
floor-division exponent inequality transfer the complete bound to denominator
`k`. No assumed oracle-call count replaces the program's actual source bound.

The instance gate uses existing `Orc`, `Keep`, `drvZ`, `srcOut`, `srcCost`,
`strings` and `lexLeast`. The pointwise owner law exposes one input's `Orc`
contract; the existing global `ZSpec` cannot express input-dependent arity.
The assembly uses `drvZ_spec`, `walk_inv` and `lexLeast_eq_iter` as stated.
Generic cost laws precede their scheduled consumer. No new state machine,
output representation or command wrapper is introduced.

| Declaration | Kind / inherited law | Hypotheses and fidelity |
| --- | --- | --- |
| `driver_out_pointwise` | Owner law; `drvZ_spec`, `walk_inv`, `lexLeast_eq_iter` | Arbitrary command with `Keep` and pointwise `Orc` |
| `driver_bound_polynomial` | Owner law; `drvBound_le` | Explicit arity and encoding inequalities |
| `driver_bound_rate_transfer` | Owner law; `poly_subexp`, `mul_div_mul_le` | Call budget at denominator `2k`; no hidden arity constant |
| `prefix_driver_canonical` | Endpoint; preceding owner laws and guarded oracle | Sufficiently large canonical `Gx` input, empty initial prefix |
| `prefix_driver_returns_member` | Endpoint; `lexLeast_returns_witness` | Additional nonempty decomposition-string set |
| `prefix_driver_parsed_output` | Endpoint; existing encoding equality and decoder round trip | Decoder semantics; execution cost not charged |

These are input-indexed source commands. Uniform command/schedule generation,
bit simulation, initial validity checking, the finite-small-input case,
collector execution and complete-round costs remain separate obligations.
The parsed-output equality does not charge an extra decoding computation.
The coverage results keep their stated nonzero j=0 family assumptions.

Sources checked: pinned `L61_Final`, `L61_Driver`, `L61_Main`, `L61_Facts`,
`L61_Machine`, `L35_Challenge`, `L80_Poly`, and existing `MachineOracleBridge`,
`MachineLabelBridge`, `MachineLabelRecode` and `MachineCollectorBridge`.
KB unavailable; the pinned primary sources are the fallback. The owner
pointwise law is an upstream generalization candidate; its consumer supplies
exactly the same oracle command to both value/cost and preservation contracts.

Validation: owner assembly and integrated focused build pass at default proof
limits (9,708 jobs). All six explicit axiom checks use only `propext`,
`Classical.choice` and `Quot.sound`; receipt
`/workspace/scratch/prefix-driver-axioms.log`. Full strict audit passes 1,890
declarations with zero failures and zero trusted native proofs at code commit
`1953701e9219ee043c621e4ac965560af67a8e30`; receipt
`/workspace/scratch/prefix-driver-proof-gate`.
Lean 4.35.0, pinned mathlib and the disclosed dependency overlays are unchanged.


### Executable construction of the same driver (2026-12-01)

`ECDLPCommandResources` extracts executable `gEreal2Code`, `btReal2Code` and
`Ereal2Code` from the pinned expression assembly. Mathlib's existing `dsimp%`
reduces the proof-bearing compositions to their expression fields. Each
constructor has a kernel-checked `rfl` equality to its original expression.
No expression tree, decoder, semantics or algorithm is replaced.

`PrefixCommandCost.decompositionDriverCode r` composes the actual `drvZ`,
length guard, `oraC1` and direct engine using those executable expressions.
`decompositionDriverCode_eq` identifies it with the previously checked
command. `prefix_driver_code_canonical` therefore inherits exactly the
preceding driver's correctness and source-step bound, with the same
sufficiently-large, valid canonical-input hypotheses and empty initial
prefix. The constructor takes arity as an explicit input; it does not execute
the outer arity search.

This closes an executability gap in the syntax constructors. It does not yet
bound their construction time or give the total bit complexity of a uniform
solver. `T1 r` is the maximum of a quadratic and a fixed quartic in `r+1`,
so direct threshold arithmetic has polynomial-size operands when `r <= n`.
The entire `PrefixGrowingSchedule` search still needs a cost proof, including
rejected candidates, length windows and `ellOf` level-search intermediates.
A capped comparator is an optional optimization, not an established necessity.
The remaining source
compiler constants include actual `kmax`, scalar/array indices and
`Sim.lits (wrapFn command 2)`. Their uniform bounds remain obligations, rather than being hidden
in fixed-arity existential constants. Existing `LS.eval_cost` offers a second
route using initialized literal variables in one fixed expression; its binder
and block conditions must be discharged before use.

Instance gate and inheritance map:

| Declaration | Existing structure / inherited composition | Scope and fidelity |
| --- | --- | --- |
| `gEreal2Code`, `gEreal2Code_eq` | `Ex`; `gEx`, `offE`, `blkLoop` and existing instance fields | Executable projection; exact syntax equality |
| `btReal2Code`, `btReal2Code_eq` | `Ex`; `btEx`, `srcBt`, `occE`, `decodeE` | Executable weight expression; exact syntax equality |
| `Ereal2Code`, `Ereal2Code_eq` | `NEx`; `Efields`, clamped `pexEdgeC`, existing kind/source expressions | All five fields preserved exactly |
| `decompositionDriverCode`, `decompositionDriverCode_eq` | `Cmd`; `drvZ`, `wrapCmd`, `lenCmd`, `oraC1`, `engCmd` | Arity-input constructor; construction cost not counted by `srcCost` |
| `prefix_driver_code_canonical` | `prefix_driver_canonical`, preceding equality | Same source execution and hypotheses; no new bit-time claim |

The owner definitions precede their consumer; the only composite openings are
the explicit definitional extraction lists. Existing high-level constructors
had no generated code because unused semantic parameters pass through
noncomputable definitions. Projection reduction removes those parameters
without changing the syntax. Rebuilding the existing expressions by hand
would create an unnecessary second implementation and is avoided here.

Sources checked: pinned `L96_Real2`, `L96_Final`, `L73_Asm`, `L73_Dec`,
`L73_Disp1/2`, `L64_PEx`, `L89_Clamp`, `L95_Real`, `L81_SrcSlot`, `L94_Wt`,
`Time`, `PlibCore/Top`, `Simulate.Defs`, `UniLS`, and Mathlib's
`Tactic.DSimpPercent`. KB tools and executable were unavailable; these primary
sources are the fallback. No dependency pin, source semantics or proof limit
changed.

Validation: owner and integrated focused builds pass (9,564 and 9,710 jobs).
All three extraction probes compiled, their exact equalities checked, and the
constructors reported no axioms. The arity-1 probes also evaluated each
selected expression's compiled scalar/literal bounds. These are finite
construction controls, not an asymptotic cost proof. Supplemental host
`sizeOf` evaluation was unavailable for an imported private compiler symbol;
its failure is retained in `/workspace/scratch/command-construction-probe.log`.
All five named theorem axiom checks pass with only `propext`,
`Classical.choice` and `Quot.sound`; the three expression builders have no
axioms and the complete driver constructor uses only `propext`. Receipt:
`/workspace/scratch/command-construction-axioms-only.log`.
All five arity-0 network fields and the actual engine also compile and traverse
successfully in isolated controls. The complete arity-0 driver constructor and
`kmax` traversal pass in 60.72 seconds, with peak child RSS 9,240,040 KiB and
`kmax = 1544832`. This includes Lean loading/evaluation and is a finite
construction control, not execution of a decomposition query or a uniform cost
bound. Reproduce from the study's `lean/` directory with
`timeout 120s lake env lean /path/to/probe.lean`, using this probe:

```lean
import PrefixCommandCost
#eval (TensorBoundaryBounds.decompositionDriverCode 0).kmax
```

Receipt: `/workspace/scratch/whole-command-construction-probe.log`.
Earlier 30/45-second timeouts are retained; the longer successful control does
not establish a construction defect. The first full strict audit was interrupted by an environment restart; its
partial logs are retained as `command-construction-proof-gate-interrupted`
and do not count as a pass. The unchanged-source retry passes: **1,896 theorem declarations, zero failures,
zero trusted native proofs**, with terminal status `EXIT 0`. Receipts are in
`/workspace/scratch/command-construction-proof-gate-retry`. All previously
audited driver declarations remain covered; the six additions are the five
named theorems and the generated `decompositionDriverCode.eq_1` equation.
The Lean sources and gate tools are identical to
`ee574d1cc35bde6c742f7d51a3dd420dd04b6f49`.


### Actual command syntax-size composition (2026-12-01)

`ECDLPCommandSize` supplies resource laws for the existing `Cmd` constructors
and their actual ECDLP consumers. It uses Lean's existing `SizeOf`; this is a
syntax measure that includes natural-number fields, not execution time or a
binary encoding length. No command, semantics or compiler is replaced.

The dependency order is primitive recurrences, root-check composition, then
oracle setup and length guard. Register-shift laws feed the actual `oraC1`
wrapper; the driver consumes its own existing `boundCmd` recurrence. The
proofs use existing constructor size equations and short arithmetic steps.
The `computeC` proof opens only its sequence composition and replaces `rootC`
by its size law, keeping fixed arithmetic subcommands opaque.

| Laws / actual consumer | Inherited structure and proof | Scope |
| --- | --- | --- |
| `Cmd.kmax_shift`, `nvars_shift`, `narrs_shift`, `sizeOf_shift` | Structural laws over existing `Cmd.shift` | Literal bound unchanged; index bounds additive; syntax size at most `(3*S+1)*sizeOf c` |
| `L92.oraC1_kmax`, `oraC1_sizeOf_le` | Existing `oraC1` composition and shift laws | Actual wrapper resources in terms of its supplied engine |
| `L61.boundCmd_sizeOf`, `drvZ_sizeOf` | Existing arity recurrence and round composition | Exact driver syntax size: `sizeOf(drvZ m c)+3 = 3*sizeOf c + 29*m + sizeOf(drvZ 0 skip)` |
| `L76.repN_sizeOf`, `repAdd_sizeOf`, `powSeq_sizeOf` | Existing primitive recurrences | Exact linear sizes; first consumers are setup, prefix check and root check |
| `L76.rootBody_sizeOf`, `rootC_sizeOf`, `computeC_sizeOf`, `checkC_sizeOf` | Owner laws composed in that order | Actual setup size is a fixed baseline plus linear terms in `m` and `m-1` |
| `L78.addN_sizeOf`, `decrM_sizeOf`, `lenCmd_sizeOf` | Separate existing length-guard commands plus `L76.computeC_sizeOf` | Exact linear length-guard size; L78 setup is distinct from L76 setup |

These are owner laws with immediate existing-command consumers. They do not
bound the actual engine family's syntax, execute the schedule, or construct
one uniform bit machine. Those remain explicit dependencies of the total
construction/bit-cost obligation.

Sources checked: pinned `L71_Shift`, `L61_Out/Rounds/Driver`,
`L76_Layer/Flags/Root/Compute`, `L78_Piece/Len`, `L92_Orc`,
`Copied/PlibCore/PlibArr`, and Lean `Init/SizeOf`. KB remains unavailable;
these primary sources are the fallback. The assembly probe passes at default
limits after factoring one deep composite unfolding through its root-check
owner laws. The integrated owner build passes 9,458 jobs, and all 18 named
axiom checks use only `propext`, `Classical.choice` and `Quot.sound`.
Receipts: `/workspace/scratch/command-size-build.log` and
`/workspace/scratch/command-size-axioms.log`. The full strict audit passes on source
`b5c70fcf0d18e02168d59f1112297bdd99e9beb1`: **1,914 declarations, zero
failures, zero trusted native proofs**, terminal status `EXIT 0`. Receipts are
in `/workspace/scratch/command-size-proof-gate` and
`/workspace/scratch/command-size-gate.status`. The source/tools remain
byte-identical at completion. Comparing the audited names with the preceding
1,896-declaration receipt finds no removals and exactly these 18 additions.


### Actual expression sizes and compiler resources (2026-12-01)

`ECDLPExpressionResources` uses the existing `Ex`, `Ex.comp` and `Cmd`
resource measures to bound the actual executable node-count and weight
expressions. For every arity `r`, their exact syntax sizes are
`sizeOf(gEreal2Code 0) + 226*r` and
`sizeOf(btReal2Code 0) + 2046*r`. Repeated syntax is charged on every
occurrence; these formulas are not extrapolations from finite measurements.

For any expression `e` compiled to output register `d` with scratch starting
at `t`, the largest literal and array count are at most `sizeOf e`, and the
scalar-register count is at most `max d t + 9*sizeOf e`. The concrete
`gEreal2Code_comp_resources` and `btReal2Code_comp_resources` endpoints
substitute the exact size identities into all three bounds. The block case
counts its scratch reset through the existing expression's numeric fields.

The instance structure is `Ex` with its generated `SizeOf` equations and the
existing compiler/resource functions. Missing owner laws are the sign/table
size identities and compiler bounds, built immediately before their concrete
consumers. Assembly checks use those laws at the existing expressions; no
alternate syntax, compiler, semantic predicate or expression tree is added.
The dependency order is sign/family size, node count, table/slot-map size,
weight, compiler resources, then the two compiled endpoints.

| Declarations | Kind and inherited owner structure | Fidelity / scope |
| --- | --- | --- |
| `L76.sgE_sizeOf`, `L83.famChain_sizeOf`, `sgcEx_sizeOf`, `ncEx_sizeOf` | Owner size laws over existing `Lay`/`Ex`; constructor equations and arithmetic | First consumer is actual node-count syntax; all repeated indices counted |
| `L96.gEreal2Code_sizeOf` | Instance endpoint using `ncEx_sizeOf` | Exact baseline plus `226*r`; original constructor unchanged |
| `L83.tabX_sizeOf_nil/cons`, `phiEx_sizeOf` | Existing table recurrence, sign and family laws | Exact slot-map size is baseline plus `565*n` |
| `L96.btReal2Code_sizeOf` | Instance endpoint using node/family/slot-map laws | Exact baseline plus `2046*r`; the equality test counts both copies of its slot map |
| `Ex.sizeOf_pos`, `comp_kmax_le_sizeOf`, `comp_narrs_le_sizeOf`, `comp_nvars_le_sizeOf` | Generic laws over existing `Ex.comp` and `Cmd` resources | Any expression/output/scratch indices; no semantic validity premise needed |
| `L96.gEreal2Code_comp_resources`, `btReal2Code_comp_resources` | Endpoints applying compiler laws and exact size identities | Literal, array and scalar resources of these two actual compiled expressions |

The generic compiler/size laws are upstream candidates for the shared
expression owner; the ECDLP table laws belong to their existing owner
namespaces. Composite openings are confined to their named size lemmas:
there were no existing size laws for these compositions. Fixed arity-independent
subexpressions stay opaque. The scalar proof first splits `max` bounds into
leaf obligations and supplies positive expression size, without raising
limits. Existing `gEreal2Code_eq` and `btReal2Code_eq` preserve the original
expressions and hence their semantics.

Sources checked: pinned `L76_Lay`, `L83_Tab/Nc/Phi`, `L73_Dec/Disp1`,
`L94_Wt`, `L95_Real`, `L96_Real2`, `FactoringAux.Ex/ExCmd`,
`Copied.PlibCore/PlibLogic/PlibArr` and generated constructor-size equations.
KB remains unavailable; these primary sources are the fallback. No novelty,
execution-time or binary-encoding-size claim is made. Other network fields,
whole-engine composition, construction/schedule execution and one uniform
bit machine remain open.

Validation: the complete 15-declaration assembly probe, including both actual
compiled consumers, exits 0 at default proof limits. Receipt:
`/workspace/scratch/expression-resources-assembly-probe.log`. The integrated focused build passes (9,565 jobs, no new-module warnings),
and all 15 named axiom checks pass with only `propext`, `Classical.choice`
and `Quot.sound`. Receipts: `/workspace/scratch/expression-resources-build.log`
and `/workspace/scratch/expression-resources-axioms.log`. The full strict
audit passes on source `3333ab406d9a9f72c7b471167079f8ee802e97bd`:
**1,931 declarations, zero failures, zero trusted native proofs**, terminal
status `EXIT 0`. Receipts are under `/workspace/scratch/expression-size-proof-gate`
and `/workspace/scratch/expression-size-gate.status`. Source and tools remain
identical at completion. Comparing audited names with the preceding
1,914-declaration receipt finds no removals and 17 additions: the 15 named
laws plus generated `gEreal2Code.eq_1` and `btReal2Code.eq_1` equations.
Failed scratch attempts are retained: a namespace qualification error, an
arithmetic overcount corrected before integration, and compiler automation
failures resolved by composition and the missing positivity law.


### Actual network size, width and top-width resources (2026-12-01)

`ECDLPNetworkResources` supplies exact syntax-size identities for the existing
network fields `(Ereal2Code r).sz` and `.c`: their arity-zero baselines plus
`3426*r` and `5020*r`, respectively. The actual engine top-width expression
`L72.edgeL0v r` has its baseline size plus `3110196*r`. Three concrete
compiler endpoints apply the preceding `Ex.comp` resource laws to these
expressions: literals and arrays are bounded by that size, and scalar
registers by `max d t + 9*size`.

The existing structures are `InstEx`, `PEx`, `NEx`, `Ex` and their generated
size equations. Missing owner laws are built in order: decoder components,
node/parent expressions, PEx size/width assembly, then the actual projections.
The top-width consumer separately uses the existing `Uc` and `Wcn` literals.
No expression tree or semantic implementation is replaced.

| Declarations | Kind and inherited composition | Fidelity / scope |
| --- | --- | --- |
| `L73.blkLoop_sizeOf`, `offE_sizeOf`, `kcodeE_sizeOf`, `djE_sizeOf`, `dsE_sizeOf`, `decodeE_sizeOf` | Owner laws over the existing decoder and `InstEx` fields | Exact syntax formulas; decoder size includes all repeated instance fields and its supplied body |
| `L73.gEx_sizeOf`, `nfEx_sizeOf`, `nmEx_sizeOf`, `wEx_sizeOf`, `eqE_sizeOf`, `parEx_sizeOf` | Owner laws composed from the decoder and existing constructor equations | Node and parent syntax; first consumers are actual PEx size/width projections |
| `L64.par2_sizeOf`, `un1_sizeOf`, `nAE_sizeOf`, `szEx_sizeOf`, `cEx_sizeOf` | Owner laws over existing `PEx` assembly | Size is the sum of four supplied fields plus `9*u+58`; width is twice parent and weight sizes plus `12*u+56` |
| `L96.Ereal2Code_sz_sizeOf`, `Ereal2Code_c_sizeOf` | Actual instance endpoints using `Ereal2Code_eq`, `Ereal2/Efields` and owner laws | Exact affine identities for every arity; existing instance arguments retained |
| `L72.edgeL0v_sizeOf` | Actual top-width composition, `Uc` twice and `Wcn` once | Exact affine identity; fixed `XpE` components remain opaque |
| `L96.Ereal2Code_sz_comp_resources`, `Ereal2Code_c_comp_resources`, `L72.edgeL0v_comp_resources` | Endpoints applying the generic compiler laws and exact identities | Actual compiled literals, arrays and scalar-register resources |

Each composite is opened by its named owner size law, then its consumers use
that law. These size laws were missing from the pinned owners; no existing
cost theorem supplies them. They are candidates for those shared owners.
The concrete projection proofs rewrite the existing `Ereal2/Efields`
equations, retaining their nonempty-free-space instance arguments. An initial
scratch attempt reconstructed the projected calls and failed instance search;
that failed source/log is preserved. No hypothesis or proof limit changed.

Sources checked: pinned `L73_Dec/Disp1/Asm`, `L64_PEx`, `L96_NoRdTop/Real2`,
`L72_Width`, `L65_Fam`, `L84_Eng`, `L85_A_Iface`, `EngineNet` and the preceding
expression resource module. KB remains unavailable; these primary sources
are the fallback. The complete 23-statement assembly probe passes at default
limits after the instance repair. The integrated build passes 9,566 jobs;
all 23 named axiom checks pass with only `propext`, `Classical.choice` and
`Quot.sound`. The full strict audit passed **1,961 declarations, zero failures,
zero trusted native proofs**, terminal `EXIT 0`, on frozen source
`4ce5eedfe8acbc7415346c4f6c5150753a16eb91`; status is
`/workspace/scratch/network-size-gate.status` and receipts are under
`/workspace/scratch/network-size-proof-gate`. Focused receipts:
`/workspace/scratch/decoder-size-assembly-probe-fixed.log`,
`/workspace/scratch/network-resources-build.log` and
`/workspace/scratch/network-resources-axioms.log`.

`SizeOf` includes numeric syntax fields; these are not construction-time,
execution-time or binary-encoding-length bounds. W/l/r are covered by the
following module. Group search/table composition, whole-command syntax,
schedule/construction execution and one uniform bit machine remain open.
In particular, the final `Sim.lits` bound must account for constant array
offsets and relocated called programs, not only scalar/array counts.

### Actual network weight and message resources (2026-12-01)

`ECDLPNetworkRemainderResources` gives exact sizes for the three remaining
fields of the original `Ereal2Code`: W has its arity-zero baseline plus
`9857*r`; l and r each have their own baseline plus `48646*r`. The original
clamped output expression has its baseline plus `11773*r`. Three compiler
consumers inherit the existing kmax/narrs/nvars bounds without replacing
network expressions or semantic implementations.

The existing structures are `Ex`, `PEx0`, `PEx`, `Kinds`, `SrcWt` and `NEx`.
Generated constructor size equations are the floor. Missing owner laws are
built just before their actual consumers; the assembly uses `Ereal2Code_eq`
and the original free-space instance. No existing runtime theorem supplies
these missing syntax identities; they are candidates for the shared owners.

| Owner laws / consumers | Inherited composition | Scope |
| --- | --- | --- |
| L76 coordinate sizes; L81 equality, xIn, badE and source sizes | Original coordinate-bit and source-oracle constructors | Source contribution exactly `7*r` |
| L68 digit size; L73 carry-weight, wtChain and wtEx sizes | Existing PEx0 decoder and dispatch | Both digit decoder occurrences retained |
| L83 n/l/r/neg expression sizes; L95 epsEx2 size | Existing family dispatch and sign size law | Coefficients 184/150/150/184/184 |
| L79 faKindEC and midKindEC sizes | Existing shallow-digit gate expressions | Supplied parameter sizes retained in guarded gates |
| L64 digit, mMsg and msgTest sizes; L73 carry-output and dispatch sizes | Original PEx wrapper and output dispatcher | L64 and L68 remain distinct owners |
| L96 dummyPEx2_outE and Ereal2Code W/l/r sizes | Original clamped output and concrete projections | All-arity exact affine identities with original instances |
| L96 Ereal2Code W/l/r compiled-resource bounds | Generic Ex.comp laws applied as stated | Actual compiled literals, arrays and scalar registers |

Primary sources checked: pinned L68_PEx0, L73_Car/Disp2/Asm, L76_Lay/Lay2,
L81_Cl/Src/SrcSlot, L64_PEx/Rep, L79_KindC, L90_Kind, L83_Mid,
L95_Par/Real, L96_Real2/NoRdTop, Ex and EngineNet. KB remains unavailable;
these sources are the fallback. The complete 27-statement assembly probe
passes (`/workspace/scratch/message-resources-probe-fixed6.status`).
The integrated build passes 9,567 jobs with no new-module warnings.
All 30 named axiom checks pass with only propext, Classical.choice and
Quot.sound. The full strict audit passes 2,001 declarations with zero
failures and zero trusted native proofs on frozen source
`765b28db600dc6cb954e18eda7e365d8fe5bede6`; status is
`/workspace/scratch/network-remainder-gate.status`, with receipts under
`/workspace/scratch/network-remainder-proof-gate`. Focused receipts are
`/workspace/scratch/network-remainder-build.log` and
`/workspace/scratch/network-remainder-axioms.log`.
Earlier failed sources/logs are retained: a wrong nprod literal count,
projection-instance elaboration, and closed slot arithmetic normalization.
No limit or arity coefficient changed.

The preceding 1,961-declaration audit removes no declarations versus 1,931
and adds 23 named laws plus seven generated declarations: L73.nfEx.eq_1,
L73.nmEx.eq_1, L73.wEx.eq_1, L96.Efields.eq_1, L96.Ereal2.eq_1,
L96.rInst2.congr_simp and L96.rPhi2.congr_simp. The new 2,001-declaration receipt adds 30 named laws and ten generated
declarations without removals. Completed audit logs are retained in
`/workspace/scratch/network-remainder-proof-gate-logs.tar.gz`.
Syntax size includes numeric fields and is not construction,
execution or binary encoding length. Group search/table composition,
whole-command resources, schedule/construction execution and one uniform
bit machine remain open.

### Whole-engine syntax resources (2026-12-01)

`ECDLPWholeEngineResources` bounds the original expression compiler and
actual compiled engine. The compiler bound is
`sizeOf (comp e d t) <= 1000*S*(max d t + 9*S + 1)`, where `S=sizeOf e`.
The actual group search expression has its arity-zero size plus `703180*r`;
the table expression has its arity-zero size plus `13414277*r`.
`engCmd_real2Code_sizeOf_quadratic` combines these with the original top-width
expression and engine assembly: there exists one natural constant C such
that the actual engine's syntax size is at most `C*(r+1)^2` for every arity.

| Laws / endpoint | Existing owner and inherited composition | Scope |
| --- | --- | --- |
| comp_sizeOf_budget and comp_sizeOf_le | Original Ex.comp, Cmd constructor size equations, arithmetic command macros | Generic compiler law, common register budget; no replacement compiler |
| Eight concrete compiler consumers | Existing Ereal2Code field, group, bit and edgeL0v size identities | Original actual expression family |
| CoarsenEx, CliqueEx and GroupV size laws | Original CP, KP, GSv and NEx constructors | Both coarsening stages retained |
| L72 cluster/search/table and L96 actual size identities | Existing clusM, cpMv, gsMv, searchMv, tabMv | Exact numeric-field sizes, including zero-modulus literals |
| fillE/fillC size laws | Original UniFill constructor and cell-address command | Table scratch slots and write overhead retained |
| UP' balance and engCmd bounds | Existing UP'_pathBody, UP'_dmLoop, UP'_sweepBody invariance | One occurrence of each supplied expression; all runtime loops retained |
| Actual quadratic engine endpoint | Nat.mul_le_mul and the preceding component bounds | One constant for all arities; syntax only |
| L70 wrapCmd size and full driver endpoint | Existing drvZ, oraC1, lenCmd and checkC size laws | Original length guard, register shift, flip and three driver copies retained |

Missing generic laws are upstream candidates in their existing namespaces.
The compiler owner is opened by one structural-induction budget law because
prior kmax/nvars/narrs bounds do not bound command syntax size. Each group
constructor is opened only in its corresponding owner size law; upper
consumers compose those laws. UniEngine is opened only in the balance law,
after applying existing UP' invariance. The endpoint inherits those bounds
and uses local natural-number algebra without another model or algorithm.
Primary sources checked are pinned Ex/ExCmd/PLib, EngineCoarsenEx,
EngineCliqueEx, UniLevelV, UniFill/UniEngine, L72_Clus/Syn, L84_Eng and
L85_A_Iface. KB remains unavailable; these original sources are the fallback.

The complete 44-law engine assembly and two-law driver probe pass.
The integrated 46-law module builds successfully (9,715 jobs); all named
axiom checks use only propext, Classical.choice and Quot.sound. The new
full strict audit passes 2,057 declarations, zero failures and zero trusted
native proofs on frozen source
`ecc61f51d54941d88b11d6957c17e1b8a9459413` (PR #6480), with status
`/workspace/scratch/whole-engine-gate.status` and receipts under
`/workspace/scratch/whole-engine-proof-gate`. The audit adds all 46 named
laws and ten generated declarations without removals versus PASS 2001.
Completed logs are retained in `/workspace/scratch/whole-engine-proof-gate-logs.tar.gz`.
Previous PASS 2001 covers the preceding
module only. Focused receipts are `/workspace/scratch/whole-engine-final-build.log`
and `/workspace/scratch/whole-engine-axioms.log`. SizeOf includes numeric syntax fields; this
result does not bound command construction, execution or binary encoding.
The full `decompositionDriverCode_sizeOf_quadratic` endpoint likewise gives
one quadratic syntax envelope for every arity. Uniform construction and
bit execution, schedule costs, and the attack's semantic/complexity obligations
remain open. Neither quadratic statement asserts a subexponential attack.


### Actual compiled-program register resources (2026-12-01)

`ECDLPCompiledRegisterResources` bounds the largest register index in the
original `wrapFn (decompositionDriverCode r) 2` by one constant times
`(r+1)^4`. It retains the original compiler, constant array offsets,
relocated calls, input prologue and output epilogue. The driver's scalar
count, array count and source-literal maximum each have a common quadratic
envelope in arity.

For a command of syntax size S, the actual full-wrapper bound is
`60+6*S+(S+4)*S`. This composes the preceding quadratic driver syntax law.
`Sim.lits` counts the largest register index in program text; it is not a
bound on runtime memory values, construction time or total execution time.

| Laws / endpoints | Existing owner and inherited composition | Scope |
| --- | --- | --- |
| seqs repetition, setK and list-composition bounds | Copied Aux Program helpers and Sim.lits | Original helper namespace retained |
| rep and mulTo bounds | Copied PLib helpers | Repetition preserves literal register limits |
| relocA and compile bounds | Original Program/Cmd compilation and Lay.cell | Includes `4+nv+a+na*offset` and original called programs |
| Cmd nvars/narrs/kmax versus syntax size | Existing Cmd constructors and SizeOf equations | Numeric source fields retained |
| Prologue stages A–D, proLeaf and proTree | Original input setup, fixed tree depth four | No setup instructions removed |
| saveLow, epiBody and epiFn | Original output copying and prior helper bounds | Instruction-list composition avoids expanding one large arithmetic proof |
| wrapFn bound and actual quadratic/quartic endpoints | Existing layOf plus checked whole-driver syntax bound | One envelope for every arity; no uniform-machine claim |

These generic laws are upstream candidates in their existing owners. Each
helper is opened in its owner law; upper endpoints apply those laws. No
existing scalar/array count theorem accounts for static array offsets or
called-program relocation by itself, which is why the compiler laws are
needed. The epilogue's missing list-composition law is used immediately by
that consumer. Primary sources checked: copied MachineLemmas, PlibCore,
PlibTop and Simulate/Defs, plus L61_Machine for the subsequent cost consumer.
KB remains unavailable; pinned primary sources are the fallback.

The complete 29-statement probe passes. The integrated build passes 9,716
jobs and all 29 named axiom checks use only propext, Classical.choice and
Quot.sound. The full strict audit passes 2089 declarations with zero failures
and zero trusted native proofs on frozen source
`8d815412cc56cf34d5372ef73074b1e446a2c63f` (PR #6482).
Compared with PASS 2057 it adds 29 named laws and three generated equations,
with no removals. Receipts: `/workspace/scratch/compiled-register-gate.status`,
`/workspace/scratch/compiled-register-proof-gate-logs.tar.gz`,
`/workspace/scratch/compiled-register-build.log` and
`/workspace/scratch/compiled-register-axioms.log`. The inherited
`Factoring.Aux.Copied.Aux` owner produces three duplicate-namespace linter
notices. Earlier failed probes remain retained; no proof limits changed.

### Actual scheduled bit-stack execution (2026-12-02)

`ECDLPScheduledSimulationCost` transfers the original driver's source-cost
bound through the original compiler and `Sim.fullP`. For each positive k,
there are N and C such that every existing valid canonical input x of bit
length n at least N has correct decomposition output and execution cost at
most `C*2^(n/k)`. The program is selected at arity `PrefixGrowingSchedule n`.
This is a changing program family. Schedule evaluation, program construction
and complete discrete-log recovery remain open.

The structures are the existing Cmd, Program and SProg. The theorem used as
stated is `Sim.fullP_spec`, together with `prefix_driver_code_canonical` and
`outOf_wrapFn`. The object is exactly
`Sim.fullP (wrapFn (decompositionDriverCode (PrefixGrowingSchedule n)) 2)`;
no compiler, encoding, driver or algorithm is replaced. The complete
seven-law assembly probe passes. The integrated build passes 9,717 jobs;
all seven named axiom checks use only propext, Classical.choice and
Quot.sound. The full strict audit passes 2099 declarations with zero failures
and zero trusted native proofs at source
`047f89fdf0ca7ec84513170b53f97a269175910d` (PR #6484). It adds all seven
named laws and costK/epiK/preK equations, with no removals versus PASS 2089.
Completed logs are archived at
`/workspace/scratch/scheduled-simulation-proof-gate-logs.tar.gz`; focused receipts are
`/workspace/scratch/scheduled-simulation-build.log` and
`/workspace/scratch/scheduled-simulation-axioms.log`.

| Statements | Kind and owner | Inheritance / first consumer |
| --- | --- | --- |
| steps_wrapFn_le_explicit | Generic law, Factoring.Aux; upstream candidate | Cmd.run_bnd, run_wrapFn and sq_bound expose the coefficient hidden by timeComp_wrapFn; actual driver step bound consumes it |
| decompositionDriverCode_steps_le | Instance obligation, TensorBoundaryBounds | Cmd resource laws and original preK/costK/epiK give coefficient 28*S+345 |
| decompositionDriverCode_simulation_cost_le | Endpoint, TensorBoundaryBounds | Sim.fullP_spec applied to actual register and step bounds |
| fullP_cost_le_scaled | Generic law, Factoring.Aux.Sim; upstream candidate | fullP_spec under register/step/input envelopes; actual scaled driver consumes it |
| decompositionDriverCode_simulation_cost_scaled | Instance obligation, TensorBoundaryBounds | Original full-wrapper resource law and step law yield E^11 |
| prefix_driver_resource_rate | Instance obligation, TensorBoundaryBounds | Quadratic syntax, prefixGrowingSchedule_le, canonical_encB_length, L80.poly_subexp |
| prefix_driver_simulation_canonical | Endpoint, TensorBoundaryBounds | Source theorem at 11*k, scaled simulation, mul_div_mul_le and exact output equalities |

Proof chain: the explicit compiler coefficient and source resources bound
machine steps; register and step bounds enter fullP_spec; syntax and input
length are absorbed into any fixed exponential rate; the source theorem at
11*k and `mul_div_mul_le` absorb the eleventh power. Output follows directly
from fullP_spec, outOf_wrapFn and the original source-output equality.
The explicit coefficient law is missing from the existential compiler API;
it composes the existing generic bounds. Only that coefficient's definitions
are opened to calculate the actual driver's factor. No limits are raised.

| Claim | Lean theorem | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Actual scheduled decomposition output and subexponential bit-stack execution | prefix_driver_simulation_canonical | Existing Gx and canonical-coordinate hypotheses, eventual threshold; changing program family; construction and schedule cost excluded | Seven-law probe, integrated build, seven axiom checks and full audit PASS 2099 |

The pinned toolchain and dependencies are unchanged from the preceding
module. The remaining full-attack certificate fields are not discharged by
this endpoint.


### Executed scale and level searches (2026-12-02)

`ECDLPScheduleSearchCost` bounds the original level-search expression and the
first two original setup commands, `cset sE 11` followed by `cset ellE 307`.
For input scalar n, every tested level threshold is at most
`9^40*(48+n)^640`, including rejected tests. The actual expression cost is at
most `(64*(2*n+2+9^40*(48+n)^640)^3)^100`. The command prefix costs at most
`2*PB(V)+1`, where `V=16*n+64+9^40*(48+n)^640` and the existing
`PB(V)=(64*(4*V*V+1)^3)^100`. These are fixed polynomials in n.

The prefix preserves scalar zero and arrays, writes `sOf n` to register 11,
and writes `ellOf n` to register 307. This charges these searches only;
the complete outer schedule, exponent evaluation, program construction and
ECDLP relation/recovery pipeline remain open.

The structures are the existing Ex expression evaluator, Ex.Bdd predicate
and Cmd.run semantics. The key theorems used as stated are ell_inv,
ellE_bdd, cost_le_of_Bdd, cost_le_PB, vw_cset and seq_le. The objects are the
original ellE and exact two-command setup prefix. The complete five-law
assembly probe passes. The integrated build passes 9,718 jobs; all five
named axiom checks use only propext, Classical.choice and Quot.sound.
Full strict audit PASS 2105 on f7b13434f3ebc25225247c6778e0d36cabe500b4: zero failures or trusted native proofs; no removals from PASS 2099, five named additions and one generated equation. Focused receipts are
`/workspace/scratch/schedule-search-build.log` and
`/workspace/scratch/schedule-search-axioms.log`. No new syntax, evaluator or
parameter convention is introduced.

| Declaration | Kind / owner | Inheritance and consumer |
| --- | --- | --- |
| Kb_ellStep_iter_le | Generic law, Factoring.Aux | ell_inv plus power monotonicity; next-threshold consumer |
| ellStep_threshold_le | Generic law, Factoring.Aux | Kb_succ and preceding accumulator bound; ellE boundedness consumer |
| ellE_cost_polynomial | Endpoint, Factoring.Aux | Existing ellE_bdd, ellOf_le, cost_le_of_Bdd and dp_ellE |
| setup_search_prefix_cost | Composition law, Factoring.Aux.UCost | Existing sE_bdd/ellE_bdd, cost_le_PB, vw_cset frame and seq_le |
| setup_search_prefix_spec | Endpoint, Factoring.Aux.UCost | vw_cset, eval_sE, eval_ellE and the preceding cost theorem |

All five declarations are upstream candidates in those existing owners.
The missing ingredient was a polynomial bound on the tested threshold;
the existing boundedness and cost theorems supply the rest. The proof chain
bounds the level accumulator via ell_inv, replaces its successor by Kb_succ,
applies the existing expression cost law, and composes the two existing
commands with their frame equalities. No composite is reimplemented.

| Claim | Lean theorem | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Polynomial cost of actual level expression | ellE_cost_polynomial | Source-operation cost; excludes the other outer-schedule arithmetic | Five-law probe, build (9718 jobs) and five named axiom checks pass; full audit PASS 2105 |
| Setup prefix outputs and polynomial source cost | setup_search_prefix_spec | Exactly the first two original setup commands; full schedule/bit-machine construction open | Five-law probe, build (9718 jobs) and five named axiom checks pass; full audit PASS 2105 |

The pinned toolchain/dependencies remain unchanged. Failed probes are retained:
a redundant tactic after a closed goal, and a one-sided alias expansion in
an arithmetic bound. The passing probe retains one simplifier notice that the
symbolic exponent 640 exceeds the evaluation threshold; no limit is raised.



### Executed logarithm for schedule arithmetic (2026-12-02)

`ECDLPLogarithmCost` implements exact `Nat.log 2 (σ 0)` using the existing
Ex iter, ifLt and pow2 operations. The iterator saturates at the logarithm,
so every tested power is at most `2*(σ 0+1)`. The actual expression cost is
at most `(64*(2*(σ 0+1)+1)^3)^dp(log2E)`, a fixed polynomial in the numeric
input. This is a primitive for the logarithms in NetFamily.ePoly and zP;
those complete formulas and their scheduled input bounds are not yet assembled.

The structure above is Ex/Ex.Bdd with its existing evaluation and cost laws.
Theorems used as stated are Nat.pow_le_of_le_log, lt_pow_succ_log_self,
log_le_self, pow_log_le_add_one, eval_iter, eval_pow2, B_pow2, B_ifLt and
cost_le_of_Bdd. The object is a composition of existing expression constructors,
not a new evaluator or syntax. The six-law scratch assembly passes, including
exact evaluation and actual cost. Integrated build passes 9,719 jobs; all six named axiom checks use only standard axioms. Combined full strict audit PASS 2119 on a0da952648b26cc13271fc48d59b252df0fc6849: zero failures or trusted native proofs, all twelve new named laws and two generated equations, no removals from PASS 2105.

| Declaration | Kind / owner | Inheritance and first consumer |
| --- | --- | --- |
| iterF_log_search | Generic law, Factoring.Aux | Nat.log power adjunction; bounded logarithm iterator |
| log2E | Composed definition, Factoring.Aux.Ex | iter joins the ifLt/pow2 increment step; input register zero, bound registers 910/911/912 |
| eval_log2E_step | Generic law, Factoring.Aux.Ex | eval_ifLt' and eval_pow2; one opening of the composed step |
| log2E_iter | Generic law, Factoring.Aux.Ex | step evaluation and iterF_log_search; semantic and boundedness consumers |
| eval_log2E | Endpoint, Factoring.Aux.Ex | eval_iter, log2E_iter and log_le_self |
| log2E_bdd | Instance obligation, Factoring.Aux.Ex | min bound, pow_log_le_add_one, B_pow2 and B_ifLt; cost consumer |
| log2E_cost_polynomial | Endpoint, Factoring.Aux.Ex | cost_le_of_Bdd applied unchanged |

These declarations are upstream candidates in the original owners. The missing
component was an implemented logarithm with its evaluation and value bounds.
The chain first identifies the saturating iterator, bounds its accumulator and
next tested power, and applies the existing fixed-depth cost theorem. Opening
log2E at its evaluation/boundedness consumers exposes its existing constructor
contracts; no general logarithm expression interface was found in the owner or
study. The step's evaluation rewriting is factored into one shared law.

| Claim | Lean theorem | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Exact base-two logarithm | eval_log2E | Natural input in scalar zero, including zero; no field-specific assumption | Complete scratch probe, build (9719 jobs) and six named axiom checks pass; combined full audit PASS 2119 |
| Fixed polynomial source cost | log2E_cost_polynomial | Polynomial in numeric input, not its bit length; full formula and input bounds remain open | Complete scratch probe, build (9719 jobs) and six named axiom checks pass; combined full audit PASS 2119 |

The pinned Lean 4.35.0 and dependency revisions are unchanged. No proof limits,
axioms, or native proof trust are added. The original passing semantic probe
is retained; its deprecated tactic names were replaced in the passing extended
probe. These results do not establish the full ECDLP algorithm or its cost.

### Executed ePoly arithmetic (2026-12-02)

`ECDLPExponentPolynomialCost` evaluates the existing NetFamily.ePoly formula
with inputs n, K, g, mb and nodes(n) in scalar registers 0 through 4. It uses
the checked logarithm expression through an ordinary Ex.lett binding. With
each input at most R, every intermediate value is at most `512*(R+1)^2`,
and actual source cost is bounded by
`(64*(512*(R+1)^2+1)^3)^dp(ePolyE)`. The expression depth is fixed.
Computing the five inputs, zP/chain arithmetic and the outer schedule are not
included in this bound.

The structures above are Ex, Ex.Bdd and NetFamily.ePoly. Existing theorems used
as stated are eval_lett, eval_log2E, log2E_bdd, B_lett, B_add, B_mul and
cost_le_of_Bdd. ePolyE is a direct composition of add/mul/lett with log2E;
its logarithm argument is the original `mb+16*n+K+g+nodes(n)+64`.
The complete six-law scratch probe and integrated build (9720 jobs) pass. All six named axiom checks use only standard axioms; combined full strict audit PASS 2119 on a0da952648b26cc13271fc48d59b252df0fc6849.
No existing expression for this formula was found in the pinned owner or study.

| Declaration | Kind / owner | Inheritance and consumer |
| --- | --- | --- |
| eval_log2E_lett | Generic law, Factoring.Aux.Ex | eval_lett and eval_log2E; formula evaluation |
| log2E_lett_bdd | Generic law, Factoring.Aux.Ex | B_lett and log2E_bdd; formula value bound |
| ePolyE | Composed definition, ECDLP.L60.NetFamily | Existing arithmetic and bound logarithm; same ePoly formula |
| eval_ePolyE | Generic law, ECDLP.L60.NetFamily | Constructor evaluation plus exact logarithm |
| ePolyE_bdd | Instance obligation, ECDLP.L60.NetFamily | Input bounds, logarithm argument <=20*R+64 and existing Bdd constructor laws |
| ePolyE_cost_polynomial | Endpoint, ECDLP.L60.NetFamily | cost_le_of_Bdd applied unchanged |
| eval_ePolyE_family | Endpoint, ECDLP.L60.NetFamily | eval_ePolyE and the single nodes input equality |

All declarations are upstream candidates in the indicated owners. The proof
chain identifies the expression value, bounds the logarithm argument and each
arithmetic operation, then applies the existing cost theorem. Opening ePolyE
exposes its constructor contracts at the evaluation and boundedness consumers;
no previous composite law could supply the missing expression. Repeated
logarithm binding is handled once in the two generic laws above.

| Claim | Lean theorem | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Exact original ePoly formula | eval_ePolyE_family | Input register 4 must equal nodes(n); input computation excluded | Complete scratch probe, build (9720 jobs) and six named axiom checks pass; combined full audit PASS 2119 |
| Fixed polynomial source cost | ePolyE_cost_polynomial | Polynomial in numeric input envelope R; full schedule and input bounds still open | Complete scratch probe, build (9720 jobs) and six named axiom checks pass; combined full audit PASS 2119 |

Lean 4.35.0 and pinned dependencies are unchanged. Both failed scratch attempts
are preserved: an incorrect update-lemma name and tactic grouping during
conjunction splitting. Neither changed the statement, expression or bound.
The earlier logarithm full audit was interrupted by a workspace restart; its
partial logs are preserved. The restarted full gate covers both modules and passes 2119 declarations,
with no removals from the completed PASS 2105 inventory. All 15 completed logs
are archived with checked member hashes in
`/workspace/scratch/exponent-combined-proof-gate-logs.tar.gz`; the inventory
delta is `exponent-combined-audit-delta.json` in the same directory.

### Constructed matrix inverse with counted work (2026-12-02)

`MachineMatrixInverseCost` constructs the inverse needed by the matrix-certificate
interface. It materializes every Bird determinant recurrence step, constructs
the adjugate using row-replaced determinants, and scales by the determinant's
inverse. It returns none when the determinant is zero. Every returned vector
passes the original inverseCheck, with no supplied-inverse premise.

Let `D(n)=n^3*(6*n+8)+n+3`. The counted determinant costs at most D(n), the
counted adjugate at most `n*n*(D(n)+2*n*n+4)`, and the counted inverse at most
`D(n)+n*n*(D(n)+2*n*n+4)+3*n*n+2`. The last bound is a degree-six polynomial,
uniform over all matrix contents, including singular inputs. The ledger charges
field operations, matrix reads and specified materialization work. It excludes
index/control arithmetic, allocator costs and scalar bit pricing. It is not a
complete RAM/bit-runtime or collector bound.

The structures above are CommRing/Field, Matrix, the existing core Vector, and
the inverseCheck interface. The theorems used as stated are BirdDet.det_eq_birdDet,
Matrix.ofArray_ofFn, Matrix.adjugate_apply, Matrix.inv_def, Ring.inverse_eq_inv,
and Matrix.mul_nonsing_inv. The object is the pinned mathematical inverse,
implemented by composition of the existing Bird recurrence, array materialization
and adjugate formula. This is not a refinement of the scratch Rust Gauss-Jordan
control. No new matrix syntax or determinant mathematics is introduced.

The complete 25-law scratch assembly passes; integrated build passes 9691 jobs.
All 25 named axiom checks use only standard axioms. Actual Lean execution passes 21 controls over ZMod 19 (dimensions 0..6, identity/zero/dense), with independent determinant constants, inverseCheck and counter bounds; 12 return inverses. Full strict audit passes 2163 declarations at eb987de4ba41c28f40353ea65646ed295e713906: 25 named laws and 19 generated declarations added to PASS 2119, none removed. All 15 archived logs passed SHA-256 round-trip checks.

| Declarations | Kind / owner | Inheritance and consumer |
| --- | --- | --- |
| sumFrom_congr_below, stepEntry_congr_below | Generic laws, BirdDet | Public sumFrom induction/unfolding laws; bounded-domain recurrence refinement |
| materializedStep_get, materialized_iter_get, materializedDet_eq_det | Generic refinement/endpoints, BirdDet | Vector.ofFn, Matrix.ofArray_ofFn and public det_eq_birdDet |
| materializedAdjugate_spec, materializedInverse_value, materializedInverse_sound | Generic refinement/endpoints, BirdDet | Adjugate entry formula and existing matrix inverse laws |
| countedSumFrom_value/cost, countedStepEntry_value/cost | Generic counted primitive laws, BirdDet | Actual recursive sums, callback charges and original stepEntry |
| countedMaterializedStep_value/cost, countedMaterializedIter_value/cost | Generic composition laws, BirdDet | Materialize entries, sum their counters, then iterate the stored state |
| countedPow_value/cost, countedMaterializedDet_value/cost | Generic composition/endpoints, BirdDet | Executed sign powering, counted recurrence and final read/multiply |
| countedMaterializedAdjugate_value/cost, countedMaterializedInverse_value/cost | Generic composition/endpoints, BirdDet | Count actual determinant calls and both singular/nonsingular branches |
| countedMaterializedInverse_certificate | Endpoint, MatrixCertificate | Existing inverse soundness and the unconditional constructor cost bound |

These laws are upstream candidates in the indicated owners. The missing
components were materialized execution, its counted refinement and the inverse
constructor. A second matrix representation is not maintained: all array views
use Matrix.ofArray and its existing packing law. Composites are opened only at
their generic value/cost laws; the certificate endpoint applies those laws.

| Claim | Lean theorem | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Exact constructed inverse | materializedInverse_value | Any decidable field; no bit-cost claim | 25-law probe, integrated build, named axioms and 21 execution controls pass; full audit PASS 2163 |
| Polynomial determinant/inverse ledger | countedMaterializedDet_cost, countedMaterializedInverse_cost | Unit field/read/storage accounting; omitted control/allocation/bit costs remain open | Same focused receipt; full audit PASS 2163 |
| Returned inverse supplies original certificate | countedMaterializedInverse_certificate | Covers this constructor only; whole collector and scalar recovery still open | Same focused receipt; full audit PASS 2163 |

Mathlib's public correctness theorem is used unchanged. Its scalar implementation
accepts an array but keeps intermediate matrices as functions; the materialized
version avoids repeated entry evaluation. A separate 24-case Python control
(dimensions 0..7 modulo 19) matched independent permutation determinants and
checked the call-graph recurrence. Larger recurrence counts in that control
are not Lean runtime measurements. No end-to-end runtime result is inferred from it.

The pinned Lean 4.35.0 and dependencies are unchanged. No proof limits, axioms
or native proof trust were added. Failed scratch attempts are preserved, including
finite-index normalization, adjugate packing and dependent array-view rewriting.
The preliminary probe depending on an internal Mathlib theorem was replaced
before execution with a proof using the public API.

### Counted Fermat powering in the matrix inverse (2026-12-02)

`MachineMatrixFermatInverseCost` replaces the opaque field-inverse operation
with existing counted binary Fermat powering on ZMod N for prime N. It computes
the counted determinant, rejects zero, then executes counted powering, the
counted adjugate and materialized scaling. Its value equals materializedInverse;
every returned vector passes inverseCheck. With the preceding polynomial P(n),
its ledger is at most `P(n) + 2*Nat.size (N-2)`.

The structures above are the existing prime ZMod field, Vector, Matrix and
RingCounted. The missing component is this executed composition, not a new
inversion algorithm. Generic value/cost laws are upstream candidates in BirdDet;
the certificate endpoint belongs to MatrixCertificate. The composite is opened
only at its value/cost laws; the endpoint applies those laws.

| Existing block | Composition / inherited theorem |
| --- | --- |
| Counted materialized determinant | Compute once; existing value/cost laws, zero branch |
| countedFermatInv | Nonzero determinant; countedFermatInv_value and countedFermatInv_ops_le |
| Counted materialized adjugate | Existing value/cost laws; Matrix.ofArray view and Vector.ofFn scaling |
| inverseCheck | Existing materializedInverse_sound and the composed bound |

| Claim | Declaration | Scope difference / remaining work | Receipt |
| --- | --- | --- | --- |
| Exact returned inverse | countedFermatMaterializedInverse_value | Prime modulus; no supplied inverse | Three-law probe passes |
| Uniform counted work | countedFermatMaterializedInverse_cost | Modular unit operations; bit/control/index/allocation costs excluded | Probe and 45 controls pass |
| Original certificate consumer | countedFermatMaterializedInverse_certificate | Endpoint for this constructor; full collector still open | Three-law probe passes |

Actual Lean execution passes 45 controls at primes 2, 3 and 19, dimensions 0..4,
on identity, zero and dense matrices. Independent permutation determinants check
return presence, inverseCheck checks every returned matrix, and every counter
satisfies its bound. These include exponent-zero powering and empty matrices.
The integrated build passes 9708 jobs. All three named axiom checks use only standard axioms. Full audit PASS 2166 at
2a26794fbc361326a8b4a75a3f47531baf9d2dae adds exactly the three intended laws
to PASS 2163, with no removals. All 15 completed logs were archived after
SHA-256 round-trip checks. Lean 4.35.0 and pinned dependencies are unchanged; no proof limits or
trust changes. This component does not yet implement the scalar word/circuit
backend or account for program-control and allocation work.


### Stored-word materialized determinant and inverse (2026-12-02)

`MachineMatrixWordCost` composes the existing stored-word modular circuits into
materialized Bird iteration, determinant, adjugate and inverse. Decoding the
returned words gives the existing field implementation. Every returned inverse
passes the original `inverseCheck`; no inverse is supplied as a hypothesis.
The inverse endpoint assumes prime N, `2*N <= 2^w`, and reduced input words.

Writing `E = n*(29*w*w+28*w)+29*w*w+24*w+1` and
`Dg = n^3*E+(58*w*w+3*w)*n+29*w*w+10*w+1`, the emitted gate bounds are:

| Executed component | Uniform gate upper bound |
| --- | --- |
| Sum starting at lo | `(n-lo)*(c+14*w)` for callback bound c |
| One Bird entry / materialized step | `E` / `n*n*E` |
| t materialized iterations | `t*n*n*E` |
| Determinant / adjugate | `Dg` / `n*n*Dg` |
| Inverse, including singular branch | `(n*n+1)*Dg+(58*w*w+3*w)*Nat.size(N-2)+n*n*(29*w*w)+w+1` |

These count emitted Boolean gates only. Matrix reads, storage, allocation,
constant/exponent encoding, field conversion, loop/index control and circuit
construction are excluded. This is not a complete bit-runtime or ECDLP bound.

The structures above are existing Word, Gated, Vector, Array and ZMod. The
assembly probe is the decoded equality to the existing materialized inverse;
the endpoint applies its checker soundness. The missing generic components were
stored-word materialization and its refinement/count laws, built immediately
before their consumers. They belong to PrimeModularGates (upstream candidates);
the checker endpoint belongs to MatrixCertificate. No new matrix syntax,
arithmetic algorithm or certificate format is introduced.

| Existing block | Assembly / inherited laws |
| --- | --- |
| modAddWord, modNegWord, modMulWords | Stored-word sum and entry; existing value/reduced/gates laws |
| BirdDet.sumFrom | Public induction/congruence for decoded sums |
| Vector.ofFn, Array.getD | Materialized entries and default-zero reads; wordArrayGet_value/reduced |
| BirdDet.materializedStep / materializedDet | Decoded step, iteration and determinant equalities |
| Matrix.updateRow, Pi.single | Basis-row replacement; existing determinant adjugate formula |
| zeroWord, fermatInverseWord | Actual determinant test and counted scalar inverse |
| BirdDet.materializedInverse | Decoded Option equality, then existing inverse-check soundness |

| Claim | Declarations | Scope / difference from whole runtime | Receipt |
| --- | --- | --- | --- |
| Scalar sum and entry refinement/count | modAddWord_decoded, modNegWord_decoded, wordSumFrom_*, wordStepEntry_* | Generic laws; reduced F inputs, right multiplication input may be unreduced | 351 sum and 1218 entry controls |
| Stored-vector iteration | wordArrayGet_*, wordMaterializedStep_*, wordMaterializedIter_* | Actual stored vectors; emitted gates only | 120 iteration controls |
| Determinant refinement/count | wordMaterializedDet_* | Existing Bird determinant, not a new algorithm | 63 controls against independent permutation determinant constants |
| Adjugate and inverse refinement/count | wordReplacedRow_*, wordMaterializedAdjugate_*, wordMaterializedInverse_* | Same prime/capacity/reduction hypotheses as above | 45 inverse controls, 27 returned inverses |
| Returned inverse certificate and bound | wordMaterializedInverse_certificate | Original checker plus emitted bound; excluded costs remain | All returned control inverses pass inverseCheck |

All 27 named axiom checks use only standard axioms. Controls execute the existing
circuits at moduli 2,3,19 (iteration controls use 2 and 19); they check exact gate
counts and decoded values, not wall time. Matrix controls include empty matrices,
identity, zero and dense fixtures. Full source audit PASS 2205 at
`f8a63b4397073ea99218cdc72885dae85807f0b2` adds all 27 named laws and 12 generated
equations to PASS 2166, with no removals. All 15 completed logs were archived with
SHA-256 round-trip checks; receipt: `/workspace/scratch/word-matrix-complete-audit-delta.json`.
Source PR #6509 is merged. Pinned Lean 4.35.0 and
Mathlib revision in `lean/lake-manifest.json` are unchanged. No proof limits or
trust changes. Generic definitions are opened only in their own refinement/count
laws; consumers reuse those laws. Failed elaboration attempts and fixes remain in
the dated journal and scratch logs; no executed arithmetic mismatch occurred.

### Uniform multiplier arithmetic cost (2026-12-02)

`ECDLPMlogArithmeticCost` bounds the existing `Ex.mlE` expression's actual
`Ex.cost`. Its value remains the original `mlogN` by `eval_mlE`; no new
algorithm or expression syntax is introduced. The concrete endpoint applies to
every candidate `r <= n`, `L <= 10*n`, including rejected candidates. It assumes
the initial family `Ltop` value is already loaded in the store. Computing that
input, generating constants/programs and bit-machine execution remain excluded.

The next-level arithmetic has exact cost
`110+L*(108*G^3+132*G^4+18)+216*G^4+((12*G^3*L+11*G^4*L+24*G^4)/12)*(9*K+6)`.
For `K,G,L <= R`, this is at most `2000*(R+1)^6`.
Let `C(G,W)=2000*(G+W+1)^6+7*W+82+(W+1)*(4*G^4+6)`.
Under the existing weighted state bound
`Kb K0 d^2*L+2*d*G^4 <= W`, `Kb K0 d <= G`, and `48 <= K0`,
the actual recursive expression costs at most `d*(C(G,W)+4*d*G^4*(W+1))+1`.
The concrete candidate endpoint substitutes `d <= 10*n`,
`J=3*(48+10*n)^8`, and
`W=10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4`, giving a fixed polynomial in n.
No accepted-stage, DeepReq, or supplied execution-cost hypothesis is used.

The structures above are existing Ex/eval/cost, LP, and NetFamily.Spec. The
assembly probe applies the family endpoint to the concrete edge family; its
input contract comes from existing `chain_hyp1`. Missing generic components
were the exact LnE cost and additive mlE cost, built before their consumers.
The exact-cost law opens LnE's fixed arithmetic syntax once; the recursive cost
law opens only mlE's outer add/mul/let to sum child costs. Value semantics,
weighted-state decay and family size results are inherited as stated.

| Existing component | Inherited law / composition |
| --- | --- |
| LnE arithmetic | Existing Ex.cost clauses; exact formula, then numeric envelope |
| Weighted recursive state | N_step, Kb_mono, K_le_G |
| Recursive value-dependent charge | eval_mlE, mlogN_le, eval_tBE, tB_le |
| Family input contract | NetFamily.chain_hyp1; no accepted-stage premise |
| Uniform candidate bounds | Kb_ellStep_iter_le, ellOf_le, Xs_X4_le, Xs_pos, edgeFamily_spec |

| Claim | Declaration | Kind / limits | Receipt |
| --- | --- | --- | --- |
| Exact next-level source cost | Factoring.Aux.LnE_cost_exact | Generic law over existing LP and stores | Standalone proof; standard-only axioms; 4644 actual Lean cases |
| Degree-six next-level envelope | Factoring.Aux.LnE_cost_polynomial | Generic law; K,G,stored L <= R | Same controls and proof |
| Additive recursive source bound | Factoring.Aux.mlE_cost_polynomial | Generic law; weighted state and K0 >= 48 | Standalone proof; 120 actual Lean recursive cases |
| Family instance | NetFamily.mlE_family_cost | Existing Spec and loaded Ltop; construction excluded | Standalone proof, standard-only axioms |
| All bounded-search candidates | edge_mlE_cost_uniform | r<=n, L<=10*n; loaded Ltop; source cost only | Standalone proof, standard-only axioms |

All five named proofs pass; the integrated focused build passes 9721 jobs. Actual controls include zero-depth recursion,
varied register stores, K0=48/49 and depths through two; the LnE controls also
include natural division by zero. An independent C++ arithmetic model matches
all 4644 LnE exact-count/envelope cases. These are finite controls, not timing
or an end-to-end complexity result. Complete source audit for this new module
is pending against PASS 2205. Lean 4.35.0 and pinned dependencies are unchanged;
no new axioms, proof limits or native_decide. Generic laws are upstream candidates.
The next executed schedule component is `chainMax`; `W0n` geometric powers are
proof-side bounds and are not extra steps of the schedule evaluator.

## Outcome

The next useful move is not an unrestricted SAT sweep. It is a staged attempt to find a **compressible invariant of the exact boundary tensors** produced by the hashed prime-field ECDLP encoding. The first decisive study is a boundary-tensor flattening-rank census against topology-preserving rewired nulls. It can reject the most direct version of the low-rank hypothesis cheaply, and a positive result tells us which contraction engine to build.

The portfolio below turns the proposed workflow into six gated experiments plus one SAT/BDD triangulation study. Experiments 0–1 are the immediate work. The others are not authorized to consume benchmark budget until their predecessor gate passes.

## Portfolio

| ID | Experiment | Question | Decisive observable | Advance gate |
|---|---|---|---|---|
| E0 | Canonical IR equivalence and mutation gate | Can every compared network be regenerated, hashed, and replayed without changing its semantics? | Exact count, every interface-prefix count, least witness, mutation rejection | 100% round-trip equality and all declared mutations detected |
| E1 | Boundary-tensor rank census | Do natural hashed networks have lower balanced flattening rank than graph- and predicate-preserving rewired nulls? | Exact integer rank on admitted cuts; normalized rank growth | Held-out target/null gap and slope gap pass the frozen thresholds |
| E1S | SAT/BDD mechanism triangulation | Do exact Boolean solvers exploit the E1 signature, rather than merely receive a differently named input? | Complete solver work, peak state, and rank/work correlation on the same pairs | Same-sign natural/null effect in two frozen solvers and held-out rank/work association |
| E2 | Local Fourier and partition-rank census | Is any E1 compression explained by a stable local basis or predicate family? | Certified local ranks and composed factor dimensions | A composition certificate predicts at least 20% lower held-out exact work |
| E3 | Certified rewrite/order search | Can semantics-preserving rewrites expose that invariant and lower exact contraction cost? | Exact operations, peak live states, equivalence certificates | At least 2x held-out improvement on the three largest sizes, plus a lower growth slope |
| E4 | Structure-specific exact contraction engine | Does a rank/Fourier-aware engine beat the strongest exact baseline on the same IR? | Exact semiring/bit operations and peak bytes; wall time secondary | At least 2x operations and memory on the two largest held-out sizes, all answers equal |
| E5 | End-to-end relation oracle | Does the mechanism survive relation extraction, failures, verification, and linear algebra? | Complete relation yield and fully priced work | Improvement on four increasing sizes and an unseen target; still no asymptotic claim |

The machine-readable cards are in [`experiment-matrix.json`](experiment-matrix.json). E1 has a narrative preregistration in [`PROTOCOL.md`](PROTOCOL.md) and a schema-valid draft record in [`protocol.draft.json`](protocol.draft.json).

## Why E1 comes before solver search

SAT, tensor contraction, BDDs, variable elimination, and algebraic elimination are different ways of exploiting repeated low-dimensional messages. A solver race can show that one implementation wins on a ladder; it usually does not identify the reusable mathematical reason. E1 asks directly whether the natural network's boundary tensors occupy a smaller space than a close null. E1S then gives the SAT hypothesis a fair test on exactly those paired instances: parsimonious CNF/CNF-XOR exports, two pinned solvers, full setup and verification work, and a preregistered rank/work association.

The null changes only the global wiring of interior ports while preserving the vertex predicates, vertex degrees, edge count, interface, local evaluation code, cut width, and each vertex's cut-degree profile. Conditioning on a preregistered solution-count stratum prevents a trivial “one family is mostly unsatisfiable” explanation. This does not make the null uniquely correct; the report must show both conditioned and unconditioned panels.

## Immediate implementation status

1. **Implemented:** a canonical, versioned network IR with stable edge/port ordering, interface order, pins, predicate semantics, and provenance.
2. **Implemented on tiny controls:** exact IR round trip and all five E0 mutations. See [`E0_IMPLEMENTATION.md`](E0_IMPLEMENTATION.md).
3. **Implemented 2026-11-01:** the exact `tensor-census` core materializes the boundary tensor for an explicit canonical vertex cut and computes fraction-free integer ranks. See [`E1_IMPLEMENTATION.md`](E1_IMPLEMENTATION.md).
4. **2026-11-01 follow-up:** production semantic cuts and an exact equality-
   signal quotient are now implemented. Four frozen natural cells and two null
   families are retained in
   [`../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md`](../prime_ic_elimination_20261101/RANK1_QUOTIENT_RESULT.md).
   The legacy raw-edge contractor is infeasible even on F5; minimal typed
   rewiring leaves conditioned ranks unchanged, while arbitrary rewiring still
   lacks an exact projected model counter. The full E1 protocol remains draft.
5. **Kernel-checked 2026-11-01:** a nonzero-minor certificate gives a finite rank lower bound and forces the dimension of every exact linear separator factorization; a uniform exponential family lemma would force exponential work in that architecture. See [`RIGOROUS_BOUNDS.md`](RIGOROUS_BOUNDS.md).
6. **Derived 2026-11-18:** the encoding-independent slot relation cannot satisfy that exponential rank hypothesis uniformly over all seeds or with nonnegligible probability under the source threshold: its rank is at most its decomposition count and the expected count is below two. An exceptional selected seed sequence is not excluded. The low-level BTNIR edge-flattening family remains separate and open. Claim records have unverified PCC standing. [pcc:unverified] See [`SEMANTIC_RANK_BOUND.md`](SEMANTIC_RANK_BOUND.md).
7. **Kernel-checked 2026-11-18:** the semantic rank/count premises alone do not imply the no-subexponential-ECDLP goal. Lean now states the parameterized goal, checks the sufficient exponential-work bridge, and supplies a countermodel to the unsupported implication. This does not assert a real fast ECDLP solver. [pcc:unverified] See [`NO_SUBEXPONENTIAL_ECDLP_GOAL.md`](NO_SUBEXPONENTIAL_ECDLP_GOAL.md).
8. **Kernel-checked 2026-11-18/19:** polynomial universal simulation of a vanishing fixed-arity work family gives one subexponential work bound, a fixed numerator divided by arity remains vanishing after any fixed polynomial simulation degree, and the dense row bound gives the exact natural inequality behind numerator `3`. The capped-repetition tail has an exact geometric sum, the corrected first-moment plus factor-12 Markov composition gives an explicit `1/12` joint coverage event, a near-uniform sampler loses at most the squared distortion on any pair event, and characteristic-polynomial root counting plus bounded residue injection leaves at least `7/8` good planted shifts. The exact pinned upstream v2 modules additionally check the concrete row collector, adaptive cap bound, tag surjectivity, prime-power generation and the uniform-generator trial expectation, transcript independence, prime-power block invertibility, planted kernels, the finite round-failure budget and successful-round correctness. A second checked recovery route applies Mathlib's verified Bird determinant to every adjugate cofactor and proves that the resulting executable `ZMod` formula equals the nonsingular matrix inverse under a unit determinant. Every recurrence state is now materialized in an array-backed vector; an instrumented scalar model proves the exact per-entry count, a `4(n+1)^4` determinant budget, and a `4(n+1)^6` all-cofactor budget. Substituting that executable inverse into the upstream `(-R B⁻¹ | I)` construction now satisfies both planted-kernel laws; the exact `Ttop`, `Rint`, `nu`, `ZMod q` adapter is checked locally, and the numerator-6 natural-power bound is checked. Kaarelson's unrestricted dense Theorem 5 claims the required fixed-arity ECDLP family with exponent `3/m + o(1)`, so sparse recovery is not required for the qualitative diagonal; it is needed only for the sharper planted numerator `2`. Applying either dense route to prime-field ECDLP still depends on curve-specific character and energy sums, oracle/coverage binding, an identity-inclusive instantiation of the sampler transfer, operand bit costs and integration into the external pinned source tree, the remaining expected-time assembly, and universal-machine specialization. [pcc:unverified] See [`FIXED_ARITY_DIAGONAL.md`](FIXED_ARITY_DIAGONAL.md).
9. **Kernel-checked 2026-11-19:** the exact-pin standalone project
    [`lean-zsmul-torsion/`](lean-zsmul-torsion/) proves the parity-safe
    group-law bridge `n • P = 0 -> ΨSq n (x(P)) = 0`, including even indices.
    It pins the open Mathlib PR #41197 contributor fork exactly; upstream or
    main-project dependency integration was still open at this checkpoint and
    is closed by item 14 below. This removes the general
    torsion-to-division-polynomial obligation, but not Semaev construction,
    curve-specific estimates, collection/runtime assembly, or the final
    subexponential theorem. [pcc:unverified]
10. **Kernel-checked 2026-11-19:** the production canonical recursive Semaev
    family is now integrated into the exact upstream dilation interface.
    Lean proves coefficient base change, descent of zero-sum vanishing from
    algebraic closure to the base field, simultaneous-scale evaluation,
    tuple-independent structural degree control, the explicit closed bound
    `deg S_(2m)(s t) ≤ (2m) * 2^(2m-2)`, and that every exact upstream bad
    dilation is a root at `u⁻²`. Thus uniform nonzeroness on nontrivial tuples
    is the sole remaining family-specific premise in the Semaev
    `DilationNondeg` bridge. An exhaustive coefficient audit of `S4(st)`
    over every smooth short curve over F5, F7, and F11 found zero nontrivial
    identically-zero specializations; this is bounded evidence, not an
    all-field or all-arity proof. Full subexponential ECDLP is not established.
    [pcc:unverified]
11. **Kernel-checked 2026-11-19:** the first nonzeroness arithmetic layer is
    explicit. A nontrivial tuple has an odd value fibre; every assignment of
    point signs `±1` leaves a nonzero signed coefficient of absolute value at
    most `2m`. A direct endpoint now extracts a Galois-projected coefficient
    that stays nonzero modulo `p` when `|Gamma| * 2m < p`. In the cubic-CM
    branch a second direct endpoint proves the projected Eisenstein scalar
    nonzero under `3(|Gamma| * 2m)^2 < p`. The function-field relation and
    torsion-coordinate contradiction remain open.
    [pcc:unverified]
12. **Kernel-checked 2026-11-19:** canonical Semaev vanishing over an
    algebraically closed field now yields occurrence signs `±1` for any
    chosen lifts of the x-coordinates. The relation is regrouped over the
    tuple's finite image without assuming the ambient function field finite;
    for a nontrivial tuple, one grouped coefficient is nonzero and has
    absolute value at most the arity. Injectivity of elliptic-curve point base
    change now descends the signed relation from an algebraic closure to any
    field where the chosen lifts already exist. Canonical roots in the
    explicit splitting field and the ordinary Kummer projector are also
    composed: a nontrivial vanishing tuple yields a bounded nonzero
    coefficient whose Galois-cardinality multiple annihilates its canonical
    point. Under `|Gamma| * arity < p`, the same scalar is now proved nonzero
    in every characteristic-`p` coefficient field, giving the exact
    nonzero-index/torsion input pair for `ΨSq`. The production-pin
    torsion-to-`ΨSq` implication remains open. In the cubic-CM branch, one
    equivariant relation now generates all Galois twists; equality of the
    partner x-coordinate with the CM image constructs the `±` sign and the
    Eisenstein norm-torsion relation.
    [pcc:unverified]
13. **Kernel-checked 2026-11-20:** the concrete prime-field `A = 0` interval
    instantiation is composed. Canonical roots are proved nonsingular and
    Galois-equivariant, repeated quadratic factors are proved to have a
    Galois splitting field without a false injectivity premise, the interval
    collision constructs the transported cubic-CM endomorphism and its orbit
    relation, and canonical Semaev vanishing supplies the one ordinary signed
    point relation. Under
    `3 * (|Gal| * (n + 3))^2 < p`, the resulting Eisenstein index is proved
    nonzero in `ZMod p` while its integer action annihilates the selected
    canonical point. The automorphism group is injectively encoded by one
    fixed-root bit per selected quadratic root, proving
    `|Gal| <= 2^(n + 3)` even with repeated radicands; consequently the
    arity-only condition `3 * (2^(n + 3) * (n + 3))^2 < p` is sufficient.
    The final uniform endpoint now splits classically between pairwise
    nonsquare products (ordinary Kummer projection) and an existing square
    pair (cubic-CM projection), returning a canonical point with a nonzero
    integer torsion index modulo `p` in either case. This closes the `A = 0`
    Semaev-to-nonzero-torsion branch. At this checkpoint the production
    torsion-to-division-polynomial integration was still open; item 14 closes
    it. Relation yield, expected-runtime assembly, and a subexponential ECDLP
    theorem remain open.
    [pcc:unverified]
14. **Kernel-checked 2026-11-20:** the parity-complete scalar-multiplication
    formula from Mathlib PR #41197 is rebased onto the production Mathlib pin
    as an exact source overlay. Lean now proves both affine and Jacobian
    `n • P = 0 -> ΨSq n (x(P)) = 0`, transports the canonical short-cubic
    curve back to its constant prime-field model, and proves that the embedded
    function-field variable stays transcendental in the quadratic splitting
    field. Consequently every nonzero-scale canonical point has no torsion
    index that is nonzero modulo `p`, and
    `zmodCanonicalSemaevInterval_ne_zero` rules out canonical Semaev vanishing
    under the explicit bound
    `3 * (2^(n + 3) * (n + 3))^2 < p`. The final production build completes
    9,136 jobs and the repository proof gate reports
    `PASS 461 thm 0 trusted`. This closes the concrete `A = 0` canonical
    nonvanishing branch, not relation-yield/energy estimates,
    oracle-to-coverage binding, expected-runtime assembly, universal-machine
    bit-cost specialization, or a subexponential ECDLP algorithm.
    [pcc:unverified]
15. **Kernel-checked 2026-11-20:** the canonical nonvanishing argument now
    handles arbitrary repeated tuple values and reaches the exact production
    dilation interface. The tuple is regrouped over its finite image; a
    surviving bounded coefficient is handled either by a chosen-term Kummer
    projector, which permits collisions among all unchosen radicands, or by
    the cubic-CM pair projector. Lean proves the resulting function-field
    Semaev evaluation nonzero, transfers that fact to the actual
    simultaneous-scale polynomial, proves
    `canonicalDilationPolynomial 0 B m t != 0` for every upstream nontrivial
    interval tuple, and constructs `ECDLP.L49.DilationNondeg` with explicit
    degree `(2m) * 2^(2m-2)`. This certificate is composed with the exact
    upstream `avg_energy_dil` theorem. The concrete dilation fibre count is
    then proved equal to the upstream factor-base cardinality. Combining its
    exact first moment with Markov's inequality gives a set containing at
    least one twelfth of all nonzero dilations on which the factor base has
    size at least `|T|/2` and the energy is below `12 * meanBound`. For
    `12n < |T|`, the generic-coverage inequality and the checked dilation
    transport map give at least
    `(f^(n+1)/2)^2 / (12 * meanBound)` original-curve points with a nonempty
    generic decomposition. For the minimal-root factor base, Lean additionally
    proves `Mdil <= C_n * p` for the explicit fixed-arity constant
    `C_n = (2n+1)!! * 8^(n+1) + 4 * D_n * 16^(n+1)` and
    `D_n = 2(n+1) * 2^(2(n+1)-2)`. Each good dilation consequently covers at
    least the fixed fraction `1 / (48 * 4^(n+1) * C_n)` of the field-sized
    scale. Thus canonical nonvanishing, average energy, and an explicit
    constant-density coverage fraction are closed for the bounded `A = 0`
    family. Lean now also proves that dilation preserves the concrete
    factor-base cardinality, canonically enumerates it by `Fin f`, converts
    every checked decomposition into exact row labels, and proves that the
    resulting stateless oracle accepts exactly the bounded coverage set and
    that every returned row sums to its query. The production endpoint
    `zmodCanonical_oneTwelfth_labeled_oracle_coverage` packages label
    dimension, explicit acceptance density, and the collector's `hOrc`
    equation simultaneously. `CollectorBinding` now imports the separately
    pinned v2 package, supplies its history-uniform `hcG` and exact `hOrc`
    premises, normalizes any accepted-point lower bound to
    `c = lower / |E(F_p)|` with `0 <= c <= 1`, and applies the actual
    `ECDLP.L116.cap_bound` adaptive Chernoff theorem. The targeted build
    completes 9,151 jobs and the repository proof gate reports
    `PASS 498 thm 0 trusted` across ten tracked modules. This closes the
    semantic label/coverage-to-cap composition, but the oracle is defined by
    finite choice and is not an executable cost theorem. Realizing it by the
    pinned decomposition machine with a preserved bit-time bound,
    independent-relation and restart assembly, and bit-complexity
    specialization remain open; no subexponential ECDLP algorithm is yet
    proved. [pcc:unverified]
16. **Kernel-checked 2026-11-28:** `MachineOracleBridge` now closes the finite
    positive-interval/half-open-machine mismatch. Removing the last
    x-coordinate deletes at most two curve points, hence at most
    `2(n+1)f^n` of the full `(n+1)`-tuple space. The surviving nonidentity
    coverage is bounded below by full coverage minus that explicit loss and
    one target. The original pulled-back coverage count is proved equal to
    coverage on the dilated curve, every surviving minimal-root decomposition
    yields a nonempty canonical `ECDLP.strings` language. Output-soundness
    lemmas additionally prove that the `lexLeast` value computed by the
    upstream `L104` fixed-arity subexponential machine is an actual member of
    that language.
    An explicit corollary preserves half of any real coverage lower bound once
    the displayed endpoint loss is at most half that bound. The targeted build
    completes 9,669 jobs and the full proof gate reports
    `PASS 517 thm 0 trusted`. A reproducible one-token compatibility overlay
    marks upstream `L35_Challenge.strings` noncomputable under Lean 4.35; it
    changes no theorem. At this checkpoint, output-to-label decoding with the machine cost,
    independent-row success/restarts, and the final expected bit-time theorem
    remain open, so this is not yet a proved subexponential ECDLP algorithm.
    [pcc:unverified]
17. **Kernel-checked 2026-11-29:** `MachineLabelBridge` closes the functional
    output-to-row gap. A strict executable parser reads the upstream
    big-endian x blocks and sign bits, rejects malformed or trailing input,
    and returns direct `Fin (2B)` labels `2*x+sign`. Exact round-trip theorems
    cover individual blocks and the complete flattened witness. For every
    actual `lexLeast = some s` output, `decodeMachineLabels_of_lexLeast`
    produces `n+1` labels whose semantic short-Weierstrass points sum exactly
    to the queried target; `canonicalDecTupleLabels_sum` is the corresponding
    v2 collector row equation, with no arbitrary factor-base ranking.
    `lake build MachineLabelBridge` completes 9,670 jobs and the corrected
    staged-source proof gate reports `PASS 545 thm 0 trusted`.
    The pinned `TM2ComputableInTime` API has no checked machine-composition
    theorem, and `pointOfCanonicalLabel` remains a semantic point map, so
    parser/reconstruction bit-time composition, independent rows/restarts,
    recovery, and the final expected-time theorem remain open. [pcc:unverified]
18. **Kernel-checked 2026-11-29:** `MachineLabelRecode` removes the parser
    machine-composition obligation. The upstream output bits are already the
    canonical fixed-width coordinate/sign code, so `recodeTM2Output` reuses
    the same finite machine and the same `time` function definitionally.
    `ParsedMachineWitness` stores the original bits and their strict parsed
    coordinate/sign list; its code has a checked executable left inverse and
    is injective. Every genuine member of `ECDLP.strings` passes the
    self-describing parser, whose positive arity and total bit length recover
    the coordinate width. The exact code equality
    `encodeParsedMachineOutput_parsedLexLeast` then yields
    `parsed_decomposition_machine_subexponential`: the structured output has
    the upstream `2^(L/k)`-for-every-`k` bound without an added step.
    `parsedLexLeast_row_sound` then binds every successful structured output
    directly to the earlier `Fin (2B)` labels and exact target-sum equation.
    `lake build MachineLabelRecode` completes 9,671 jobs and the staged-source
    proof gate reports `PASS 576 thm 0 trusted`. This closes machine-time
    preservation for output decoding under the checked encoding, not the
    independent-relation/restart theorem, explicitly costed point
    reconstruction and recovery, or the final expected bit-time ECDLP
    theorem. [pcc:unverified]
19. **Kernel-checked 2026-11-29:** `MachineCollectorBridge` replaces the
    semantic finite-choice oracle at the collector boundary with the actual
    structured machine output and direct label decoder. Every decoded row
    satisfies the exact target-sum equation. The oracle rejects the identity
    explicitly because the upstream coordinate encoder uses `(0,0)` both for
    infinity and potentially for an affine point. Endpoint-removed semantic
    coverage is contained in machine acceptance uniformly over every history,
    which discharges the acceptance premise of the pinned history-dependent
    `L116.cap_bound`. `lake build MachineCollectorBridge` completes 9,672 jobs
    and the staged-source proof gate reports `PASS 587 thm 0 trusted`. This
    closes the machine-output-to-collector substitution, not the complete
    round/restart assembly, point and recovery bit costs, or the final expected
    bit-time theorem. [pcc:unverified]
20. **Kernel-checked 2026-11-29:** `MachineRoundBridge` packages the actual
    structured machine collector as the concrete pinned v2 `RoundSpec`.
    Positivity of the prime-field root base supplies its default label tuple,
    so no extra inhabitance hypothesis remains. The adaptive cap is first
    restated on this round's own `Acc` event and then summed over the full
    finite `[0,ν₀) × tags` space: nonaccepting pairs times
    `exp((2B+s)/4)` are at most `ν₀·|A|^draws`. This is the same paired space
    consumed by the checked round-failure theorem. `lake build
    MachineRoundBridge` completes 9,674 jobs and the staged-source proof gate
    reports `PASS 592 thm 0 trusted`. Combining the acceptance, planted-block,
    and lattice-generation terms into a positive success bound, retry
    expectation, explicit bit costs, and the final ECDLP theorem remains open.
    [pcc:unverified]
21. **Kernel-checked 2026-11-29:** `MachineFailureBound` combines the actual
    paired machine-acceptance cap with the pinned `L114.round_failure_le`
    planted-block and local-lattice terms. The resulting theorem bounds the
    exact three-event failure set by
    `total/exp((2B+s)/4) + |I|·2B·|Ω| +
    (sum_i 1/D_i)·ν₀·|Ω|`. It introduces no independence premise: the latter
    two terms come directly from the checked union/counting theorem, and the
    first follows by division by the strictly positive exponential. `lake
    build MachineFailureBound` completes 9,675 jobs and the staged-source
    proof gate reports `PASS 602 thm 0 trusted`. A strict normalized parameter
    inequality giving positive success, successful-round output composition,
    retry expectation, explicit bit costs, and the final ECDLP theorem remain
    open. [pcc:unverified]
22. **Kernel-checked 2026-11-29:** `MachinePositiveSuccess` normalizes the
    exact failure budget and proves that
    `exp(-(2B+s)/4) + |I|·2B/ν₀ + sum_i 1/D_i < 1` makes the failure finset
    strictly smaller than `[0,ν₀) × tags`. It then extracts concrete `ν < ν₀`
    and tags for which the actual machine round accepts, the planted block is
    nonsingular at every selected large prime, and every `GoodAt` lattice
    premise of `L114.round_output` holds. The proof checks the equality between
    the powered tag cardinality and the function-space cardinality and uses no
    independence premise. `lake build MachinePositiveSuccess` completes 9,676
    jobs and the staged-source proof gate reports `PASS 606 thm 0 trusted`.
    Instantiating the strict inequality on an asymptotic parameter family,
    Howell/CRT and small-prime output composition, retry expectation, explicit
    bit costs, and the final ECDLP theorem remain open. [pcc:unverified]
23. **Kernel-checked 2026-11-29:** `MachineParameterSchedule` substitutes the
    pinned production theorem `ECDLP.L116.genBound_primePow` into the actual
    machine-round success theorem. The explicit finite conditions
    `s >= 4`, `4*|I|*(2B) <= nu0`, and
    `8*|I| <= ell_i^(s-3)` imply the normalized budget is strictly below one:
    the exponential term is below `1/2`, while the sample and lattice terms
    are each at most `1/4`. With `D_i = ell_i^(s-3)/2`, positivity and every
    selected `GenBound` premise are discharged and an actual successful
    machine round is extracted. `lake build MachineParameterSchedule`
    completes 9,685 jobs and the staged-source proof gate reports
    `PASS 610 thm 0 trusted`. This is not yet an asymptotic existence theorem
    for curve-order prime factors. The hypotheses `nu0 <= ell_i`, actual
    factor-base coverage and draws, Howell/CRT and small-prime output,
    restart expectation, and all bit costs remain open. [pcc:unverified]
24. **Kernel-checked 2026-11-29:** `MachineRoundOutput` composes the explicit
    prime-power schedule with the pinned `ECDLP.L114.round_output` theorem.
    It extracts a concrete successful shift and tag function, then proves that
    every local-result function satisfying the selected-prime `HowellSpec`
    and complementary Pohlig--Hellman residue condition makes `runFinal`
    return `some o` with `o • P = Q`. Acceptance and selected planted-block
    nonsingularity remain in the conclusion. The theorem does not manufacture
    Howell or PH results: their exact executable specifications remain visible
    premises. `lake build MachineRoundOutput` completes 9,686 jobs and the
    full proof gate reports `PASS 611 thm 0 trusted`. Executable local solvers,
    retry expectation, curve-family coverage, and complete bit costs remain
    open. [pcc:unverified]
25. **Kernel-checked 2026-11-29:** `MachinePrimeOrderSchedule` specializes the
    selected factor system to `Fin 1`, with `q = ell = N`, exponent one,
    selected set `univ`, and `nu0 = 8B`. For prime `N`, the two arithmetic
    conditions `8B <= N` and `s >= 4` discharge nonzeroness, prime-power
    identity, cofactor/coprimality, the sample budget, and
    `8 <= N^(s-3)`. The conclusion also returns pairwise coprimality and
    `N = product q_i` explicitly for later CRT composition, plus an accepted
    shift, selected-block nonsingularity, and the unique `GoodAt` premise.
    `lake build MachinePrimeOrderSchedule` completes 9,686 jobs and the final
    proof gate reports `PASS 612 thm 0 trusted`. Coverage/draws, executable
    Howell reduction, retry expectation, and complete bit costs remain open.
    [pcc:unverified]
26. **Kernel-checked 2026-11-29:** `MachinePrimeOrderOutput` composes the
    singleton prime-order schedule directly with the pinned final-output
    theorem. Because the selected set is all of `Fin 1`, the complementary
    Pohlig--Hellman branch is discharged by contradiction. One explicit
    `HowellSpec` result for the unique block is therefore sufficient to obtain
    `runFinal q P Q res = some o` and `o • P = Q`, while retaining the
    concrete accepted shift, tags, and unique-block nonsingularity witness.
    `lake build MachinePrimeOrderOutput` completes 9,688 jobs and the staged
    full proof gate reports `PASS 613 thm 0 trusted`. The theorem does not
    implement Howell reduction; coverage/draw instantiation, retry
    expectation, executable local-solver cost, and complete bit complexity
    remain open. [pcc:unverified]
27. **Kernel-checked 2026-11-29:** `MachinePrimeHowell` implements the
    prime-order specialization of the paper's Howell recovery lemma. Over the
    field `ZMod N`, two executable pivot projections replace the general
    prime-power valuation reduction. Lean proves that each pass preserves
    exactly the previous row span intersected with one zero-coordinate
    hyperplane, that the final `-r₂/r₃` output satisfies the pinned
    `HowellSpec`, and that `none` is complete. The final theorem plugs this
    solver into `MachinePrimeOrderOutput`, so no local-recovery certificate
    remains as a premise. The source performs three scans and two fixed-width
    row projections, hence `O(s)` field operations and
    `O(s * poly(log N))` bit operations with standard `ZMod N` arithmetic.
    Correctness is kernel-checked; the bit-cost statement is a source-level
    arithmetic bound, not a Lean machine-cost theorem. `lake build
    MachinePrimeHowell` completes 9,689 jobs and the staged proof gate reports
    `PASS 637 thm 0 trusted`. Coverage/draw instantiation, retry expectation,
    and the relation-generation bit-cost theorem remain open.
    [pcc:unverified]
28. **Kernel-checked 2026-11-29:** `MachinePrimeRetry` strengthens the actual
    prime-order machine schedule to a quantitative finite-seed bound. Under
    `s >= 8`, `16B <= N`, and the existing stated coverage/draw hypotheses,
    the checked three-event failure union occupies strictly less than half of
    the `(nu,tags)` seed space. Therefore at least half the seeds are
    successful. For fresh independent retries, Lean proves the exact
    geometric tail and expected retry count `total / successful <= 2`.
    Separate pointwise theorems prove that every seed in this same successful
    event runs the executable Howell and final checker to an output `o` with
    `o • P = Q`. `lake build MachinePrimeRetry` completes 9,690 jobs and the
    staged proof gate reports `PASS 645 thm 0 trusted`. The theorem is
    conditional on the explicit coverage/draw hypotheses; their uniform
    curve-family instantiation and complete per-round bit cost remain open.
    [pcc:unverified]
29. **Kernel-checked 2026-11-29:** `MachinePrimeCoverage` instantiates the
    prime-order machine's coverage fraction and draw inequality on the checked
    canonical `A = 0` dilation family. At least one twelfth of nonzero
    dilations inherit the full decomposition lower bound. The exact endpoint
    and identity loss is bounded uniformly using `|FB| <= 2|T|`. Writing
    `D = 48*4^(n+1)*C_n`, the minimal-root gap implies the needed loss budget
    whenever
    `2^(n+1) * 2D * (2(n+1)2^n+1) <= |T|`. The surviving machine density is
    `1/(6D)`, and the integer schedule `12D(2B+s)` satisfies the draw
    inequality exactly. The
    elementary `#E(F_p) <= 2p+1 <= 3p` bound is sufficient, so no Hasse
    approximation is introduced. `lake build MachinePrimeCoverage` completes
    9,691 jobs and the staged proof gate reports `PASS 655 thm 0 trusted`.
    This closes coverage/draw instantiation for this family, not the
    growing-arity cost theorem or a subexponential ECDLP result.
    [pcc:unverified]
30. **Kernel-checked 2026-11-29:** `MachinePrimeCoverageGrowth` bounds the
    exact energy constant by `(1024(n+2))^(3(n+1)+3)`, the coverage
    denominator by `(1024(n+2))^(4(n+1)+4)`, and the complete sufficient
    root threshold by `(1024(n+2))^(6(n+1)+6)`. It then proves that
    `((1024(n+2))^(6(n+1)+6))^(n+1) < p`, together with root coverage
    `p <= |T|^(n+1)`, forces the required root-size condition. Thus the
    checked coverage-side field requirement has logarithm `O(n^2 log n)` and
    is compatible with `n` below the square-root-log scale. `lake build
    MachinePrimeCoverageGrowth` completes 9,692 jobs and the staged proof gate
    reports `PASS 661 thm 0 trusted`. This is a sufficient, nonoptimal
    envelope. It does not prove the growing-arity oracle or total bit cost.
    [pcc:unverified]
31. **Kernel-checked 2026-11-29:** `GrowingArityQuantifierGap` formalizes the
    distinction between a subexponential theorem for every fixed arity and a
    theorem after substituting a growing arity. A concrete cost family
    `cost(m,L)=2^m` is pointwise subexponential for every `m`, while its
    diagonal `m=L` is not; hence the quantifier order of the pinned
    `subexponentialRate_all` theorem alone cannot justify a growing schedule.
    The module also proves a positive bridge: a uniform binary-exponent bound
    whose exponent is sublinear after schedule substitution implies the
    required diagonal `2^(L/k)` rate, with the multiplicative constant made
    explicit. The countermodel is about logical implication only and is not a
    lower bound for the actual ECDLP machine. The pinned paper's Proposition
    7.2 supplies such uniformity only conditionally on (E) and (N); formalizing
    and verifying that uniform engine bound remains the next engine-side
    obligation. `lake build GrowingArityQuantifierGap` completes 9,693 jobs,
    and the staged proof gate reports `PASS 664 thm 0 trusted`.
    [pcc:unverified]
32. **Kernel-checked 2026-11-29:** `UniformScheduleBalance` proves the exact
    schedule arithmetic behind a uniform engine theorem. For the exponent
    template
    `A*(mL/r(L)^2) + B*(L/m) + H*(L/r(L))`, substituting `m=r(L)` gives
    `(A+B+H)*(L/r(L))`. If `r(L)` eventually dominates every fixed multiple
    of `A+B+H`, Lean proves the exponent is eventually below `L/k` for every
    `k`, absorbs the finite prefix into an explicit sum constant, and applies
    the uniform-exponent bridge to obtain the all-length scheduled
    `C_k*2^(L/k)` bound. The result is exact natural-number arithmetic and
    keeps the uniform cost estimate as a premise; it does not formalize or
    discharge paper assumptions (E) and (N). `lake build
    UniformScheduleBalance` completes 9,694 jobs, and the staged proof gate
    reports `PASS 670 thm 0 trusted`. [pcc:unverified]
33. **Kernel-checked 2026-11-30:** `UniformEngineCertificate` formalizes the
    exact eventual, uniform-in-arity certificate required by the growing
    diagonal: one threshold works for every `2 <= m <= L`. Together with
    eventual schedule admissibility and scheduled exponent sublinearity, Lean
    absorbs the exceptional finite prefix into an explicit sum and proves the
    global `C_k*2^(L/k)` bound. A primary-source audit located the public
    Anthropic proofs `groupingExplicit` and `recursionSolves`: their constants
    are genuinely uniform in the network/arity inputs, the pinned source was
    rebuilt locally in 4,399 jobs, and `#print axioms` reports only `propext`,
    `Classical.choice`, and `Quot.sound`. This validates the abstract engine's
    quantifier order, not its ECDLP instantiation. The missing theorem remains
    a uniform adapter from the ECDLP network and assumptions (E)/(N) to the
    engine hypotheses and an explicit exponent, followed by total-cost
    composition. See
    [`UNIFORM_ENGINE_SOURCE_AUDIT.md`](UNIFORM_ENGINE_SOURCE_AUDIT.md).
    `lake build UniformEngineCertificate` completes 9,695 jobs, and the full
    staged proof gate reports `PASS 672 thm 0 trusted`.
    [pcc:unverified]
34. **Source-checked 2026-11-30:** the complete dependency closure of
    `ExplicitCost.GroupingLemma` and `CountedRecursion.Main` now builds jointly
    on Lean 4.35.0 with pinned mathlib. Both theorem declarations are unchanged,
    the 4,534-job build passes, and their axiom sets remain exactly `propext`,
    `Classical.choice`, and `Quot.sound`. The portable 54-file source patch,
    verifier and retained replay receipt are in
    [`lean435_port/`](lean435_port/). [pcc:unverified]
35. **Kernel-checked 2026-11-30:** `ECDLPAdapterCost` closes the generic
    phase-composition step. Three eventual uniform phase bounds—engine,
    relation/linear algebra, and recovery/verification overhead—plus the
    checked half-density retry theorem give an expected-work envelope of
    twice the one-round cost. Lean proves this envelope is bounded by the
    three phase exponents plus exactly three exponent bits, then specializes
    the result to `PaperBalancedExponent` and the growing schedule. The final
    theorem returns the supplied semantic-correctness proposition together
    with the `C_k*2^(L/k)` cost result; it does not construct that semantic
    proof or instantiate the phase bounds. `lake build ECDLPAdapterCost`
    completes 9,696 jobs, and the full scoped proof gate reports
    `PASS 689 thm 0 trusted`. See
    [`UNIFORM_ENGINE_SOURCE_AUDIT.md`](UNIFORM_ENGINE_SOURCE_AUDIT.md).
    [pcc:unverified]
36. **Kernel-checked 2026-11-30:** `ECDLPConcreteNetworkAdapter` proves that
    the pinned clamped prime-field edge network computes the checked ECDLP
    edge count for every positive arity. It exposes the exact bounds
    `828(r+1)Xs(n)^2` nodes and `1544832(r+1)Xs(n)^4` total weight, proves all
    five node expressions cost at most `PB 200 V`, and lifts the hidden
    witness in `uniCF_cost'` to one arity-independent long-engine coefficient
    `200(4·4096^200)^4` with degree `4808`. The lookup threshold is uniformly
    at most `(4·1544832^4+22)(V+1)^4` when `r ≤ inputLength ≤ V`.
    A monolithic `engFullH` wrapper proof was not accepted: repeated attempts
    reached Lean's deterministic kernel limit and 10–15 GB resident memory,
    so no full-wrapper or `ECDLPAdapterCostCertificate` instantiation is
    claimed. `lake build ECDLPConcreteNetworkAdapter` completes 9,697 jobs;
    the full scoped proof gate reports `PASS 695 thm 0 trusted`, and the five
    audited public theorems use only `propext`, `Classical.choice`, and
    `Quot.sound`. [pcc:unverified]
37. **Kernel-checked 2026-11-30:** `ECDLPFullEngineEnvelope` factors the
    previously intractable wrapper proof by branch and proves the complete
    concrete `engFullH` runtime is at most `ConcreteFullEngineEnvelope V`,
    with one arity-independent coefficient and degree `4808`, whenever
    `r ≤ inputLength` and `UniReq V inputLength`. It then proves the actual
    fixed-arity runtime statement `∀r ∀k ∃C`, not merely an abstract cost
    interface. Expanding the production requirements gives a matching
    necessary lower bound: any `UniReq (2^Z) n` has
    `20532(r+1)Xs(n)^3 ≤ Z`; hence a balanced upper bound
    `Z ≤ c·n/(r+1)` forces
    `20532(r+1)^2Xs(n)^3 ≤ c·n`. This identifies the exact growing-arity
    upper-bound obligation and prevents the fixed-family theorem from being
    misused as a uniform theorem. `lake build ECDLPFullEngineEnvelope`
    completes 9,698 jobs; the audited public theorems use only `propext`,
    `Classical.choice`, and `Quot.sound`, and the full scoped proof gate
    reports `PASS 705 thm 0 trusted`. [pcc:unverified]
38. **Kernel-checked 2026-11-30:** `GrowingArityDiagonalSchedule` exposes the
    production exponent as the choice-free formula
    `16*(edgeFamily r).Zu L+127`, proves it satisfies `UniReq`, and defines an
    executable bounded-search schedule that selects the largest `r ≤ L`
    meeting all exponent requests through stage `r`. Lean proves this schedule
    eventually reaches every fixed arity and that the actual complete
    `engFullH` runtime along it is `C_k*2^(L/k)` for every `k ≥ 1`. The
    exponent and schedule definitions have no `Classical.choice` dependency;
    the asymptotic proofs use the standard Mathlib axiom set. This is a
    rigorous growing-arity bound for the complete engine phase. Relation
    collection, linear algebra, recovery, verification, and semantic
    end-to-end composition remain separate. `lake build
    GrowingArityDiagonalSchedule` completes 9,699 jobs and the full scoped
    proof gate reports `PASS 721 thm 0 trusted`. [pcc:unverified]
39. **Kernel-checked 2026-11-30:** `ECDLPScheduledAdapter` removes the
    unnecessarily strong all-arities-uniform engine premise from the final
    cost composition. Three phase costs that are independently
    subexponential on `ProductionGrowingSchedule` remain subexponential after
    summation and the exact two-retry charge. Instantiating the engine field
    with `ConcreteExplicitEngineCost` leaves exactly four named obligations:
    scheduled relation/linear-algebra cost, scheduled arity/value-bound setup
    plus recovery/verification cost, complete semantic correctness, and
    seed-independent round charging.
    The arithmetic bridge uses only `propext`; its concrete instantiation uses
    the standard Mathlib axiom set. `lake build ECDLPScheduledAdapter`
    completes 9,700 jobs and the full scoped proof gate reports
    `PASS 727 thm 0 trusted`. [pcc:unverified]
40. **Kernel-checked 2026-11-30:** `ECDLPScheduledPhaseBounds` proves that
    eventual unboundedness of `ProductionGrowingSchedule` absorbs the dense
    relation exponent `c*L/m`. It also proves that a fixed polynomial
    residual times `2^(c*L/m)` and any fixed polynomial schedule/setup,
    recovery, and verification cost are subexponential on that schedule, and
    composes those bounds with the concrete engine and two-retry adapter. The
    final theorem retains the actual machine-to-envelope inequalities,
    semantic correctness, and seed-independent charging as explicit inputs;
    paper notation `p^(3/m+o(1))` does not instantiate them. `lake build
    ECDLPScheduledPhaseBounds` completes 9,701 jobs and the full scoped proof
    gate reports `PASS 737 thm 0 trusted`. [pcc:unverified]
41. **Kernel-checked 2026-11-30:** `MachinePrimeHowellCost` instruments the
    concrete prime-order local solver with a path-sensitive unit-operation
    counter and proves that erasing the counter returns exactly
    `PrimeHowell.primeHowell`, hence still satisfies the pinned `HowellSpec`.
    The conservative functional-evaluation bound has the exact closed form
    `s^3 + 11*s^2 + 39*s + 44` and is at most `64*(s+1)^3`. This bound counts
    field operations, zero tests, and the successful residue conversion; it
    is not a `ZMod` bit-complexity theorem. `lake build
    MachinePrimeHowellCost` completes 9,690 jobs and the full scoped proof
    gate reports `PASS 768 thm 0 trusted`. [pcc:unverified]
42. **Kernel-checked 2026-11-30:** `MachinePrimeHowellEagerCost` replaces the
    nested function-valued clearing stages with array-backed `Vector`
    materialization. It proves exact value and `HowellSpec` equivalence and a
    linear unit-work envelope `36*s+6`. This deliberately conservative count
    includes every zero test, field operation, outer-row/coordinate array
    write, and successful residue conversion; it excludes array reads and
    evaluation cost of the supplied input function. It remains separate from
    `ZMod` bit complexity. `lake build MachinePrimeHowellEagerCost` completes
    9,691 jobs and the full scoped proof gate reports
    `PASS 791 thm 0 trusted`. [pcc:unverified]
43. **Kernel-checked 2026-11-30:** `MachinePrimeHowellBitCost` prices the
    actual eager solver's `36*s+6` count by the maximum of five supplied bit
    costs: modular ring arithmetic, inverse, zero test, array write, and
    residue conversion. An explicit bridge sends a concrete `s`-row call to
    the scheduled envelope whenever `s <= rows m L`. If rows are at most
    `C_r*(L+1)^d_r` and every supplied unit cost is at most
    `C_u*(L+1)^d_u`, Lean proves the actual call and scheduled Howell work are
    bounded by `((36*C_r+6)*C_u)*(L+1)^(d_r+d_u)`, hence the scheduled phase
    is subexponential on `ProductionGrowingSchedule`. The adapter theorem
    retains relation cost, other overhead, semantics, and retry independence
    as premises. It does not claim a checked runtime for Mathlib's `ZMod`
    evaluator or `Nat.gcdA`. `lake build MachinePrimeHowellBitCost` completes
    9,704 jobs and the full scoped proof gate reports
    `PASS 800 thm 0 trusted`. [pcc:unverified]
44. **Kernel-checked 2026-11-30:** `MachinePrimeHowellRowBound` specializes
    the pinned formal prime-order machine to exactly `s=4` relation rows and
    proves that the eager solver still reaches the checked final output under
    the existing coverage, draw, group, and verification premises. The
    scheduled row function is therefore the degree-zero polynomial
    `4*(L+1)^0`; the eager unit count is exactly bounded by `150`, and the
    adapter no longer has a row-growth premise. The paper's displayed
    Algorithm H uses the more conservative `s>=12`; four rows are claimed
    only for the pinned Lean specialization. `lake build
    MachinePrimeHowellRowBound` completes 9,705 jobs and the full scoped proof
    gate reports `PASS 808 thm 0 trusted`. [pcc:unverified]
    The output theorem is existential over successful seeds. It does not
    instantiate the separate expected-two-trials result:
    `machineRoundSpec_primeOrder_retry_bound` requires `s>=8`, shift range
    `16*B`, and `16*B<=N`. End-to-end assembly using that retry theorem must
    apply the existing general eager bounds at eight rows (coefficient
    `36*8+6 = 294`) and use the matching draw budget. The four-row conditional
    adapter retains its separate retry premise.
45. **Kernel-checked 2026-11-30:** `MachinePrimeModularGates` implements the
    formerly abstract prime-field multiplication price with fixed-width
    Boolean circuits. A modular addition costs exactly `14*w` emitted gates;
    the LSB-first double-and-add multiplier costs exactly `29*w*q`, preserves
    the canonical residue invariant, and returns multiplication modulo the
    supplied positive modulus. At `q=Nat.size N` and `w=q+1`, its output
    denotes `a*b : ZMod N` and the exact price is
    `29*(Nat.size N+1)*Nat.size N`. The four-row Fermat Howell schedule and
    adapter now use `29*(L+1)*L` directly and have no multiplication-cost
    premise. Input extraction, representation/conversion, storage/allocation,
    memory, the other primitive costs, relation generation, semantics, and
    retry independence remain explicit or outside this gate count.
    [pcc:unverified]
46. **Next:** add the production semantic cut generator, matched rewired-null constructor and fresh-process A/A runner; then run only scratch preflight fixtures disjoint from the declared ladder and fill binary, analysis, runtime, memory, and power fields.
47. **Only after that:** freeze and commit `protocol.json`, derive seeds from its hash, and generate E1 data.

The current `Network` stores predicates behind `Arc<dyn Predicate>`, so closure identity cannot be serialized faithfully. E0 therefore uses a hybrid semantic representation: predicates at or below 16 ports carry their complete truth table; larger production predicates carry a strict typed operation that is also their live evaluator. Tag, parameters, truth table or typed program, port order, interface and pins are bound into one SHA-256 identity. Untagged predicates are admitted only through an explicit bounded-truth-table policy for tiny fixtures and controls. Canonicalizing graph shape alone would be insufficient.

This hybrid requirement is a pre-freeze clarification of the original tag-only draft. Tags make the IR interpretable but do not by themselves establish that an imported closure has the same semantics. An initial universal-table implementation was rejected by its own representative control: the tiny hash network contains a 132-port Fourier relation, so a 16-port cap cannot cover production. The typed program supplies exact, replayable semantics for those vertices without materializing a `2^132` table. No affected data preceded either correction.

## Interpretation discipline

- A low finite-size rank is a mechanism lead, not a subexponential ECDLP result.
- A full-rank E1 result rejects this registered boundary-compression route on these cuts and sizes; it does not rule out every Boolean or algebraic representation.
- An E1S win nominates a specific solver/encoding bundle. It does not establish that “SAT” in general is the mechanism, and an E1S loss does not negate a passing E1 rank result.
- Local low rank in E2 does not advance unless a checked composition rule lowers a global message bound.
- E3 search uses a frozen training panel and an untouched holdout panel. Search-time wins do not count.
- E4 compares complete target-dependent work on identical semantic instances. Setup, precision growth, failed candidates, extraction, and verification remain charged.
- E5 is the first stage allowed to use the phrase “relation-oracle gain.” None of E0–E4 establishes an ECDLP pipeline gain.

## Requirement-to-evidence map

| Requirement | Artifact | Status |
|---|---|---|
| Devise multiple experiments | This portfolio and `experiment-matrix.json` | Complete at design scope |
| Make the next action concrete | E0 implementation slice and E1 protocol | Complete at design scope |
| Include controls and falsifiers | `PROTOCOL.md` §§ Controls, decision rule, invalidation | Complete at design scope |
| Prevent post-hoc search claims | Frozen train/holdout policy in E3 and protocol freeze gate | Complete at design scope |
| Implement semantic comparison gate | `canonical.rs`, `census.rs` and `E0_IMPLEMENTATION.md` | Semantic cuts, equality quotient and held-out structural controls implemented; full arbitrary-null/final ladder open |
| Produce measured evidence | No rows or exports exist | Not started; intentionally blocked by draft status |
| Establish a tensor/Boolean breakthrough | Requires E1–E5 evidence and, for asymptotics, a theorem | Open |

## Files

- [`PROTOCOL.md`](PROTOCOL.md) — E1 estimand, construction, controls, analysis, and gates.
- [`protocol.draft.json`](protocol.draft.json) — draft `experiment.protocol/v1` record.
- [`experiment-matrix.json`](experiment-matrix.json) — machine-readable experiment cards and dependencies.
- [`E0_IMPLEMENTATION.md`](E0_IMPLEMENTATION.md) — canonical-IR format, controls, evidence boundary, and open obligations.
- [`E1_IMPLEMENTATION.md`](E1_IMPLEMENTATION.md) — exact boundary contraction/rank core, local controls and remaining generator gates.
- [`RIGOROUS_BOUNDS.md`](RIGOROUS_BOUNDS.md) — finite separator bounds, conditional family/work theorem, certificate contract and proof map.
- [`SEMANTIC_RANK_BOUND.md`](SEMANTIC_RANK_BOUND.md) and `semantic-rank-20261118.pdf` — source-threshold semantic upper bound, matrix-scope split, Lean map and visual.
- [`FIXED_ARITY_DIAGONAL.md`](FIXED_ARITY_DIAGONAL.md) — universal capped-repetition scheduler, fixed-arity specialization, primary-source pins and remaining ECDLP obligations.
- [`UNIFORM_ENGINE_SOURCE_AUDIT.md`](UNIFORM_ENGINE_SOURCE_AUDIT.md) — pinned
  primary-source quantifier audit, independent rebuild, checked phase/retry
  cost composition and exact remaining ECDLP adapter obligations.
- [`lean/ECDLPAdapterCost.lean`](lean/ECDLPAdapterCost.lean) — exact
  three-phase, two-retry exponent composition and balanced growing-schedule
  theorem with semantic correctness retained as a named certificate field.
- [`lean/ECDLPConcreteNetworkAdapter.lean`](lean/ECDLPConcreteNetworkAdapter.lean)
  — concrete all-arity ECDLP network semantics, exact network-size formulas,
  uniform node-expression cost, explicit long-engine coefficient, and the
  checked lookup-threshold envelope.
- [`lean/GrowingArityDiagonalSchedule.lean`](lean/GrowingArityDiagonalSchedule.lean)
  — explicit production `UniReq` exponent, executable bounded-search growing
  schedule, eventual-unboundedness proof, and complete scheduled `engFullH`
  subexponential runtime theorem.
- [`lean/ECDLPScheduledAdapter.lean`](lean/ECDLPScheduledAdapter.lean) — exact
  schedule-specific three-phase/two-retry composition and the concrete
  remaining-phases certificate after instantiating the engine bound.
- [`lean/ECDLPScheduledPhaseBounds.lean`](lean/ECDLPScheduledPhaseBounds.lean)
  — exact dense `2^(cL/m)` plus polynomial-residual relation envelope,
  polynomial-overhead bridge, and conditional concrete adapter composition.
- [`lean/MachinePrimeHowellCost.lean`](lean/MachinePrimeHowellCost.lean) —
  counted value refinement of the concrete prime-order Howell solver, exact
  `HowellSpec` preservation, and a checked cubic unit-operation envelope in
  the number of relation rows.
- [`lean/MachinePrimeHowellEagerCost.lean`](lean/MachinePrimeHowellEagerCost.lean)
  — array-backed eager value refinement with explicit materialization charges
  and a checked `36*s+6` unit-work envelope.
- [`lean/MachinePrimeHowellBitCost.lean`](lean/MachinePrimeHowellBitCost.lean)
  — conditional five-class bit pricing for the actual eager solver, its
  explicit row-count bridge, polynomial scheduled envelope, and retained
  end-to-end adapter premises.
- [`lean/MachinePrimeHowellRowBound.lean`](lean/MachinePrimeHowellRowBound.lean)
  — exact four-row specialization of the pinned prime-order machine, constant
  scheduled row envelope, coefficient-150 eager bound, and adapter theorem
  with no remaining row-growth premise.
- [`lean/MachinePrimeHowellFermatInverse.lean`](lean/MachinePrimeHowellFermatInverse.lean)
  — executable Fermat powering for all three inversions in the four-row Howell
  path, with separate multiplication and other-operation ledgers.
- [`lean/MachinePrimeModularGates.lean`](lean/MachinePrimeModularGates.lean)
  — fixed-width Boolean modular addition and double-and-add multiplication,
  exact quadratic emitted-gate count, `ZMod` semantic refinement, and concrete
  Howell schedule/adapter substitution.
- [`lean-zsmul-torsion/`](lean-zsmul-torsion/) — exact-pin Lean proof that scalar torsion forces the full squared division polynomial `ΨSq` to vanish.
- [`lean/DilationSemaevBridge.lean`](lean/DilationSemaevBridge.lean) — exact
  canonical-family bridge to upstream `DilationNondeg`; vanishing and the
  explicit degree `(2m) * 2^(2m-2)` are checked, while uniform nonzeroness
  remains open.
- [`lean/DilationScaleExplicitDegree.lean`](lean/DilationScaleExplicitDegree.lean)
  — multivariate/tower evaluation equivalence and the checked total-degree
  derivation of the closed arity bound.
- [`lean/DilationNonzeroBounds.lean`](lean/DilationNonzeroBounds.lean) —
  odd-fibre signed-coefficient survival and explicit prime-characteristic
  bounds for the ordinary and cubic-CM Galois projector branches.
- [`lean/SemaevRelationSigns.lean`](lean/SemaevRelationSigns.lean) —
  normalization of the algebraic-closure Semaev witness to arbitrary chosen
  x-fibre lifts, injective descent to their field of definition, and
  finite-image regrouping with a surviving coefficient, canonical
  splitting-field lifts, and ordinary Kummer projected torsion.
- [`audit_s4_dilation.py`](audit_s4_dilation.py) and
  [`s4-dilation-audit-20261119.json`](s4-dilation-audit-20261119.json) —
  exhaustive bounded prime-field `S4(st)` coefficient audit.
- [`BOUNDS_REPORT.md`](BOUNDS_REPORT.md) and `bounds-20261101.pdf` — one-page visual bound/scope brief.
- [`SEARCH_20261101.md`](SEARCH_20261101.md) — reconciliation of the requested separator, small-root and special-prime leads.
- [`REPORT.md`](REPORT.md) — visual decision brief.
- `report.pdf` — rendered report after validation.
- [`VALIDATION.md`](VALIDATION.md) — generated-artifact and protocol checks.

### Arithmetic audit and bounded logarithm continuation (2026-12-02)

The arithmetic source published in PR #6512 at
`7abc959912b0603147396e337e4ba7f060c92d5e` passed the full source/axiom gate:
**2210 declarations**, exactly five named additions over PASS 2205, no
removed declarations and no additional generated declarations. The tested local
commit `6725a758de6362847fe032cf3cf99b6cfe9e9e46` has the same source tree
`d14c731e135735c2c919208f097c2307219a48f6`. Fifteen completed logs were archived
with SHA-256 round-trip checks. Outcome: `O-ec07eb4eb9d2`.

`ECDLPBoundedLogarithm` composes the existing logarithm-search body with the
iteration count `min(input,budget)`. Its exact value is
`min(min(input,budget),Nat.log 2 input)`; it returns the existing logarithm
when that logarithm is at most the budget. A generic monotonicity law for
`Ex.iter` removes a suffix of its nonnegative cost sum. Selecting the shorter
count costs eight extra source units, so the bounded expression costs at most
the original expression plus eight. This is a regression bound, not a new
binary-machine cost bound.

`ECDLPChainArithmetic` composes the original `eBr`, `ePolyL`, `eLev` and
`chainMax` arithmetic using existing `Ex` operations. Three lexical bindings
store the current exponent, next input and one recursive result; the stored
maximum adds exactly 45 administrative source units. The expression accepts a logarithm block, defaulting to the original one.
`eval_chainMaxE_budget` proves the bounded instance computes the original
maximum, and `edge_chainMaxE_budget_eval` supplies the fixed linear budget
for loaded family inputs. [pcc:unverified]

For the prior uniform envelopes
`J=3*(48+10*n)^8` and
`W=10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4`, the new numeric law proves
`log2(x) <= 380+66*(n+1)` **provided** [pcc:unverified]
`x <= W+(20*n+40*n*J^4*(W+1)+9)+2*J+64`.
`edge_chain_log_budget` now discharges this numeric envelope for every prefix
of the actual family size recurrence, under `r <= n`, `L <= 10*n` and
`j <= ellOf L`. The executing bounded instance is covered by `edge_chainMaxE_budget_eval`;
loading those inputs and connecting the outer driver remain separate.

| Instance-gate field | Assembly and ownership |
|---|---|
| Structure above | Existing `Factoring.Aux.Ex`, `eval`, `cost`, `iterF`; original `LP`, `chainMax` |
| Laws used as stated | `log2E_iter`, `eval_log2E`, `eval_LnE`, `eval_tBE`, Finset range/sum monotonicity, Nat logarithm and power laws |
| Objects | Existing exponents assembled with `Ex` constructors; existing logarithm body with shorter iteration count |
| Assembly probe | Four exact chain value refinements, one exact chain administrative cost, logarithm value/cost laws, polynomial-budget instance |
| Missing components | Outer-driver connection, input/program construction and complete bit-machine composition |
| Generic owner | `Factoring.Aux` and `Ex`; upstream candidates for crypto-lean. Numeric schedule instances live in `TensorBoundaryBounds` |

| Operation | Inherited law or assembly |
|---|---|
| Logarithm search | `log2E_iter` unchanged; minimum selector uses `Ex.eval` |
| Shorter-loop cost | `cost_iter_count_mono`, using `Finset.sum_le_sum_of_subset` |
| Level arithmetic | `eval_tBE` and `LevelEx.eval_LnE` |
| Recursive maximum | Original `chainMax` equations, lexical `lett`, `Nat.max` branch laws |
| Polynomial budget | `Nat.lt_pow_succ_log_self`, `Nat.lt_two_pow_self`, `Nat.log_mono_right`, `Nat.log_pow` |

| Claim | Checked probe evidence | Scope or remaining difference |
|---|---|---|
| Chain expressions equal original arithmetic | Five chain assembly laws, standard axioms, run3 | Exact 45-unit overhead; numeric chain cost supplied by the subsequent cost module |
| Bounded logarithm value/cost | Four laws, standard axioms, cost-probe run2 | Caller must prove budget adequacy for exact logarithm |
| Linear budget from polynomial input | Two generic laws, standard axioms, polynomial-budget run2 | Polynomial input premise explicit |
| Concrete 380+66(n+1) budget | Envelope and budget laws, standard axioms | Numeric premise discharged by `edge_chain_log_budget`; executing instance covered by `edge_chainMaxE_budget_eval` |
| Executable controls | 645 Lean logarithm value/cost cases; large input 84537841287280 returns46 with budget46; 96 chain value cases | Finite controls, small K0 at positive chain depth; no attack timing or asymptotic conclusion |

The probes use the project's pinned Lean/Mathlib revisions. Failed elaboration
runs are retained; no statement was weakened and no proof limit increased.
The concrete envelope proof was generalized over its coefficient to avoid
expanding a huge constant during simplification. The focused integrated build passed (9723 jobs). The bounded-chain source at local commit `bf0153f32f2ff70b841767efcd5e413bfa660e16`
passed the full audit: 2250 declarations, zero trusted exceptions, 24 named and
16 generated additions over PASS 2210, with no removals. All 17 archived logs
passed SHA-256 round-trip checks. The later cost module is outside that receipt.
None of this closes the four concrete end-to-end certificate obligations or
completes the ECDLP solver.

The recursive-state transport is shared with the existing multiplier-cost
proof: `weighted_chain_step` inherits `N_step`, `weighted_chain_iter` propagates
it through the original descending `Lnext` recurrence, and
`weighted_chain_log_argument` bounds each logarithm input by
`W+mb+2*Gm+64`. The schedule endpoint reuses
`edge_chain_uniform_parameters` and `mlogN_le` to bound the actual family
`mbn`. These five additional laws passed standalone axiom checks with only
standard axioms. The old multiplier endpoint now consumes the shared bounds;
its statement and executing expression are unchanged. The recurrence view is
proof-side bookkeeping, not a new algorithm. Full audit remains pending for
this integrated continuation.

The executing bounded chain also passes 24 actual Lean controls at depth one
with K0=48 or49, L=0,1,7, mb=0 or3, and two unrelated-register seeds. These
positive-depth cases meet the generic refinement's K0 condition. Each output
is compared with the original `chainMax` arithmetic, whose mathematical
logarithm is directly computable; the original enormous-loop expression is
not run for these cases. This is component execution evidence, not a measured
complete attack. The earlier 96 small-parameter chain controls and 645
logarithm value/cost controls remain separate.

The generic component refinements consume the chosen logarithm equality at
its exact lexical input store. The recursive refinement uses
`weighted_chain_step` and the checked logarithm-budget law at every step.
`edge_chain_mbn_uniform` shares the actual family modulus-bit bound between
the recurrence and executable endpoints. The 45-unit administrative identity
now holds for any chosen logarithm block. Default expression behavior and
its original correctness statements are preserved. The complete continuation
contains 24 named additions; the new full audit, rather than this count, must
establish the final declaration delta including generated equations.


### Additive chain arithmetic cost (2026-12-02)

`ECDLPChainArithmeticCost` prices the existing bounded-log expression using
three exact component-cost identities, the prior `LnE_cost_polynomial`, and
`chainMaxE_step_cost`. With `R=Gm+W+mb` and
`H(R)=(64*(8*R+131)^3)^dp(log2E)`, `chainMaxE_cost_polynomial` proves
`cost <= (d+1)*(H(R)+8000*(R+1)^6+53)` under the existing weighted-state
invariant, `K0>=48` and register freshness. The exponent `dp(log2E)` is fixed;
it does not grow with the recursive depth. [pcc:unverified]

The cost law accepts any logarithm budget. Correctness at the actual budget
is inherited separately from `edge_chainMaxE_budget_eval`.
`edge_chainMaxE_cost_uniform` substitutes `d<=10*n` and
`R=J+W+(20*n+40*n*J^4*(W+1)+9)` for the actual loaded family inputs.
This bounds source-expression execution; expression construction, input
loading, binary representation and outer-driver composition remain open.

| Statement kind | Owner and inheritance | Evidence |
|---|---|---|
| Generic logarithm laws | `Ex`: exact minimum value, previous cost law, Nat power monotonicity | Two laws in `ChainUniformCostProbe.lean` |
| Exact component cost laws | `Factoring.Aux`: existing `Ex.cost` clauses, `eval_LnE`, `eval_tBE` | Three laws in the same probe |
| Polynomial base, level and recursive costs | `Factoring.Aux`: component identities, `LnE_cost_polynomial`, `weighted_chain_step`, exact 45-unit overhead | Three laws in the same probe |
| Uniform family endpoint | `TensorBoundaryBounds`: generic chain law, `edge_chain_uniform_parameters`, `edge_chain_mbn_uniform` | One law in the same probe |

All nine probe declarations passed with only standard axioms. The focused
integrated build passed (9724 jobs); prose lint found zero issues. The final
source audit passed at local `4cc1a2d0e9d22e72d36bd1bb762d5da40c7b56fa`:2259
declarations, zero trusted exceptions, exactly nine named additions, no
generated additions and no removals against2250. Seventeen logs passed
SHA-256 archive checks. Published source is merged PR #6531 at
`1897c422363cf10f412cbb992659fe3c9ac9a9db`; outcome `O-3c8bc38178e9`. Each exact
component law opens its expression once because the existing value refinements
do not supply costs. Generic laws are upstream candidates for crypto-lean.
No executing arithmetic, invariant, or statement was weakened to close a proof.


### Computed modulus-bit input and caller (2026-12-02)

`ECDLPChainInput` evaluates the actual family arithmetic
`mbn=2*(n+mlogN+4)+1` using the existing `mlE` expression. Its exact source
cost is `cost(mlE)+12*mlogN+10*n+98`. A lexical binding passes this computed
value to the existing bounded chain; `edge_zCE_eval` refines the combined
expression to the original `NetFamily.zC`. No preloaded `mbn` premise remains.
The outer length and top width still need to be supplied. [pcc:unverified]

Let `B=20*n+40*n*J^4*(W+1)+9`, `R=J+W+B`, and let `U` be the existing
uniform `mlE` cost bound. `edge_zCE_cost_uniform` bounds the combined source
execution by `U+12*B+100*n+110+(10*n+1)*(H(R)+8000*(R+1)^6+53)`.
This charges input arithmetic and the 12-unit binding, using the existing
uniform multiplier and chain laws. [pcc:unverified]

| Instance-gate field | Assembly and fidelity |
|---|---|
| Structure and existing laws | Existing `Ex`, `eval/cost`, `eval_mlE`, `mlE_cost_polynomial`, family `mbn`, chain value/cost endpoints |
| Object and assembly | `mbnE`: add/mul around `mlE`; `zCE`: one lexical binding followed by `chainMaxE` |
| Generic owners | Expression in `Factoring.Aux.Ex`; generic refinement/cost in `Factoring.Aux`; family instantiation in `NetFamily`/`TensorBoundaryBounds` |
| Missing components | Top-width and parameter loading, constructor execution, register-bound compiler instance and full binary-machine composition |
| Evidence | Six standalone laws, standard axioms; 24 actual Lean value/cost/caller controls at depth1,K0=48/49, varied register stores |
| Scope | No preloaded mbn; outer length and Ltop still loaded. Source execution, not complete solver or construction timing |

The finite Python source-clause model also passed54 cases at depths0..2;
it is separate from the Lean execution controls and is not timing evidence.
The six laws and new module are outside the preceding2259-declaration audit.


### Existing compiler applied to the computed caller (2026-12-02)

In `ECDLPChainCompiled`, `TensorBoundaryBounds.edge_zCE_comp_spec` applies the existing
`Ex.comp_spec`: the compiled command writes the original family `zC` to
register0, preserves all other registers below its temporary-register boundary,
preserves every array, and has `Cmd.run` cost at most the combined bound above.
The boundary is explicitly
`max 913 (max (vN+1) (max (vL+1) (b+1+3*ellOf L)))`.
No variable-bound premise is assumed at the endpoint. [pcc:unverified]

Eight generic laws discharge the component and recursive variable bounds.
The existing `mlE_vb` is reused; the logarithm uses registers0,910,911,912;
the chain adds three temporary registers per recursion level. The compiler
proof itself is inherited unchanged. Generic ownership is `Factoring.Aux`
and `Ex`; only the final family endpoint is in `TensorBoundaryBounds`.

The nine standalone declarations passed with standard axioms. The endpoint
uses the unchanged six input/caller laws. This is a command-model execution
result; it does not price compilation, input construction, serialization, or
binary-machine simulation. Outer length and top width remain loaded.
Failed conjunction-elaboration attempts are retained; the bound and executing
expressions were unchanged. The focused integrated build passed9726jobs.
The full audit for the six input and nine compiler laws remains pending.

### Numeric width cost and full parameter loader (2026-12-02)

The completed input/compiler audit at local
`d9ebebff09fc6d5710073baf42afad6de5344acc` contains 2276 declarations:
15 named additions and two generated equations against the preceding 2259,
with no removals or trusted exceptions. All 17 archived logs passed SHA-256
round-trip checks. The corresponding published source is merged PR #6536,
`1faac51956c12adc5c89e5e5c24315dac5013bad`; outcome `O-42dcdd14e44e`.
This supersedes the pending-audit status above for those input/compiler laws.

`ECDLPWidthCost` applies the existing arithmetic and power-loop bounds to
unchanged `edgeL0v`. For `r ≤ n` and `L ≤ 10*n`, put
`J=3*(48+10*n)^8` and
`R=(J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4`.
With the scheduled parameters in registers 5, 6, 7 and `sOf L` in register 11,
`edgeL0v_bdd_uniform` bounds intermediate values by `3*(R+1)^2`;
`edgeL0v_cost_uniform` applies the existing `cost_le_of_Bdd` and depth bound
100 to give `(64*(3*(R+1)^2+1)^3)^100`. There is no `EdgeReq` or execution-cost
premise. The large fixed degree is an asymptotic envelope, not a practical
runtime estimate. [pcc:unverified]

In `ECDLPTopLoaderCost`, `Factoring.Aux.topSet_scheduled_cost` charges the original five-output `topSet q`, including `K^G`.
It reuses `uni_exp`'s bound for `lvlV(Kb K0u (ellOf n))` and `topSet_spec`;
normalization gives coefficient `5*64^5+11` and degree 15 in `lvlV+1`.
Existing `pow_absorb` then gives, for every positive `k`, a constant `C`
independent of `n`, register `q`, other store contents and edge arity, with
command cost at most `C*2^(n/k)`. Scheduled `K` must already be loaded at `q`,
where `q<5` or `10≤q` and `q<999`. [pcc:unverified]

| Instance-gate field | Existing assembly and remaining work |
|---|---|
| Structure | Existing `Ex/Bdd/cost`, `Cmd.run`, `St`, `edgeL0v` and `topSet` |
| Theorems used unchanged | `B_pow2`, arithmetic `Bdd` laws, `cost_le_of_Bdd`, `edgeL0v_dp`, `topSet_spec`, `uni_exp`, `pow_absorb` |
| Missing law and owner | Generic `Factoring.Aux.Ex.width_fraction_bdd`; upstream candidate for crypto-lean |
| Instance | Numeric `ECDLP.L72.edgeL0v_bdd_numeric`, then actual scheduled family parameters |
| Assembly probe | Four width laws and one loader endpoint pass standalone with standard axioms |
| Inheritance | Width syntax matches the generic arithmetic bound definitionally; power loops inherit `B_pow2`; loader semantics and preservation remain those of `topSet_spec` |
| Remaining composition | Compute/load scheduled K and scale, compose width with the caller, account for construction and bit simulation, complete collector/recovery |

| Claim scope | Declaration | Limit of the statement | Receipt |
|---|---|---|---|
| Generic arithmetic intermediate envelope | `width_fraction_bdd` | Five component `Bdd` premises | Standalone standard-axiom check |
| Actual numeric width envelope | `edgeL0v_bdd_numeric` | Loaded register and U/W product bounds | Standalone standard-axiom check |
| Uniform family width cost | `edgeL0v_bdd_uniform`, `edgeL0v_cost_uniform` | Parameter/scale registers loaded; source cost | Standalone standard-axiom checks |
| Full parameter-loader rate | `topSet_scheduled_cost` | K loaded; command cost, not complete solver | Standalone standard-axiom check |

The five new laws are outside the completed 2276-declaration audit. Their
integrated build passed (9728 jobs); the final audit is pending. No source algorithm, statement,
axiom policy or proof limit changed to close these proofs. Failed power
normalization and inequality-tactic attempts are preserved separately.

### Actual setup composed with the computed caller (2026-12-02)

The width/loader audit at local
`2a54430ca8b8e87f9febfacd8357dda075fb0c8b` passed 2282 declarations:
five named additions and one generated `Xs.eq_1`, with no removals against
2276. Nine logs passed SHA-256 archive checks. Published source is
`4c5056acd72dd7fb138010d308222d96f9264858` in merged PR #6538;
outcome `O-b84c50987691`. This supersedes the pending status above for
those five laws, not the subsequent composition.

`TensorBoundaryBounds.setupWidthPrefix` in `ECDLPSetupWidth` is the original six-command setup through width:
scale to11, level to307, computed K to43, copy43 to316, the full five-output
`topSet43`, and actual `edgeL0v` to12. Its specification supplies the original
family top width, retains input0 and level307, and preserves arrays.
No parameter or width is assumed preloaded at this endpoint. Its command
cost is at most `P+Q+T+Wwidth+5`: P is the checked scale/level prefix,
Q the numeric K computation, T the full topSet bound, and Wwidth the
checked uniform width bound. The5 accounts for the copy's one unit and
four additional sequencing nodes. [pcc:unverified]

`TensorBoundaryBounds.setup_chain_caller_spec` in `ECDLPSetupChainCaller`
composes this setup with the existing compiled `zCE` at input0,width12,
binding13 and its explicit temporary-register bound. Given only `r≤n`
and initial register0 equal to n, output0 is the original family
`zC(ellOf n,n)`, arrays are preserved, and command cost is at most
`P+Q+T+Wwidth+Cchain+6`. The sixth unit is the new sequencing node.
The explicit formulas appear in the Lean theorem; Cchain is the previously
checked computed-caller bound. [pcc:unverified]

This computes an exponent parameter. It does not return a discrete
logarithm. The command family is indexed by n, including its expression
depth and logarithm budget. Constructing and encoding that command family,
bit simulation, the complete collector, and final recovery remain open.

| Assembly field | Inheritance and scope |
|---|---|
| Structure | Existing `Cmd.run`, `St`, `vw`, `cset`, `Ex.comp`, family `Ltop/zC` |
| Source | Original first six commands of `UniEngine.setup`, followed by the existing checked caller |
| Existing laws | `setup_search_prefix_spec`, `kbE_bdd/dp_kbE/vb_kbE/eval_kbE`, `vw_cset/vw_copy`, `topSet_spec`, `eval_vw/eval_edgeL0v`, `edge_zCE_comp_spec` |
| Missing generic law | `Cmd.run_seq_of_results`, in the command namespace, composes two opaque execution-result equalities; upstream candidate |
| State assembly | Witness each actual execution result, then inherit register updates, array preservation and component costs |
| Fidelity | Real command-cost bounds with setup computed; n-indexed construction and whole-solver obligations remain separate |

| Claim | Declaration | Exact limitation | Current evidence |
|---|---|---|---|
| Compute/load K | `UCost.scheduled_k_loader_spec` | Level already in307; exact low-register update and arrays | Standalone, standard axioms |
| Compile/load actual width | `edge_width_loader_spec` | Parameter/scale registers loaded locally | Standalone, standard axioms |
| Compose opaque results | `Cmd.run_seq_of_results` | Generic command sequencing | Standalone, no axioms |
| Compute setup from input length | `setup_width_prefix_spec` | r bounded by input length; six-command prefix only | Standalone, standard axioms |
| Setup and exponent caller | `setup_chain_caller_spec` | Initial0=n and r≤n; indexed command family | Standalone, standard axioms |

Nested reducible states caused recursion/heartbeat failures in early
assembly attempts. Naming the actual results with equality witnesses kept
the component executions opaque; normalizing cost aliases then closed the
arithmetic. Original commands, statements and proof limits were retained.
The failed sources/logs are preserved. A failed Lean exit was never accepted
on the strength of its subsequent printed axiom output.

The integrated setup/caller build passed (9730 jobs). These five new laws
are outside the completed2282 audit; their final project audit is pending.
