# Supplied-program machine and point runtime

The fixed 25-stack runtime returns the source result on clean stack 0 and halts within 21R² steps, where R is the entire encoded input length. The point instantiation preserves the existing prime, short-Weierstrass, coordinate-reduction, capacity, constant-word and nonsingularity premises. Its explicit bound depends only on modulus N and word width w.

## Inheritance and order

| Structure or operation | Existing contract | Assembly |
| --- | --- | --- |
| SProg flat execution | runtimeInputLoader_spec, runtimeCompiled_spec | Full final-state equality |
| Ordered cleanup | exec_clear, transfer_exec, transfer_cost | Clear work stacks, two transfers preserve order |
| TM2 output and halt | outputsInTime, outputsInTime_mono | Fixed WF program, 25 stacks, clean output |
| Point circuit | canonicalPointAddition_valid, flattenRows_reference_fit | Representable gate/output references |
| Group addition | runPointBinaryWords_point_add | Transport existing byte semantics; premises unchanged |
| Concrete sizes | compilePointAddition_lengths | Instantiate canonical inputs, sum three output lengths |

Dependencies are MachineRuntimeMachine → MachineRuntimePoint → MachineRuntimePointSize. The generic full-state/cleanup runtime components are upstream candidates; point results instantiate existing Weierstrass and circuit laws. Checked scratch assembly sources are bound by runtime-machine-point-focused-20261203.json. Declaration proof text is preserved during extraction. No group law is rederived.

## Bound and scope

Set g = 2(58w²+3w)size(N−2)+203w²+360w+23, m=1+2w, a=size(7w+4+g). The point execution bound is 21[2(a+g+m+(2a+2)g+am+7w+4)+6]², including halt. Input fields, circuit and words are supplied. Input construction, validation, malformed-input rejection, collector coverage/rank and logarithm recovery remain separate. This is not a complete ECDLP solver or a measured speedup.

## Validation

Focused integrated build passed (9745 jobs); all 22 added declarations passed the separate standard-axiom check. All 186 tracked source modules built (185 registered builds and one private module). The resumed axiom audit completed 3000 checks across 2999 unique theorem names, with zero failing checks and zero trusted exceptions. The parent inventory had 2978 names; this adds 16 named theorems and 5 generated equations, with no removals.

The original proof-gate shell was interrupted. Completed batches were preserved; remaining modules ran through the same AuditAxioms.lean with matching frozen source and dependency hashes. One generated ECDLP.L114.evHom.congr_simp name appears in two successful batches; both raw checks are retained. This is a completed resumed audit, not a successful exit receipt for the interrupted shell. The receipt records the source, log archive and provenance. No proof-limit, trust or source changes were needed. Hosted CI is separate.

The later accepted-counter assembly probe and Python lead controls are outside this source snapshot and audit.


## Follow-up leads: source review and isolated schedule check

1. **Adaptive collector composition.** `FramedAcceptedHistoryCounterProbe` passed locally using existing `SProg.exec_update` and `cost_update`: stack 25 is preserved while the count and cost stay unchanged. Next: bind a machine with at least 26 stack indices to general-state simulation and charge transfer from the driver output to the next runtime input. This is separate from the 2999-name audit.
2. **Simpler schedule admission.** The isolated attached Lean probe establishes `ProductionStageAdmissible s L` iff `s ≤ L` and either `s = 0` or the exponent meets the denominator `4809*s`. Every smaller denominator follows. A replacement implementation can remove the inner list of `s` tests; no measured speed claim or full schedule-construction cost bound is asserted. The zero stage must remain special. Next: implement the equivalent prefix-window predicate, and bound exponent evaluation and command construction. `ECDLPScheduleSearchCost` covers the original `sE`/`ellE` prefix, not this entire schedule.
3. **Uniform program construction.** `ECDLPCommandResources` already extracts executable expression syntax with equality to the semantic expressions, but explicitly lacks construction-time bounds. Next: bound emitted syntax/encoding length and implement its writer, rather than assuming the runtime program input is supplied. This complements the supplied-program execution audit.

Sources checked: `UniformPrefixSchedule.lean`, `GrowingArityDiagonalSchedule.lean`, `ECDLPScheduleSearchCost.lean`, `ECDLPCommandResources.lean`, upstream `L65_Fam.Uc`, `L92_Count.T0of`, `L92_Hr3.T1`, and the earlier driver-contract review. KB unavailable: no loaded KB MCP tools; `scripts/research-kb status` reports no executable. These are implementation leads from repository source review, not claims of novel cryptanalytic methods.

The schedule probe is an isolated follow-up, outside the integrated module list and 2999-name audit. Its direct Lean check exited zero with only `propext` and `Quot.sound`; existing pinned dependency-overlay warnings remain unchanged.


### Simplified prefix schedule: executable replacement checked

The attached `prefix-schedule-check-20261203.lean.txt` extends the strongest-denominator lemma with an executable Boolean prefix-window check and a bounded `Nat.findGreatest` search. `prefixStageCheck_spec` establishes admission equivalence; `checkedPrefixSchedule_eq` establishes equality with `PrefixGrowingSchedule` for every input length, including zero. Both passed direct Lean checking with only `propext` and `Quot.sound`. This is isolated follow-up evidence, outside the integrated 2999-name audit.

The implementation retains the existing length window and stage guards but removes the inner denominator list. At source level there is one production-exponent comparison per relevant candidate/length pair, rather than one per denominator; this is a structural observation, not a machine-cost theorem or timing result. Remaining work: charge arithmetic evaluation of `ProductionExplicitExponent` and construction of the chosen expression syntax. The inspected `edgeFamily` uses explicit polynomial-in-arity constants (`Uc`, `Wcn`, `cE`), but that alone does not bound all intermediate arithmetic or the full constructor.


### Aggregate schedule-exponent evaluator execution

`prefixExponentBatchCost_subexponential` bounds the sum of concrete `Sim.fullP` evaluator runtimes over every candidate `0 ≤ r ≤ n` and length `n ≤ L ≤ 10*n`: for every positive k there is C with total ≤ C*2^(n/k). It reuses `setup_exponent_fullP_cost_subexponential`; no new fast-evaluator premise is introduced. The isolated attached probe passed Lean with standard axioms only and remains outside the integrated 2999-name audit.

Correction to the earlier broad follow-up wording: individual exponent-evaluation bit cost already had a uniform theorem. The new batch bound accounts for all evaluator calls in the full search rectangle. What remains is construction of the supplied programs and inputs, result transfer/serialization, comparisons, the controller, and physical sequential composition. The sum is an execution-cost component, not a complete implementation of the schedule. The scalar wrapper’s output convention must not be mistaken for binary serialization of the exponent.


### Serialized exponent result: source composition and compiled output

The isolated `ExponentSerializationProbe` composes the existing evaluator with `initializedBitsC`, using the positive exponent value v itself as width. The serializer preserves the scalar and writes a value-exact binary array with source cost at most `25*v^2 + 21*v + 16`. A three-step header command writes the output length required by `wrapFn`. `setupPackedExponent_source` gives a subexponential source-cost bound for the composed program; `setupPackedExponent_output` establishes that decoding the compiled function's actual output bits yields `ProductionExplicitExponent r n`. Both endpoint proofs passed Lean with standard axioms only.

This deliberately padded representation avoids a new width-computation routine. It is not a compact encoding or measured performance result. The combined serializer's compiled bit-machine cost still needs transport through the existing compiler/simulator bounds. Program construction and the schedule controller also remain open. This probe is outside the integrated 2999-name audit.


### Packed exponent: combined bit execution and output

The attached `PackedExponentBitCostProbe` now transports the composed evaluator/serializer through the existing function compiler and `Sim.fullP`. `setupPackedExponent_bit_cost` establishes, for each positive k, a uniform C bounding the actual SProg execution cost by `C*2^(xs.length/k)` for every `r ≤ xs.length`. `setupPackedExponent_machine_output` establishes that decoding stack 0 after the same execution yields `ProductionExplicitExponent r xs.length`. All printed endpoints passed Lean with standard axioms only.

The syntax bound adds only fixed serializer/header syntax to the existing evaluator syntax bound. The proof instantiates `lits_wrapFn_le`, `steps_wrapFn_le_explicit`, `Sim.fullP_cost_le_scaled` and `Sim.fullP_spec`. The prior open combined bit-cost transport is therefore discharged for supplied programs/inputs. Construction of those programs and inputs, comparison and controller execution, and full ECDLP composition remain open. This isolated extension does not change the integrated 2999-name audit count.


### Fixed schedule-admission comparison command

`ScheduleComparisonProbe` supplies a fixed compiled expression command: registers 0/1/2 hold exponent/arity/window-length, register 3 receives the Boolean result, and scratch begins at 4. `scheduleAdmissionCmd_stage` establishes that result 1 is exactly `ProductionStageAdmissible s L` when register 0 contains the production exponent. It includes the stage-zero branch and `s ≤ L` check. The command preserves input registers and all arrays.

Its actual source execution cost is at most `9624*s + 7*L + 60`, hence at most `9694*n + 60` when `s ≤ n` and `L ≤ 10*n`. `Ex.comp_spec` supplies compiler correctness and charging; no fast arithmetic assumption is added. Final endpoint checks passed Lean with standard axioms only. This handles one stage/length comparison, not the prefix `T1` guard or the full bounded-search controller. Register acquisition from the evaluator and bit-machine composition remain open. Isolated evidence remains outside the integrated 2999-name audit.


### Evaluator connected to stage-admission comparison

`evaluatedStageAdmission_source` now checks the composed source routine: run `setupExponentCaller r L`, restore registers 1/2 to r/L, then run the fixed admission comparator. For `r ≤ L` and initial scalar 0 equal to L, the output in scalar 3 is Boolean and equals 1 exactly when `ProductionStageAdmissible r L`; all arrays are preserved. The complete source execution has a uniform subexponential bound in L. The Lean check passed with standard axioms only.

Restoration explicitly accounts for evaluator register clobbering. Its two `setK` instructions are part of a parameterized supplied program; their construction is not discharged by the source execution theorem. Combined bit-machine transport, the prefix T1 guard, outer bounded-search controller, and uniform program/input construction remain open. This isolated extension is outside the integrated 2999-name audit.


### Fixed prefix threshold guard

`prefixThresholdCmd_spec` now checks a fixed expression-compiled command for `s ≤ n ∧ (s = 0 ∨ T1 s ≤ n)`. It evaluates both components of `T1 = max T0of (4*Uc^4)` using the existing definitions, includes the zero-arity exception, preserves scalars 0–2 and all arrays, and writes the Boolean result to scalar 3. Its source cost is at most `(16*1544832^4 + 10*1544832^2 + 20*1544832 + 366)*(s+1)^4`. The endpoint passed Lean with standard axioms only.

This discharges source-level implementation and costing of the prefix guard. Joining it to all window checks, the outer greatest-admissible-arity controller, bit-machine transport of the joined controller, and uniform evaluator program/input construction remain open. Isolated evidence remains outside the integrated 2999-name audit.


### Executable prefix-window conjunction

`stageWindowCheck` is now an actual short-circuit source program assembled from evaluator/comparator calls, with scalar-0 initialization before each call and branching on the Boolean result. Its checked list bound is `1 + sum_L (C*2^(L/k)+5)`, including initialization, sequencing and branching. `prefixWindowCmd_source` specializes to every length in `[n,10*n]`: for each `r ≤ n`, output scalar 3 is Boolean, equals 1 exactly when every window length is stage-admissible, arrays are preserved, and combined source cost is subexponential in n. Both endpoints passed Lean with standard axioms only.

This supersedes the earlier sum-of-independent-evaluator-costs result for this source-level window component: the composition and short-circuit decisions are now explicit. The program is a generated unrolled syntax tree; its construction is excluded. Combining it with the fixed T1 guard, greatest-admissible-stage selection, and transport of the complete controller to the bit machine remain open. Isolated evidence remains outside the integrated 2999-name audit.


### Complete source-level prefix-admission test

`evaluatedPrefixAdmission_source` combines input-register initialization, the exact T1 guard and the executable short-circuit window check. For every candidate `r ≤ n` and arbitrary incoming state, output scalar 3 is Boolean and equals 1 exactly when `PrefixStageAdmissible r n`; all arrays are preserved. The combined source cost is subexponential in n. The proof reuses both checked components and the existing polynomial/subexponential bound; its endpoint passed Lean with standard axioms only.

This completes the supplied source program for testing one candidate's full prefix admissibility. Greatest-admissible-stage selection is not yet implemented by this result. Construction of the parameterized/unrolled syntax and bit-machine transport of the combined controller also remain open. Isolated evidence remains outside the integrated 2999-name audit.


### Source-level greatest-admissible-stage search

`prefixGreatestCmd` now performs descending candidate search using the checked full prefix-admission command, stopping at the first accepted positive candidate and returning zero otherwise. `prefixGreatestCmd_source_bound` establishes exact equality with `Nat.findGreatest` and the bound `1+m*(C*2^(n/k)+3)` for partial search m≤n. `prefixGrowingSchedule_source` establishes that the full command returns `PrefixGrowingSchedule n` in scalar 0, preserves arrays, and has subexponential source execution cost. Both endpoint checks passed Lean with standard axioms only.

The supplied source-level schedule controller is now covered, including rejected candidates, threshold checks, all window evaluations, initialization and branching. This does not charge constructing its parameterized unrolled syntax. Construction, combined bit-machine transport/output serialization, and complete ECDLP composition remain open. Isolated evidence remains outside the integrated 2999-name audit.


### Generated schedule syntax size

`prefixGreatestCmd_size_subexponential` now bounds `sizeOf (prefixGreatestCmd n n)` by `C*2^(n/k)` for every positive k. The proof accounts structurally for evaluator syntax, all unrolled window checks, candidate search branches, and numeric literals. It uses the existing uniform evaluator-size theorem over `n ≤ L ≤ 10*n`; no new size assumption is introduced. The final endpoint passed Lean with standard axioms only.

The schedule now has both checked subexponential supplied-source execution and syntax-size bounds. These support compiler/simulator cost transport. Syntax size is not constructor execution time: a charged uniform constructor and full bit-machine/output binding remain separate. Isolated evidence remains outside the integrated 2999-name audit.


### Complete supplied schedule program: binary output and bit cost

`packedPrefixSchedule_bit_cost` now establishes a subexponential bound for the actual `Sim.fullP` execution of the supplied complete schedule controller. `packedPrefixSchedule_machine_output` establishes that decoding stack 0 yields exactly `PrefixGrowingSchedule xs.length`. The serializer uses `n+1` output bits and handles zero; its source cost is at most `100*(n+1)^2`. Both final endpoints passed Lean with standard axioms only.

This includes candidate search, prefix thresholds, window evaluations, comparisons, initialization, branches, function compilation, simulation and binary output. The compiled program still depends on the input length through generated syntax. A uniformly charged constructor remains required; the size and execution bounds alone do not establish its cost. Full ECDLP collector/recovery composition remains separate. Isolated evidence remains outside the integrated 2999-name audit.


### Construction investigation and fixed runtime-budget logarithm

The reviewed resource files (`ECDLPCommandResources`, `ECDLPWholeEngineResources`, `ECDLPCompiledRegisterResources`) and upstream `Copied`, `SProg` and `Simulate` sources supply syntax or execution bounds; no charged general constructor was found in that search. This is a scoped source review, not a claim that no such library exists. `chainMaxE` and `mlE` still generate depth-dependent syntax, while `log2BudgetE` embeds the iteration budget as a literal.

The attached `DynamicBudgetLogProbe` checks a fixed-expression alternative for that last dependency. `runtimeBudgetLogE` reads scalar 913 before iteration. Its value and expression cost are exactly those of `log2BudgetE (σ 913)`. The fixed compiled command returns the same truncated logarithm, preserves scalar 0, scalar 913 and arrays, and inherits the polynomial source-cost bound. With sufficient budget it returns the exact base-two logarithm. All printed endpoints passed Lean with standard axioms only.

This component removes budget-dependent syntax without adding a cost premise. It is not yet substituted into the complete evaluator. Existing recursively allocated chain registers can collide with a fixed budget register at sufficient depth; integration must reserve it or replace those recursive expression constructors with a fixed runtime loop. Budget acquisition, variable-depth chain/level evaluation and full uniform construction remain open. Isolated evidence remains outside the integrated 2999-name audit.


## Arithmetic-only uniform mlogN sweep

Implemented an upstream-candidate fixed command by removing Nc and NP accumulation from the existing uniform sweep. Runtime inputs are depth in scalar307 and initial width in scalar40, with accumulator310 initialized to zero. mlogLoop_output proves exact mlogN and array preservation. mlogLoop_cost proves cost <= 32 * YB V ^ 2 under DeepReq, depth, level-literal and mlogN bounds, with no NPof hypothesis. This supersedes a wholly missing runtime-mlog implementation, not the complete uniform evaluator obligation.

The six checked declarations use standard axioms only; source and exact receipt are attached as evidence/pruned-mlog-20261203.lean.txt and .json. Isolated probe, outside the integrated2999audit. Existing component arithmetic, UOK, Cmd.loop_inv and Cmd.loop_cost_le are inherited; new contracts concern the pruned command. The receipt includes the instance/assembly record and pinned toolchain/revision. One failed loop assembly referenced the old body and hit recursion depth; corrected the body without increasing limits.

Still open: discharge a suitable V envelope for ECDLP inputs, reserve/register runtime parameters, integrate mbn/chainMax/full exponent and schedule, and complete the adaptive collector. The existing DeepReq assumptions are retained; this is not an unconditional ECDLP total-cost theorem.


## Direct runtime next-width arithmetic

Reviewing the pruned sweep's remaining premises identified unused K^G computation in UP.lset (lvlVals offset5), while next-width only uses K,G powers through4 and K^3. DeepReq also contains full decomposition-engine exponential values. Consequently it is preferable to remove those computations/contracts for this arithmetic-only consumer rather than discharge them blindly.

RuntimeNextWidthProbe defines a fixed variable-input expression computing exactly Lnext(K,G,width). runtimeLnE_bdd bounds all intermediates by64*(R+1)^6 when the three inputs are <=R; runtimeLnE_cost applies cost_le_of_Bdd; runtimeLnCmd_spec transports output, frame and array preservation and cost through comp_spec. Four checks passed with standard axioms, default limits. Evidence attached in evidence/runtime-next-width-20261203.lean.txt and .json; isolated outside2999audit. The source-cost bound is polynomial in numeric R, not a proof of the full input-length bound.

Next: replace UP.lset/UP.lnE in mlogBody with direct arithmetic, supply runtime G, and use the existing weighted_chain_step/edge_chain_uniform_parameters to bound the complete loop without DeepReq/lvlV. Prior mlogLoop_cost remains valid for its original command; no substitution has yet been proved.


## Arithmetic-only runtime mlogN loop and family envelope

Replaced UP.lset/UP.lnE inside the loop with runtime G computation and the checked direct next-width expression. arithmeticMlogBody_spec, arithmeticMlogLoop_spec and arithmeticMlogLoop_output establish exact original mlogN and array preservation. arithmeticMlogBody_cost and arithmeticMlogLoop_cost use numeric bounds and the existing weighted_chain_step/mlogN_le invariant, with no DeepReq, lvlV or NPof premise.

edge_arithmeticMlogLoop_cost discharges the weighted input bounds for every r<=n,L<=10n using edge_chain_uniform_parameters. Let J=3*(48+10n)^8, W=10000000*(n+1)*(40n+4)*(1+J)+20n*J^4 and R=10n+J+W+20n*J^4*(W+1). The source cost is <=10n*(30*YB(128*(R+1)^6)+1)+1, an explicit polynomial in n because YB is fixed polynomial arithmetic. No accepted-stage assumption. Required incoming registers:307=ellOf L,40=family top width,310=0; input preparation remains separate.

Six new declarations passed default-limit Lean and standard-axiom checks. Attached evidence/arithmetic-mlog-20261203.lean.txt/.json, isolated outside integrated2999audit. This supersedes the DeepReq/lvlV-bound mlog variant for this arithmetic-only command. Full exponent/schedule substitution, input preparation and bit-machine transport remain open. The exact formulas and inherited weighted recurrence are unchanged.


## Fixed runtime mbn controller with charged initialization

runtimeMbnCmd copies the supplied top width from12 to40, zeroes310, runs the arithmetic-only mlog loop, and computes2*(scalar0+scalar310+4)+1 into13. runtimeMbnCmd_spec proves the exact original formula, array/frame preservation and cost <=loopcost+12*mlogN+10*inputlength+104. edge_runtimeMbnCmd_spec identifies the result with (edgeFamily r).mbn K0u (ellOf L) L and substitutes the polynomial loop/accumulator bounds for every r<=n,L<=10n.

Both new endpoints passed standard-axiom checks at default limits; inherited six arithmetic-loop endpoints also checked. Evidence/runtime-mbn-20261203.lean.txt/.json records exact source and receipt, isolated outside2999audit. Preserves all scalars below1000 except13,40,43,44,45,101,306,310, including0,5,6,11,12,307,913. Incoming length0, depth307 and family top width12 remain supplied. This charges loop initialization/final arithmetic, not upstream input acquisition. Full exponent/schedule composition and bit transport remain open.


## Fixed runtime level exponent, without supplied log budget

The existing exact log2E has polynomial source cost in its numeric argument. Since the existing weighted-chain and modulus bounds give a polynomial numeric envelope at every bounded ECDLP chain position, the new fixed evaluator can use log2E directly. This removes budget913 as a requirement for this route; the earlier budgeted-log component remains valid.

runtimeLevelE computes next width and logarithm through existing arithmetic primitives, then the original eLev formula with runtime K43,G44,width40,mb13. runtimeLevelCmd_spec proves exact output312, preservation of every other scalar below1000 and arrays, and polynomial source cost. For inputs <=R, use S=64*(R+1)^6+16R+132+R and cost<=(64*(512*(S+1)^6+1)^3)^dp(runtimeLevelE); expression depth is fixed. edge_runtimeLevelCmd_cost discharges the input envelope for every j<=ellOf L, r<=n,L<=10n, using R=W+B+2J+64 and the existing polynomial J,W,B bounds.

Nine declarations passed default-limit Lean with standard axioms. Evidence/runtime-level-20261203.lean.txt/.json contains source/receipt, isolated outside2999audit. The fixed running-maximum chain loop and its state invariant remain to be composed; no claim that chainMax or the complete exponent evaluator has yet been replaced. Input preparation and bit-machine cost also remain separate.


## Fixed runtime chainMax command: exact semantics

runtimeChainCmd copies top width12 into40, initializes maximum313 to0, executes the fixed descending runtimeChainBody for depth307, then evaluates the bottom brute-force exponent and writes the final maximum into14. runtimeChainCmd_spec proves result14=chainMax(scalar13,K0u,scalar307,scalar12) for arbitrary incoming state, including depth0. The invariant is max(accumulator,remaining chainMax)=original chainMax. All arrays and scalars below1000 except14,40,43,44,45,101,306,312,313 are preserved; notably mb13, width12 and depth307 survive.

Six new semantic declarations passed standard-axiom checks, alongside nine inherited level checks. Evidence/runtime-chain-20261203.lean.txt/.json contains the source/receipt; isolated outside2999audit. A generic controller composition contract, symbolic run results and explicit program-equality transport avoided kernel expansion of the concrete compiled commands without increasing limits.

This closes semantic replacement of the depth-generated chainMax expression by fixed source code. It does not yet establish the whole-chain cost theorem: polynomial level/next-width bounds must still be combined with group-count computation, accumulator bounds, loop control, initialization and final brute force. Full exponent/schedule integration, input preparation and bit transport remain open.


## Complete fixed chainMax source-cost envelope

runtimeChainBody_cost bounds all d/K/G setup, level evaluation, maximum, next width, copy and sequence costs. runtimeChainLoop_cost propagates the existing weighted width invariant and includes loop overhead. runtimeBruteE_cost/runtimeChainFinish_cost bound the exact bottom exponent and final comparison. runtimeChainController_cost/runtimeChainCmd_cost add initialization and final sequencing; exact semantic proofs remain unchanged.

edge_runtimeChainCmd_cost discharges the numeric envelopes for every r<=n,L<=10n. With existing polynomial J,W,B, put R=10n+J+W+B+64. Cost<=10n*(runtimeChainStepBound R+1)+1+F(R)+5, where F(R)=(64*(2*(R+113)+1)^3)^dp(log2E)+2304*(2R+6)+14*(R+113)+319. runtimeChainStepBound is a fixed polynomial sum of existing PB, level and next-width envelopes plus16. Thus the complete fixed command has a polynomial source-cost bound, with no DeepReq/lvlV/accepted-stage premise.

Nine new resource declarations passed standard-axiom checks at default limits. Attached evidence/runtime-chain-cost-20261203.lean.txt/.json, isolated outside2999audit. Incoming depth307, top width12 and mbn13 are still supplied. Full-chain source cost is no longer pending; input acquisition, composition with fixed mbn/full exponent/schedule and physical bit-machine transport remain open.


## Joint fixed mbn and chainMax command checked

### What was done

Checked runtimeMbnChainController_spec and edge_runtimeMbnChainCmd_spec: the sequential fixed command computes the original family mbn in scalar13, then chainMax in scalar14 using that computed bound. Arrays and the combined register frame are preserved. Total source cost is at most M+C+1 for the prior polynomial component envelopes, for r<=n and L<=10n. Final axiom closure contains only propext, Classical.choice, Quot.sound; exit0. Attached isolated source and receipt, outside2999audit.

### Decisions made

Use a generic composition theorem over abstract commands and existing contracts, then instantiate the concrete fixed programs. No proof-limit or trust changes. Incoming mbn is no longer a premise. Length0, depth307 and topwidth12 remain supplied. This supersedes the prior open mbn-plus-chain composition item only; it does not establish full ECDLP or physical bit cost.

### Open threads

Replace stage-dependent coefficient literals with arithmetic on a runtime stage register; prepare only required width inputs instead of full topSet; integrate remaining exponent/schedule and bit transport. The adaptive collector must construct driver inputs online; the existing history theorem assumes a prepopulated stream.

### Errors

Direct concrete composition exceeded default kernel recursion depth; irreducibility annotations alone did not solve it. Abstract contract composition did. Corrected explicit command unfolding and let indentation. Four failed logs retained locally; final check passed.


## Fixed setup composition and next leads

The next uniformity lead is runtime stage arithmetic. The existing definitions use Uc r=1544832*(r+1), Wcn r=20532*(r+1), cE r=10000000*(r+1), and the node coefficient 828*(r+1). Replace these parameter literals by expressions reading a preserved runtime stage register, then reuse the existing numeric value/cost bounds. This is a concrete implementation lead, not a proved endpoint or a new ECDLP complexity result.

A second lead is a minimal width-input loader. setupWidthPrefix currently invokes topSet, whose five entries include K^G, while edgeL0v reads only K, G, K^3 and the scale. Compute just those required inputs before the width/mbn/chain commands. Existing topSet subexponential bounds remain valid; pruning seeks a smaller fixed arithmetic controller, not repair of a false theorem.

The end-to-end priority remains adaptive collection: PrefixHistoryExecutionCost assumes a prepopulated driver-input stream. A concrete collector must construct each next coordinate-derived input from the current seed and accepted count, execute it, and append/update history with every cost charged. Neither setup simplification nor the supplied-stream theorem closes that obligation.


## Fixed runtime-stage width checked

### What was done

RuntimeStageWidthProbe replaces Uc/Wcn stage literals by fixed arithmetic reading scalar318. Generic runtimeScaledPowerE_eval/bdd reuses scaled_pow2_bdd; runtimeStageWidthE_eval/bdd reuses width_fraction_bdd. runtimeStageWidthCmd_spec compiles to output12, exactly matches edgeL0v(st.sc318), preserves arrays and every other scalar below1000, and bounds source cost by (64*(3*(R+1)^2+1)^3)^dp(runtimeStageWidthE). Five declarations passed at default limits with standard axioms; attached isolated evidence outside2999audit.

### Decisions made

Fixed syntax no longer depends on stage for this width calculation. Retain explicit numeric premises: K5,G6,Kcube7<=R and scaled U/W outputs<=R. The same generic runtimeScaledPowerE can serve coefficient-based nodes and Wn expressions later; those uses are not checked here. No breakthrough or full ECDLP claim.

### Open threads

Specialize the numeric premises to existing scheduled-family envelopes; build a minimal K/G/Kcube/scale loader; compose width with fixed mbn/chain. Continue runtime EFam/EPoly/ZP replacements, then full exponent/schedule, physical bit transport and adaptive collector. Existing topSet subexponential bounds remain valid.

### Errors

None in this focused probe. First Lean run passed; no limits/trust changes.


## Scheduled runtime-width envelope discharged

### What was done

runtimeStageWidthCmd_of_bdd extracts the required numeric input bounds from the existing width expression Bdd contract. edge_runtimeStageWidthCmd_spec applies edgeL0v_bdd_uniform for every r<=n,L<=10n, proves exact family top width in output12, preserves arrays/frame and supplies a polynomial source-cost envelope. With J=3*(48+10n)^8, R=(J+1)^3+2000000*(n+1)*(40n+4)+4*(40n+4)+4 and V=3*(R+1)^2, cost<=(64*(3*(V+1)^2+1)^3)^dp(runtimeStageWidthE). Two new and five inherited declarations passed standard axioms at default limits; evidence remains outside2999audit.

### Decisions made

Reuse the existing scheduled width envelope rather than reprove it. Accept a larger fixed polynomial from the contract conversion; no sharpness claim. Numeric U/W bounds are now discharged for scheduled inputs. Stage318, K5, G6, Kcube7 and scale11 still need loading. This closes only the preceding scheduled-envelope item.

### Open threads

Construct the minimal input loader using sE, ellE, kbE, gE and Kcube arithmetic, then compose fixed width, mbn and chain. Runtime remaining exponent/schedule and physical bit transport/adaptive collector remain open; no end-to-end ECDLP result.

### Errors

Corrected eval_edgeL0v parameter order. Direct result composition hit the default heartbeat limit; naming the run pair and rewriting contracts before composition resolved it without changing limits/trust. Two failed logs retained locally.


## Fixed complete width-input loader checked

### What was done

RuntimeTopLoaderProbe checks cube evaluation/Bdd, individual K5/G6/cube7 compiled contracts, and runtimeTopLoader_spec. setupSearchPrefix_frame adds the missing low-register frame to the existing scale/depth prefix. runtimeWidthInputs_spec composes that prefix with the minimal top loader: from length0 it computes scale11, depth307, K5, G6 and Kcube7, preserves every other low register including stage318, and preserves arrays. Full source cost is a fixed polynomial: with n=sc0,R=48+n, bound 2*PB(16n+64+9^40*(48+n)^640)+1 + ((64*(R+1)^3)^100+(64*(3*R^8+9)^3)^dp(gE5)+(64*((R+1)^3+1)^3)^dp(cubeE5)+2)+1. Eight declarations are covered by seven endpoint axiom printouts. Both focused checks passed at default limits with standard axioms; isolated evidence outside2999audit.

### Decisions made

Reuse existing scale/depth and kbE/gE laws; compute only required K/G/Kcube, omitting topSet's unused K^G. Length0 is now the only required arithmetic input to this loader. The stage remains supplied and preserved. Earlier supplied scale/depth/group-parameter premises can now be provided by this separate command; the width-composition endpoint still needs checking.

### Open threads

Compose runtimeWidthInputs with fixed runtimeStageWidthE, then runtimeMbnChainCmd. This should close supplied arithmetic input preparation for that sequence; full exponent/schedule, physical bit transport and adaptive collector remain separate.

### Errors

None. Both the top-only and full-loader checks passed without limits/trust changes.


## Fixed setup-through-chain program checked

### What was done

runtimeSetupWidth_spec composes the minimal input loader with fixed runtime-stage width. runtimeSetupChainController_spec composes abstract setup and mbn/chain contracts; runtimeSetupChain_spec instantiates the fixed programs. With only length0 and stage318<=length0, the command computes scale/depth/K/G/Kcube/top width, then exact original family mbn13 and chainMax14. Arrays and the combined low-register frame are preserved. Source cost is at most runtimeSetupWidthCost(n)+runtimeMbnChainCost(n)+1, explicit fixed polynomials defined in the attached source. Three new composition declarations and bound definitions are covered transitively by two endpoint axiom printouts. Default-limit check exit0, standard axioms only; isolated outside2999audit.

### Decisions made

The supplied arithmetic setup-input gap is closed for this fixed sequence: no preloaded scale/depth/group parameters/top width/mbn are required. Length and stage remain inputs, with stage<=length. Use abstract contract composition to avoid concrete-program kernel expansion. This is a source-cost result for setup/mbn/chain, not a full exponent, schedule, physical bit-cost or ECDLP theorem.

### Open threads

Replace remaining EFam/EPoly/ZP stage literals using the checked runtime coefficient expression, combine these with chain output14 as 16*(EFam+EPoly+chain+ZP)+127, then integrate schedule selection. Prove needed final parameter outputs via the composed frame before instantiation. Physical bit transport and adaptive relation collector remain open.

### Errors

Corrected a missing space that collided with graph <=s notation. Direct concrete composition hit default kernel recursion; abstract contracts and concrete instantiation passed. Existing exponent640 remains symbolic at threshold256 (warning only). No raised limits/trust exceptions; two failed logs retained.


## Fixed runtime-stage family term checked

### What was done

RuntimeEFamProbe replaces Uc/Wcn coefficient literals in the family exponent with the checked runtimeScaledPowerE reading stage318. runtimeEFamE_eval proves exact edgeEFamFromWidth(stage318); runtimeEFamE_bdd_of_old extracts component bounds from the old Bdd and instantiates eFamFromWidthE_bdd. edge_runtimeEFamCmd_spec discharges these using edgeEFamFromWidth_bdd_uniform, produces original eFam in output15, preserves all other scalars below1000 and arrays, and gives polynomial source cost. For the existing family envelope R, V=8*(R+1)^2 and cost<=(64*(8*(V+1)^2+1)^3)^dp(runtimeEFamE). Three new endpoints passed standard axioms at default limits; isolated outside2999audit.

### Decisions made

Reuse the old family value envelope and generic arithmetic laws, with a deliberately larger fixed polynomial rather than repeating schedule inequalities. Stage-specific syntax is removed for this term. The command still takes prepared K/G/scale/width registers; full setup-through-exponent composition remains separate. Output15 preserves setup, mbn13 and chain14.

### Open threads

Replace stage literals in EPoly nodes (828*(r+1)) and ZP/Wn (10000000*(r+1)) using runtimeScaledPowerE. Prove their scheduled costs, expose retained setup parameters at runtimeSetupChain output, then combine EFam/EPoly/chain/ZP with 16*sum+127. Schedule selection, physical bit transport and adaptive collector remain open.

### Errors

comp_spec returned a Wr alias; explicitly unfolding that contract before rewriting the named run result fixed the proof. No raised limits/trust changes; failed log retained locally.


## Fixed runtime-stage EPoly checked

### What was done

runtimeEPolyE replaces the stage-specific node coefficient 828*(r+1) with runtimeScaledPowerE 828 2 318. runtimeEPolyE_eval proves exact original expression value; runtimeEPolyE_bdd_of_old transports the old Bdd at the same V through equal node values and unchanged let-bound body. edge_runtimeEPolyCmd_spec applies the existing scheduled envelope, computes original family ePoly in register16, preserves other low registers/arrays, and bounds source cost by (64*(V+1)^3)^dp(runtimeEPolyE), V=512*(R+1)^2 from the old polynomial envelope. Three new endpoints passed standard axioms at default limits; isolated outside2999audit.

### Decisions made

Retain the original ePoly body and logarithm, replacing only node construction. Internal let-bound registers1..4 do not alter physical registers under comp_spec. Stage318 remains a runtime input; prepared length/K/G/scale/mbn inputs remain explicit. Full setup-through-exponent composition is not yet claimed.

### Open threads

Runtime ZP/Wn coefficient replacement remains, then expose retained setup parameters and compose EFam/EPoly/chain/ZP as 16*sum+127. Schedule selection, physical bit transport and adaptive collector remain open.

### Errors

Added missing ECDLP.L60 namespace for NetFamily.ePolyE; unfolded existing log2E to discharge the compiler register-bound proof. Two failed logs retained; no proof-limit or trust changes.


## Fixed runtime-stage ZP checked

### What was done

runtimeWnE replaces cE(stage)=10000000*(stage+1) literals by runtimeScaledPowerE reading318. Exact Wn evaluation and same-bound Bdd transport passed. runtimeZPE_eval preserves original ZP; runtimeZPE_bdd_of_old extracts old component bounds and applies zPFromComponentsE_bdd. edge_runtimeZPCmd_spec computes original family zP in17, preserves other low registers and arrays, and has polynomial scheduled source cost. With original ZP envelope V=8192*(R+1)^3, cost<=(64*(8192*(V+1)^3+1)^3)^dp(runtimeZPE). Five new declarations passed standard axioms at default limits on first check; isolated outside2999audit.

### Decisions made

Reuse existing ZP logs/arithmetic and scheduled bounds, replacing only Wn coefficient construction. All four exponent components now have individually checked fixed runtime implementations (EFam, EPoly, chainMax, ZP). Their joint execution and complete exponent evaluation are not yet established. Prepared setup inputs remain explicit for this endpoint; output17 preserves13/14/15/16.

### Open threads

Expose retained setup parameters from runtimeSetupChain, compose EFam/EPoly/ZP commands and chain14, then compute16*(EFam+EPoly+chain+ZP)+127 with total cost. Integrate schedule selection and physical bit transport; adaptive collector/end-to-end ECDLP remain open.

### Errors

None; first check passed without limit or trust changes.


## Fixed complete exponent semantics checked

### What was done

runtimeSetupReadyController_spec/runtimeSetupReady_spec strengthen the checked setup/mbn/chain endpoint with retained length0,stage318,K5,G6,scale11,topwidth12,depth307 and unchanged setup/chain cost. runtimeFullExponentE combines fixed EFam/EPoly/ZP with chain14 as16*(EFam+EPoly+chain+ZP)+127. Its evaluation and register-bound lemmas passed. Abstract compiled-after-setup composition plus generic sequential projection establishes runtimeFullExponentCmd_correct: from only length0 and stage318<=length0, the fixed command writes exactly ProductionExplicitExponent(stage,length) to0 and preserves arrays. Eight new/strengthened declarations are covered transitively by four endpoint axiom closures. Final default-limit check exit0 with standard axioms; source/receipt attached outside2999audit.

### Decisions made

This closes fixed full-exponent semantic composition, not its total cost theorem. Prior component source-cost bounds remain valid; full command source cost must still include final expression evaluation/compilation. Runtime EFam/EPoly/ZP are evaluated inside one fixed final expression, not via the individually checked output15/16/17 commands. No algorithm or exponent definition changed.

### Open threads

Prove runtimeFullExponentE's scheduled source-cost envelope using existing component Bdd bounds and chainMax_value_polynomial (or the generic outer arithmetic cost identity), then add runtimeSetupWidthCost+runtimeMbnChainCost+sequencing. Use explicit intermediate values or abstract controllers to avoid kernel expansion. Integrate stage search/schedule, physical bit execution and adaptive relation collection; end-to-end ECDLP remains open.

### Errors

Made intermediate evaluation equalities explicit after transitivity inference chose too narrow a result. Named setup/final run pairs normalized state projections, but concrete full composition still exceeded default kernel recursion. Abstract setup command and expression contracts plus concrete instantiation passed without raised limits/trust changes. Three failed logs retained.


## Fixed complete exponent total source cost checked

### What was done

fourTermExponentE_bdd bounds the generic final arithmetic by128*(R+1) from four component Bdd contracts. runtimeFullExponentE_cost combines existing scheduled EFam/EPoly/ZP bounds, their runtime replacements, and chainMax_value_polynomial in one explicit polynomial envelope. runtimeFullCostController_spec composes abstract setup and final-expression contracts; runtimeFullExponentCmd_cost instantiates the fixed program. Total source cost<=runtimeSetupWidthCost(n)+runtimeMbnChainCost(n)+1+runtimeFullExpressionCost(n)+1. The last term is (64*(runtimeFullExpressionEnvelope(n)+1)^3)^dp(runtimeFullExponentE), with an explicit fixed polynomial envelope in source. Original exact-output/array-preservation endpoint retained. Four new resource declarations passed standard axioms at default limits; isolated outside2999audit.

### Decisions made

Full fixed exponent semantics and total source cost are now both checked from length0 and stage318<=length0 only. The command evaluates the cost exponent; it is not the ECDLP attack itself. Use generous polynomial value envelopes and existing component laws rather than optimize degrees. Abstract cost composition avoids concrete kernel expansion from the outset.

### Open threads

Connect fixed exponent evaluation to runtime stage/window admission and greatest-stage search, replacing supplied parameter-dependent program families. The existing PrefixThresholdProbe already implements the polynomial T1 guard as a fixed command; reuse it. Physical bit execution and adaptive relation collection remain separate. No end-to-end ECDLP or measured attack claim.

### Errors

None in the two focused cost checks (expression then full command). Default limits and trust unchanged; inherited warnings retained in receipt.


## Fixed one-length stage admission checked

### What was done

compiled_seq_frame and runtimeFullExponentCmd_frame expose low-register preservation, including runtime stage318 and saved length319. runtimeAdmissionExpr reuses the checked strongest-denominator comparison on0/318/319; its compiled command writes320 and preserves other low registers. runtimePointAdmissionController_spec and runtimePointAdmissionCmd_spec compose save-length319, fixed full exponent, and comparison. From only length L in0 and stage r in318 with r<=L, output320 equals if ProductionStageAdmissible r L then1 else0, arrays and eligible registers are preserved, and total source cost<=runtimeFullExponentCost(L)+9624*r+7*L+63. Seven new contracts passed standard axioms at default limits; isolated outside2999audit.

### Decisions made

Reuse original scheduleAdmission_eval/cost and productionStageAdmissible_strongest by register remapping, retaining the exact predicate including stage0. The result covers one length, not yet the full prefix window or greatest-stage selection. Initial319/320 may be arbitrary. Output0 is overwritten by the exponent; saved319 holds length. Register318 is preserved.

### Open threads

Build the fixed window loop over L=n+i for i<9*n+1, accumulating all admission flags, then combine with the existing fixed T1 guard and greatest-stage search. Candidate metadata layout: base n321, counter322, bound323, accumulator324 (all satisfy RuntimeExponentPreserved); point checker uses319/320. Verify this layout before implementation. Bound runtimeFullExponentCost monotonically over L<=10*n. Physical bit transport/adaptive collector remain open.

### Errors

Broad simplification changed conditional forms; direct definitional transport reused old comparison. Predicate equivalence rewriting under a dependent decidable if failed; explicit positive/negative cases resolved it. Two failed logs retained. No raised limits or trust changes.


## Fixed window and exact runtime prefix-stage admission

### What was done

Checked RuntimePrefixStageProbe.lean with Lean v4.35.0 at default limits (exit 0; only propext, Classical.choice, Quot.sound). The fixed runtimeWindowCmd checks all lengths n through 10*n. The fixed runtimePrefixStageCmd composes that window with the existing polynomial T1 threshold guard and returns exactly the Boolean value of PrefixStageAdmissible r n. Inputs are length n in register0 and stage r in318, with r<=n. Output324 is the admission flag; base321=n and stage318=r remain available; arrays and eligible low registers are preserved. Total source cost is bounded by (9*n+1)*(runtimeFullExponentCost(10*n)+9794*n+129)+100*n+106+(16*1544832^4+10*1544832^2+20*1544832+366)*(r+1)^4+9. Evidence source and full receipt are stored alongside this map under evidence/runtime-prefix-stage-20261203.*. These scratch proofs are not additions to the integrated 2999-name audit.

### Decisions made

Reused comp_spec, Cmd.loop_inv/loop_cost_le, existing threshold evaluation/cost, and the exact PrefixStageAdmissible predicate. Abstract command contracts avoid expansion of concrete compiled code. The next selector scans positive stages1..n and uses Nat.findGreatest_succ; no monotonicity assumption on stage admission. Registers326..329 are reserved for outer metadata.

### Open threads

This closes the formerly open fixed full-window and threshold/window composition steps. The fixed greatest-stage selector, uniform driver construction, complete bit execution, adaptive query generation/collection, and recovery composition remain. The new result charges admission evaluation, not the ECDLP solver. Repository-derived research leads include charged adaptive collection, randomized unit scaling for the A=0 family, and a whole-curve prime-order starting case; 1/12 is the density of good scalings, not the per-query decomposition probability.

### Errors

Retained two failed composition logs locally: missing T1 namespace and an ambiguous negative-branch hypothesis; then arithmetic normalization needed an explicitly typed bound in the local n. All corrected without changing proof limits or trust. No Lean jobs remain.


## Fixed greatest-stage selector checked

### What was done

RuntimeSelectorProbe.lean passes Lean v4.35.0 at default limits with standard axioms only. The fixed runtimeSelectorCmd accepts input length n in register0, initializes its own metadata, scans candidates1..n, and returns exactly PrefixGrowingSchedule n in329. No working-register initialization premise is needed. Arrays and eligible low registers are preserved. Total source cost is at most n*(runtimeSelectorStepCost n+1)+7, where runtimeSelectorStepCost n is the previously checked polynomial window/admission bound with threshold parameter replaced by n, plus bounded body overhead. Six new controller/instance endpoints cover body, loop, and initialization. Evidence: evidence/runtime-selector-20261203.lean.txt and evidence/runtime-selector-20261203.json. These are scratch proof artifacts, not additions to the integrated2999-name audit.

### Decisions made

The loop invariant is best329=Nat.findGreatest (fun r => PrefixStageAdmissible r n) j after j iterations. Reuse Nat.findGreatest_succ and Cmd.loop_inv/loop_cost_le rather than assume monotonic stage admission. Metadata326..329 remains separate from admission working registers. Abstract command contracts avoid concrete compiler expansion.

### Open threads

This closes the fixed greatest-stage source-command gap. Next replace the old length-dependent serializeSchedule with runtime width initialization and a fixed serializer, then reuse the existing simulator/output transport to obtain fixed-program bit execution. The full driver constructor, adaptive charged query construction/collector, and recovery composition remain separate.

### Errors

First body check hit the existing dependent-Decidable issue after simp unfolded an expression conditional. An explicit change to the evaluated conditional before rewriting register equations fixed it. Retained runtime-selector-attempt1.log; body, loop, and full initialized command then passed. No raised limits, trusted exceptions, or active Lean jobs.


## Fixed packed selector and bit execution checked

### What was done

RuntimePackedSelectorProbe.lean passes Lean v4.35.0 at default limits with standard axioms only. The selector endpoint now exposes retained base326=n. A fixed serializer computes width710=n+1, reuses initializedBitsC on value329, and writes the output length header. Its source cost is <=100*(n+1)^2. The combined fixed command outputs array0 with width n+1 and decoded value PrefixGrowingSchedule n; total source cost is runtimePackedSelectorCost n = n*(runtimeSelectorStepCost n+1)+100*(n+1)^2+8. Existing wrapper and simulator contracts establish that the fixed bit-stack program Sim.fullP(wrapFn runtimePackedSelectorCmd 0) returns the exact schedule on arbitrary input bits xs, with n=xs.length. Its explicit bit-cost envelope is runtimePackedSelectorBitCost n: 2000*(Sim.lits P+1)*(K*(n+s.kmax+runtimePackedSelectorCost n+1)^2+n+1)^3, with fixed s, P, and compiler coefficient K. Source and machine envelopes are fixed polynomial expressions in n. Evidence is evidence/runtime-packed-selector-20261203.lean.txt and .json; scratch artifacts remain outside the integrated2999-name audit.

### Decisions made

Keep the existing zero-safe n+1-bit format. Runtime width initialization replaces the old length-dependent setK literal; syntax no longer depends on input length. Reuse initializedBitsC_run, existing length-header proof, steps_wrapFn_le_explicit, Sim.fullP_spec, and outOf/valL transport. The generic compiledPackedSchedule_spec transports source correctness and a source bound without expanding the concrete program.

### Open threads

This closes the fixed schedule computation, serialization, and bit-execution step. Next is a charged uniform constructor (or fixed interpreter) for the decomposition driver selected by the computed stage. Existing driver syntax-size/register bounds explicitly do not charge construction. Adaptive query construction/collection and recovery composition also remain.

### Errors

No errors in the serializer or final source/machine composition checks. Inherited unused-variable/tactic warnings only. No raised limits, trusted exceptions, or active Lean jobs.


## Constructor leads and fixed round-bound command

### What was done

Inspected executable driver constructors in ECDLPCommandResources/PrefixCommandCost, syntax bounds in ECDLPExpressionResources/ECDLPCommandSize/ECDLPWholeEngineResources, and source definitions L61_Out/L61_Driver, L76_Layer/Flags/Root, L78_Len, L84_Eng, L73_Dec/Disp2, UniEngine. The executable constructors already exist but their construction time is uncharged. Identified arity-unrolled boundCmd, repN, repAdd, powSeq. Implemented fixed runtimeBoundCmd = set9=1; loop3306addL. Lean checks that it reads m from330, returns9=m*(length0+1)+1, preserves scalar0 and every scalar except6/9, preserves all arrays, and costs <=(m+1)*(2*length0+4), matching the old boundCmd contract. Evidence: evidence/runtime-driver-bound-20261203.lean.txt and .json; default limits, standard axioms, scratch scope.

### Decisions made

Investigate fixed runtime repetition as an alternative to a fully charged syntax constructor. Reuse addL_run and generic loop contracts; nested use of counter6 is safe here because addL does not read its incoming value. Existing MachineRuntimeQuery already proves charged bit encoding from coordinates, so reuse it rather than recreate it. This is repository-primary-source investigation, not an external novelty claim.

### Open threads

The checked replacement has not yet been substituted into drvZ. Keep c only preserves scalar registers below10; it does NOT establish preservation of parameter330 across oracle calls. Prove the actual guarded oracle write-set excludes the chosen storage, or choose another storage strategy, before integration. Then generalize driver assembly over the round-bound contract. Other repetitions and parameterized engine expressions remain, as do adaptive collector/recovery composition.

### Errors

First probe used j<init without separating whitespace and collided with imported notation. Spacing correction passed; retained runtime-driver-bound-attempt1.log. No trust or proof-limit changes; no Lean jobs remain.


## Oracle arity preservation and runtime driver assembly

### What was done

RuntimeDriverAssemblyProbe.lean passes Lean v4.35.0 at default limits with standard axioms only. Proved guardedOracle_preserves_arity: for every state, arity m, and arbitrary engine eng, wrapCmd(lenCmd m)(oraC1 m1400eng) preserves scalar330. Reused the precise710..799 check/parse/compute ranges, existing length-guard semantic frames, a checked concrete frame-writer write-set exclusion, and shifted-engine write bounds. The new runtimeDrvZ c replaces arity-unrolled boundCmd by runtimeBoundCmd, so its outer syntax is independent of m. Its checked theorem on (St.init xs).setSc330m inherits the original driver output and drvBound m xs.length T. It retains the original Keep/Orc and prefix-validity premises plus preservation330, now discharged for the actual guarded oracle. Evidence: evidence/runtime-driver-assembly-20261203.lean.txt and .json, outside the integrated2999-name audit.

### Decisions made

Adapted the existing L61 drvZ_spec assembly proof at initial-state and round-bound interfaces, reusing parse_run, round_step, loop and output laws. Kept register330 after proving the actual write separation rather than relying on the insufficient generic Keep contract. No raised limits or trusted exceptions.

### Open threads

This closes the previously open oracle-preservation330 and outer-driver round-bound integration steps. The oracle is still supplied code, and input arity is already loaded; neither oracle construction nor initial loading is charged by this theorem. Next replace arity-dependent L76 repN/repAdd/powSeq and L78 addN/decrM/width/length-test assembly, then address engine expression parameterization. Adaptive collection and recovery composition remain.

### Errors

The first length-guard composition hit default recursion when the expected type expanded concrete code; an inferred intermediate contract and explicit command equality fixed it. Failed log retained as runtime-oracle-arity-attempt1.log. The assembly generator initially used the wrong working directory, before any file write; corrected. The adapted driver proof passed its first Lean run. No jobs remain.


## Fixed oracle width initializers

### What was done

RuntimeOracleWidthProbe.lean passed its first Lean check with default limits and standard axioms. A generic runtime repeated-add loop and initializer reuse the existing fixed one-step commands repN1 and addN1. runtimeCheckWidth computes710=8+(m+2)*L and runtimeGuardWidth computes710=5+(m+2)*L from330=m and0=L. Both preserve0, all arrays, and every scalar except710 and their respective scratch787/950, including330. There are no initial-state premises. Each source cost is <=(m+2)*(10*(L+1)+1)+3. Evidence: evidence/runtime-oracle-width-20261203.lean.txt and .json; scratch artifacts outside the integrated2999-name audit.

### Decisions made

Reuse existing one-step laws and Cmd.loop_inv/loop_cost_le, initializing the base then executing m runtime iterations and two fixed iterations. This preserves the exact prior width formulas and register interfaces. The new cost charges the runtime-loop overhead and is deliberately not asserted identical to old setW cost.

### Open threads

These replace the arity-unrolled width setups used by L76 checks and the L78 length guard. Next implement runtime length-comparison repetition and runtime power repetition/root assembly, then compose the fixed oracle with updated cost accounting. Parameterized engine expressions, adaptive collector and recovery composition remain.

### Errors

No Lean errors or proof-limit changes. Only existing dependency local-change warnings. No jobs remain.


## Fixed runtime comparisons in both oracle layers

### What was done

RuntimeOracleComparisonsProbe.lean passes Lean v4.35.0 at default limits, with standard axioms only. runtimeDecrM uses a runtime loop to subtract arity330 from953 with cost<=2*m+1; runtimeFinC reuses the original final-guard assembly to return3=[input2<=m*(length951+1)], preserving all arrays and every scalar except3/951/953/954, with the original bound (length951+1)*(2*m+2)+8. runtimeRepAdd repeats existing addL782 at runtime; runtimeNlenFlag returns774=[input2<=m*(length782+1)], preserving arrays and all scalars except785/786/774, with original bound m*(2*length782+6)+6. Both preserve arity330 and require no state initialization premises. Evidence: evidence/runtime-oracle-comparisons-20261203.lean.txt and .json; scratch scope, outside integrated2999audit.

### Decisions made

Retain the original scratch interfaces and numerical comparison contracts so upper-layer proofs can reuse them. Nested loops reuse the original scratch counter because neither repeated body reads its incoming counter. Reuse L78.fin_run assembly, L76.addL_run and the existing generic loop laws. Both comparison envelopes remain the originals, unlike the separately recorded width initializer overhead.

### Open threads

The arity-unrolled final comparisons now have checked fixed replacements. Next runtime power repetition and root computation, then compose fixed checks/length guard with updated width costs. Parameterized engine expressions and adaptive collection/recovery remain.

### Errors

The first guard-comparison generator left two explicit old body annotations and cost transport needed command-alias normalization; corrected and failed log retained. The combined source needed direct ECDLP.L76_Flags import; corrected, with failed log retained. No raised limits or trust changes. No jobs remain.


## Runtime L76 checker/oracle inheritance map

The repository-required `lean-instance-gate` skill is unavailable in this
runtime. This table records the equivalent manual check before tracked Lean
source is added. The new declarations instantiate the pinned machine and
oracle interfaces; they do not introduce a second machine model, curve law,
decomposition predicate, or asymptotic definition. [pcc:unverified]

| New layer | Existing structure instantiated | Existing law reused | New obligation |
| --- | --- | --- | --- |
| runtime powers and root | `PLib.Cmd`, `PLib.St`, `L76.Env`, `L76.Cells` | `Cmd.loop_inv`, `Cmd.loop_cost_le`, `L76.powStep_run`, `L76.rootBody_step`, `L76.rootC_run` | read arity from scalar 330; prove identical root value/frame and a polynomial cost |
| runtime compute | `L76.computeC` state/array interface | `L76.compute_run`, all existing modular-arithmetic environment laws | replace only `rootC m` by the fixed root command and transport the original outputs |
| runtime checker | `L76.Conf`, parser arrays and acceptance flags | `L76.addN_run`, `L76.checkC_run` and the existing flag conjunction | replace width, repeated addition, and length-test syntax while preserving the acceptance predicate |
| framed oracle | `L80.FrameIn`, `L92.FrameIn'`, `L92.ESpec` | `L80.pre_frame`, `L92.pre_frame'`, `L92.oraC1_keep` | prove write-range separation and substitute the runtime checker in both frame theorems |
| rate merge | `L92.EngVal'`, `L104.EngCostF`, `ECDLP.SubexponentialRateStmt` | `L104.engRateF`, `L92.subexponentialRate_gate_strong_enc`, `L104` edge-engine laws | use the runtime oracle cost in the existing merge, with no new engine premise |

The endpoint quantifiers remain exactly
`forall m, ECDLP.SubexponentialRateStmt m`, whose definition expands to one
finite `TM2ComputableInTime` witness for each fixed `m`. The wrapper
`runtimeCheckAt m` contains a single numeral write that initializes scalar
330; the large checker syntax is fixed and consumes that value at runtime.
Nothing here establishes `exists M, forall m, ...`, constructs a growing-arity
uniform machine, or by itself supplies the relation collection and recovery
needed for a complete ECDLP algorithm. [pcc:unverified]

### Integrated declarations and explicit bounds

The runtime replacement is integrated in eleven modules rooted at
`MachineRuntimeL76Final`; `MachineRuntimeL76Evidence` is the diagnostic axiom
driver. A focused Lake build completed 9,712 jobs. The evidence driver exited
0, and each of its 26 printed endpoints depends only on `propext`,
`Classical.choice`, and `Quot.sound`. This is producer-local evidence pending
independent PCC standing. [pcc:unverified]

| Layer | Principal declarations | Bound / exact interface |
| --- | --- | --- |
| root power | `runtimePowSeq_run`, `runtimePowSeq_sizeOf`, `runtimePowSeqCost_le_polynomial` | exact syntax `sizeOf(powStep)+3348`; exact cost `(m-1)(300n^2+320n+41)+5`, at most `1000(n+1)^3` when `m <= n` |
| integer root | `runtimeRootC_run`, `env_runtimeRootC`, `runtimeRootTotalCost_le_polynomial` | exact result `C+1 = sInf {B | p <= B^m}`; cost at most `2000(n+1)^4` when `m <= n` |
| compute | `runtimeCompute_run`, `runtimeComputeC_sizeOf` | original `computeC m` outputs, flags, arrays and frame with only the root command replaced |
| checker | `runtimeCheckC_run`, `runtimeCheckCost_le_polynomial` | original `checkC m` acceptance predicate and frame; cost at most `2000000(n+1)^7` when `m <= n` |
| arity wrapper | `runtimeCheckAt_sizeOf`, `runtimeCheckAt_run_eq` | `setK 330 m; runtimeCheckC`; exact size `sizeOf runtimeCheckC + sizeOf 330 + sizeOf m + 2`, exact execution overhead 2 |
| oracle/frame | `runtimeCheckAt_rng`, `runtime_pre_frame'`, `runtime_oracle_spec`, `runtime_oracleF_spec` | existing `FrameIn'`, `ESpec`, `EngVal'`, and `EngCostF` contracts with runtime checker; asymptotic wrapper allowance increases only from the old fixed `+10` to fixed `+20` |
| capstone | `runtime_subexp_ge2`, `runtime_subexponentialRate_one`, `runtime_subexponentialRate_all` | unconditional `forall m, ECDLP.SubexponentialRateStmt m` through the existing edge engine |

Exact module hashes, dependency pins, build command, scope exclusions, and raw
axiom output are in
[`evidence/runtime-l76-oracle-20261210.json`](evidence/runtime-l76-oracle-20261210.json)
and
[`evidence/runtime-l76-oracle-20261210.axioms.txt`](evidence/runtime-l76-oracle-20261210.axioms.txt).

The definitive repository proof gate ran after every new module and receipt
was staged, so its tracked-source inventory explicitly included the full
runtime-L76 chain. It completed successfully with `3064 thm`, `0 trusted`:

```text
ELAN_HOME=/home/agent/.elan PATH=/home/agent/.elan/bin:$PATH \
  tools/lean/proof-gate.sh --out /tmp/runtime-l76-proof-gate-2 \
  research/tensor_boolean_breakthrough_20261031/lean
PASS                   3064 thm   0 trusted  research/tensor_boolean_breakthrough_20261031/lean
```

The joint axiom import encountered the directory's existing duplicate `main`
namespace and the gate used its standard split-audit fallback. The live audit
command included all twelve `MachineRuntimeL76*` modules. This is a successful
exit receipt for the unmodified repository gate, unlike the earlier
transport-interrupted attempt. It remains producer-local evidence pending
independent PCC standing. [pcc:unverified]

After removing one trailing blank line and merging `origin/main`, the same
unmodified gate was rerun at head
`45a81bd027aaaa0586bac1bf111d4913d76e4632` over base
`7c073e2d8bb46039fdede7da9c00d435a377d58d`; it again returned `PASS 3064
thm 0 trusted`. The module hashes in the JSON receipt are the bytes from this
final successful run. [pcc:unverified]
